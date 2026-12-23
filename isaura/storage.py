"""S3/MinIO and DuckDB access, upload/download helpers, project access level."""

import boto3
import duckdb
import json
import os
import re
import requests
import threading
import uuid
from boto3.s3.transfer import TransferConfig
from botocore.config import Config
from botocore.exceptions import ClientError
from isaura.const import (
  ACCESS_FILE, DEFAULT_BUCKET_NAME as pub_bucket, DEFAULT_PRIVATE_BUCKET_NAME as priv_bucket, MINIO_ENDPOINT,
  MINIO_LOCAL_AK, MINIO_LOCAL_SK, MINIO_MAX_CONCURRENCY, MINIO_MAX_POOL_CONNECTIONS,
  MINIO_MULTIPART_CHUNKSIZE, MINIO_MULTIPART_THRESHOLD,
)
from isaura.errors import IsauraError
from isaura.logging import logger
from isaura.utils import cpu_cnt
import contextlib


CLOUD_PRIVATE_BUCKET = "isaura-private"


def cloud_credentials(bucket):
  """R3: endpoint and key pair for a remote bucket: the private pair for isaura-private, else the
  public pair. Raises IsauraError when that pair is not configured; never falls back to local keys."""
  import isaura.const as c

  private = bucket == CLOUD_PRIVATE_BUCKET
  ak, sk = (c.MINIO_PRIV_CLOUD_AK, c.MINIO_PRIV_CLOUD_SK) if private else (c.MINIO_CLOUD_AK, c.MINIO_CLOUD_SK)
  if not ak or not sk:
    which = "private" if private else "public"
    raise IsauraError(f"No remote {which} credentials configured for '{bucket}'. Run 'isaura configure --remote' first.")
  if not c.MINIO_ENDPOINT_CLOUD:  # R2: no built-in remote address
    raise IsauraError("No remote store address configured. Run 'isaura configure --remote' first.")
  return {"endpoint": c.MINIO_ENDPOINT_CLOUD, "access": ak, "secret": sk}


class _S3RangeFile:
  """Seekable file-like object backed by S3/MinIO HTTP range requests.

  Lets libraries like PyArrow read Parquet footer metadata from MinIO
  without downloading the entire file. Fetches fixed-size blocks on
  demand and caches them for the lifetime of the object.

  Args:
      client: boto3 S3 client.
      bucket: Bucket name.
      key: Object key.
      size: Total object size in bytes.
      block_size: Number of bytes per cached block (default 256 KB).
  """

  def __init__(self, client, bucket, key, size, block_size=262144):
    self._client = client
    self._bucket = bucket
    self._key = key
    self._size = int(size or 0)
    self._block_size = int(block_size)
    self._pos = 0
    self._cache = {}
    self.closed = False

  def readable(self):
    """Return True — this stream supports reading."""
    return True

  def seekable(self):
    """Return True — this stream supports seeking."""
    return True

  def tell(self):
    """Return the current byte offset."""
    return self._pos

  def seek(self, offset, whence=0):
    """Move the current position.

    Args:
        offset: Byte offset relative to whence.
        whence: 0 = start, 1 = current position, 2 = end.

    Returns:
        The new absolute byte position.
    """
    if whence == 0:
      new_pos = int(offset)
    elif whence == 1:
      new_pos = int(self._pos + offset)
    elif whence == 2:
      new_pos = int(self._size + offset)
    else:
      raise ValueError("invalid whence")
    if new_pos < 0:
      new_pos = 0
    if new_pos > self._size:
      new_pos = self._size
    self._pos = new_pos
    return self._pos

  def _get_block(self, block_idx):
    """Fetch and cache a single block by index, using an S3 range request."""
    if block_idx in self._cache:
      return self._cache[block_idx]
    start = block_idx * self._block_size
    if start >= self._size:
      data = b""
      self._cache[block_idx] = data
      return data
    end = min(self._size - 1, start + self._block_size - 1)
    resp = self._client.get_object(Bucket=self._bucket, Key=self._key, Range=f"bytes={start}-{end}")
    body = resp["Body"].read()
    with contextlib.suppress(Exception):
      resp["Body"].close()
    self._cache[block_idx] = body
    return body

  def read(self, n=-1):
    """Read up to n bytes from the current position.

    Args:
        n: Number of bytes to read. Reads to end-of-file if -1 or None.

    Returns:
        Bytes read. Returns b"" when at end-of-file or if closed.
    """
    if self.closed:
      return b""
    if n is None or n < 0:
      n = self._size - self._pos
    n = int(n)
    if n <= 0 or self._pos >= self._size:
      return b""
    end_pos = min(self._size, self._pos + n)
    out = bytearray()
    while self._pos < end_pos:
      block_idx = self._pos // self._block_size
      block_off = self._pos % self._block_size
      block = self._get_block(block_idx)
      if not block:
        break
      take = min(len(block) - block_off, end_pos - self._pos)
      if take <= 0:
        break
      out += block[block_off : block_off + take]
      self._pos += take
    return bytes(out)

  def close(self):
    """Release the block cache and mark the stream as closed."""
    self.closed = True
    self._cache.clear()


class MinioStore:
  """boto3 S3 client wrapper for a MinIO endpoint.

  Checks that the MinIO server is reachable on construction and exits
  if it is not. Provides upload, download, listing, and delete helpers
  used throughout the rest of the codebase.

  Args:
      endpoint: MinIO HTTP endpoint URL. Defaults to MINIO_ENDPOINT env var.
      access: Access key. Defaults to MINIO_LOCAL_AK env var.
      secret: Secret key. Defaults to MINIO_LOCAL_SK env var.
      multipart_threshold: File size (bytes) above which uploads are split into chunks.
      multipart_chunksize: Size of each upload chunk in bytes.
      max_concurrency: Number of chunks to upload in parallel.
      use_threads: Whether to use threads for transfers.
  """

  def __init__(
    self,
    endpoint=None,
    access=None,
    secret=None,
    multipart_threshold=None,
    multipart_chunksize=None,
    max_concurrency=None,
    use_threads=True,
  ):
    self.endpoint = endpoint or MINIO_ENDPOINT
    self.access = access or MINIO_LOCAL_AK
    self.secret = secret or MINIO_LOCAL_SK
    self.client = boto3.client(
      "s3",
      endpoint_url=self.endpoint,
      aws_access_key_id=self.access,
      aws_secret_access_key=self.secret,
      region_name="us-east-1",
      config=Config(
        signature_version="s3v4",
        s3={"addressing_style": "path"},
        max_pool_connections=MINIO_MAX_POOL_CONNECTIONS,
        tcp_keepalive=True,
        retries={"mode": "adaptive", "max_attempts": 5},
      ),
    )
    self.transfer_config = TransferConfig(
      multipart_threshold=multipart_threshold or MINIO_MULTIPART_THRESHOLD,
      multipart_chunksize=multipart_chunksize or MINIO_MULTIPART_CHUNKSIZE,
      max_concurrency=max_concurrency or MINIO_MAX_CONCURRENCY,
      use_threads=use_threads,
    )
    if not self.ping(self.client):
      raise IsauraError(f"Cannot reach the store at {self.endpoint}.")

  supports_cache = True  # head() and cache_id() below (isaura.cache)

  def head(self, bucket, key):
    """{"etag", "metadata"} of an object, or None if it does not exist; other errors raise."""
    try:
      r = self.client.head_object(Bucket=bucket, Key=key)
    except ClientError as e:
      if e.response.get("Error", {}).get("Code") in ("404", "NoSuchKey", "NotFound"):
        return None
      raise
    return {"etag": r["ETag"], "metadata": r.get("Metadata") or {}}

  def cache_id(self):
    """Folder name for this store in the local cache (host and port of its endpoint)."""
    return re.sub(r"[^A-Za-z0-9.-]", "_", self.endpoint.split("://", 1)[-1].strip("/"))

  def ping(self, store):
    """Return True if the MinIO health endpoint responds with 200, False otherwise."""
    try:
      url = f"{self.endpoint.rstrip('/')}/minio/health/ready"
      resp = requests.get(url, timeout=3)
      if resp.status_code == 200:
        logger.debug(f"MinIO server healthy at {url}")
        return True
      logger.error(
        f"MinIO health check failed. Maybe the minio containers not running[{resp.status_code}]: {resp.text.strip()}"
      )
    except requests.exceptions.RequestException as e:
      logger.error(f"MinIO health request error. Maybe the minio containers not running: {e}")
    except Exception as e:
      logger.error(f"Unexpected error during MinIO health check: {e}")
    return False

  def credential_check(self) -> bool:
    """Return True if the current credentials are accepted by the server."""
    try:
      self.client.list_buckets()
      return True
    except Exception:
      return False

  def ensure_bucket(self, bucket):
    """Create the bucket if it does not already exist. Raises IsauraError on failure."""
    try:
      self.client.head_bucket(Bucket=bucket)
    except Exception:
      try:
        self.client.create_bucket(Bucket=bucket)
      except Exception as e:
        raise IsauraError(f"Could not create project '{bucket}': {e}") from e

  def require_bucket(self, bucket):
    """Raise IsauraError with a helpful message if the bucket does not exist."""
    try:
      self.client.head_bucket(Bucket=bucket)
    except Exception:
      if bucket in (pub_bucket, priv_bucket) and self.endpoint == MINIO_ENDPOINT:
        # R5: the canonical local buckets come from `isaura engine --start`, not `isaura create`
        raise IsauraError(
          f"The local bucket '{bucket}' does not exist. It is created when the local store starts: "
          "run 'isaura engine --start', then try again."
        ) from None
      raise IsauraError(
        f"Project '{bucket}' does not exist. Run 'isaura info' to see available projects or "
        f"'isaura create -pn {bucket} --access <public|private>' to create it."
      ) from None

  def download_file(self, bucket, key, local):
    """Download an object from MinIO to a local path. Raises on missing key."""
    try:
      self.client.download_file(bucket, key, local, Config=self.transfer_config)
    except Exception as e:
      logger.debug(f"The file {key} is not found in bucket {bucket}. Details -> {e}")
      raise

  def upload_file(self, local, bucket, key, extra_args=None):
    """Upload a local file to MinIO at the given bucket and key."""
    self.client.upload_file(local, bucket, key, ExtraArgs=extra_args or {}, Config=self.transfer_config)

  def list_keys(self, bucket, prefix):
    """Yield all S3 object metadata dicts under the given prefix (paginated)."""
    p = self.client.get_paginator("list_objects_v2")
    for page in p.paginate(Bucket=bucket, Prefix=prefix):
      for obj in page.get("Contents", []):
        yield obj

  def delete_prefix(self, bucket, prefix):
    """Delete all objects under a prefix in batches of 1000. Returns the count deleted.

    R6: counts only what S3 confirms; objects S3 refused raise RuntimeError after every batch ran."""
    deleted, errors = 0, []

    def _flush(batch):
      nonlocal deleted
      resp = self.client.delete_objects(Bucket=bucket, Delete={"Objects": batch}) or {}
      deleted += len(resp.get("Deleted", []))
      errors.extend(resp.get("Errors", []))

    batch = []
    for obj in self.list_keys(bucket, prefix):
      batch.append({"Key": obj["Key"]})
      if len(batch) == 1000:
        _flush(batch)
        batch = []
    if batch:
      _flush(batch)
    if errors:
      shown = "; ".join(f"{e.get('Key')}: {e.get('Code')} {e.get('Message', '')}".strip() for e in errors[:5])
      raise RuntimeError(f"{len(errors)} object(s) in {bucket} could not be deleted ({deleted} were): {shown}")
    return deleted


class DuckDBMinio:
  """DuckDB connection for querying Parquet files directly on MinIO/S3.

  R7: one connection per store (endpoint and keys), shared by every object in this process
  that uses the same store, and created on the first query. A second store gets its own
  connection, so it can never re-point the first; code that never queries (wide reads, writes)
  never opens one or installs DuckDB's httpfs extension.

  Args:
      endpoint: MinIO HTTP endpoint URL.
      access: Access key.
      secret: Secret key.
  """

  _connections = {}  # (endpoint, access, secret) -> duckdb connection
  _lock = threading.Lock()

  def __init__(self, endpoint=None, access=None, secret=None):
    self.endpoint = endpoint or MINIO_ENDPOINT
    self.access = access or MINIO_LOCAL_AK
    self.secret = secret or MINIO_LOCAL_SK

  @property
  def con(self):
    """The connection for this store, created on first use."""
    key = (self.endpoint, self.access, self.secret)
    with DuckDBMinio._lock:
      con = DuckDBMinio._connections.get(key)
      if con is None:
        con = duckdb.connect(":memory:")
        con.execute(f"PRAGMA threads={cpu_cnt(ratio=1)};")
        con.execute("INSTALL httpfs; LOAD httpfs;")
        con.execute("SET s3_access_key_id=?", [self.access])
        con.execute("SET s3_secret_access_key=?", [self.secret])
        con.execute("SET s3_endpoint=?", [self.endpoint.replace("http://", "").replace("https://", "")])
        con.execute("SET s3_region='us-east-1';")
        con.execute("SET s3_use_ssl=?", [self.endpoint.startswith("https://")])
        con.execute("SET s3_url_style='path'")
        DuckDBMinio._connections[key] = con
      return con


def upload_or_raise(store, local, bucket, key, what):
  """S5: one attempt; boto already retries each S3 request (adaptive, MinioStore's client config)."""
  try:
    store.upload_file(local, bucket, key)
  except Exception as e:
    raise RuntimeError(f"{what} upload to {bucket}/{key} failed: {e}") from e


def bucket_access(store, bucket, tmpdir):
  """Access of a bucket: fixed for the canonical buckets, else its access.json (absent means public).

  P3: an unreadable file or a value other than public/private raises."""
  if bucket == pub_bucket:
    return "public"
  if bucket == priv_bucket:
    return "private"
  local = os.path.join(tmpdir, f"bucket_access_{uuid.uuid4().hex}.json")
  if not download_if_exists(store, bucket, ACCESS_FILE, local):
    return "public"
  with open(local, "r", encoding="utf-8") as f:
    raw = json.load(f)
  val = raw.get("access") if isinstance(raw, dict) else None
  acc = str(val or "").strip().lower()
  if acc not in ("public", "private"):
    raise ValueError(f"{bucket}/{ACCESS_FILE}: access is {val!r}, expected 'public' or 'private'")
  return acc


def download_if_exists(store, bucket, key, local):
  """Download key to local; False if it does not exist. Any other error raises, so callers
  never mistake an unreadable file for a missing one and overwrite it."""
  try:
    store.download_file(bucket, key, local)
    return True
  except FileNotFoundError:
    # Local stores (test fakes) signal a missing key this way; a missing local dir is a real error.
    if os.path.isdir(os.path.dirname(local) or "."):
      return False
    raise
  except ClientError as e:
    if e.response.get("Error", {}).get("Code") in ("404", "NoSuchKey"):
      return False
    raise
