"""Looking after stored models: catalog (IsauraInspect), stats (IsauraStat), molecule removal."""

import csv
import datetime
import json
import os
import pandas as pd
import pyarrow.parquet as pq
import uuid
from botocore.exceptions import ClientError
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from rich.progress import BarColumn, Progress, SpinnerColumn, TextColumn, TimeElapsedColumn
from isaura.const import (
  CATALOG_FILE, DEFAULT_BUCKET_NAME as PUB, DEFAULT_PRIVATE_BUCKET_NAME as PRI, INDEX_FILE,
  INDEX_SQLITE_FILE, MINIO_ENDPOINT_CLOUD,
)
from isaura.errors import IsauraError
from isaura.logging import logger
from isaura.metadata import fetch_schema_from_github
from isaura.parquet import parquet_writer_kwargs
from isaura.utils import (
  bind_temp_dirs, chunk_order, get_acc_key, get_base, get_idx_key, is_chunk_key, list_chunks, make_temp,
  release_temp_dirs,
)
from isaura.storage import _S3RangeFile, cloud_credentials, MinioStore
from isaura.index import (
  BloomIndex, build_location_index, drop_repeated_keys, read_complete_keys, scan_chunk_locations,
  upload_catalog_json,
)
from isaura.read import molecule_header


class IsauraMolRemover:
  """Removes specific molecules from a model's stored data in a bucket.

  Downloads each Parquet chunk, filters out the requested rows, and re-uploads
  the modified chunks. Rebuilds the Bloom filter and indexes from the surviving
  chunk files, and updates the per-model access.json and catalog.json.

  Args:
      model_id: Ersilia model identifier.
      model_version: Model version string.
      bucket: Target MinIO bucket.
      input_csv: Path to a CSV file with an "input" or "smiles" column.
  """

  def __init__(self, model_id, model_version, bucket, input_csv):
    self.model_id = model_id
    self.model_version = model_version
    self.bucket = bucket
    self.input_csv = input_csv
    self.base_prefix = get_base(model_id, model_version)
    self.store = MinioStore()
    self.store.require_bucket(bucket)
    self.tmpdir = make_temp("isaura_mol_remover_")
    bind_temp_dirs(self, self.tmpdir)

  def _read_inputs(self):
    """Parse the input CSV and return a list of molecule strings."""
    inputs = []
    with open(self.input_csv, newline="", encoding="utf-8") as f:
      for row in csv.DictReader(f):
        v = (row.get("input") or row.get("smiles") or "").strip()
        if v:
          inputs.append(v)
    return inputs

  def _list_chunk_keys(self):
    """This model's chunk keys, oldest first."""
    return [k for k, _ in list_chunks(self.store, self.bucket, self.base_prefix)]

  def _rewrite_chunk(self, chunk_key, to_remove):
    """Download a chunk, filter out to_remove rows, re-upload (or delete if empty). Errors raise (C9).

    Returns:
        Tuple of (rows_before, rows_after).
    """
    import pyarrow as pa
    import pyarrow.compute as pc
    local = os.path.join(self.tmpdir, f"chunk_dl_{uuid.uuid4().hex}.parquet")
    local_out = os.path.join(self.tmpdir, f"chunk_out_{uuid.uuid4().hex}.parquet")
    try:
      self.store.download_file(self.bucket, chunk_key, local)
      pf = pq.ParquetFile(local)
      schema_names = pf.schema_arrow.names
      input_col = next((c for c in ["input", "smiles"] if c in schema_names), schema_names[0])
      input_idx = schema_names.index(input_col)
      rows_before = pf.metadata.num_rows
      # Rewrite with the SAME codec/settings the write path uses (zstd + wide dict/stats off),
      # derived from the descriptor width — otherwise ParquetWriter defaults to snappy and the
      # surviving chunk re-compresses larger (a delete would grow the model on disk).
      output_dim = sum(1 for c in schema_names if c not in ("key", "input", "smiles"))
      ctor_kw, _ = parquet_writer_kwargs(output_dim)
      # Stream the chunk in row batches rather than pf.read().to_pandas(), so
      # peak RAM stays bounded no matter how large the chunk is (legacy chunks
      # can hold 100k+ rows of a very wide model — a full read would OOM).
      remove_set = pa.array(list(to_remove), type=pa.string())
      writer = None
      rows_after = 0
      try:
        for batch in pf.iter_batches(batch_size=10000):
          col = pc.utf8_trim_whitespace(batch.column(input_idx).cast(pa.string()))
          kept = batch.filter(pc.invert(pc.is_in(col, value_set=remove_set)))
          if kept.num_rows == 0:
            continue
          if writer is None:
            writer = pq.ParquetWriter(local_out, batch.schema, **ctor_kw)
          writer.write_batch(kept)
          rows_after += kept.num_rows
      finally:
        if writer is not None:
          writer.close()
      if rows_after == 0:
        self.store.client.delete_object(Bucket=self.bucket, Key=chunk_key)
        logger.debug(f"[remove] deleted empty chunk {chunk_key}")
      else:
        self.store.upload_file(local_out, self.bucket, chunk_key)
        logger.debug(f"[remove] rewrote chunk {chunk_key}: {rows_before}→{rows_after} rows")
      return (rows_before, rows_after)
    finally:
      for f in [local, local_out]:
        try:
          os.remove(f)
        except Exception:
          pass

  def _has_file(self, name):
    """Whether {base}/name exists; only a 404 means absent (other errors raise)."""
    try:
      self.store.client.head_object(Bucket=self.bucket, Key=f"{self.base_prefix}/{name}")
      return True
    except ClientError as e:
      if e.response.get("Error", {}).get("Code") in ("404", "NoSuchKey", "NotFound"):
        return False
      raise

  def _has_index_sqlite(self):
    """Return True if this model has an index.sqlite in the bucket."""
    return self._has_file(INDEX_SQLITE_FILE)

  def _delete_index_sqlite(self):
    """Drop index.sqlite (readers then fall back to a full scan)."""
    try:
      self.store.client.delete_object(Bucket=self.bucket, Key=f"{self.base_prefix}/{INDEX_SQLITE_FILE}")
    except Exception:
      pass

  def _update_access_json(self, to_remove):
    """Remove deleted molecules from the per-model access.json and re-upload."""
    acc_key = get_acc_key(self.base_prefix)
    local = os.path.join(self.tmpdir, f"access_upd_{uuid.uuid4().hex}.json")
    try:
      self.store.download_file(self.bucket, acc_key, local)
      with open(local, "r", encoding="utf-8") as f:
        data = json.load(f)
      if isinstance(data, list):
        filtered = [d for d in data if (d.get("input") or "").strip() not in to_remove]
        with open(local, "w", encoding="utf-8") as f:
          json.dump(filtered, f, indent=2)
        self.store.upload_file(local, self.bucket, acc_key)
        logger.debug(f"[remove] access.json: {len(data)}→{len(filtered)}")
    except Exception as e:
      logger.debug(f"[remove] access.json update skipped: {e}")
    finally:
      try:
        os.remove(local)
      except Exception:
        pass

  def remove(self, show_progress=True):
    """Remove the specified molecules from the store.

    Returns:
        Tuple of (n_removed, n_not_found).
    """
    to_remove_list = self._read_inputs()
    if not to_remove_list:
      raise IsauraError("No valid molecules found in the input file.")
    to_remove = set(to_remove_list)

    # C9: membership from the Bloom filter for every model (wide writers stopped updating index.json).
    bi = BloomIndex(self.store, self.bucket, self.base_prefix, self.tmpdir, load_index=False)
    if len(bi.sbf) == 0:
      raise IsauraError(f"No index found for {self.model_id}/{self.model_version} in {self.bucket}.")
    has_json_index = self._has_file(INDEX_FILE)
    had_index_sqlite = self._has_index_sqlite()
    actually_present = {k for k in to_remove if bi.seen(k)}
    n_not_found = len(to_remove) - len(actually_present)

    if not actually_present:
      return (0, len(to_remove))

    chunk_keys = self._list_chunk_keys()
    if not chunk_keys:
      raise IsauraError(f"No chunk files found for {self.model_id}/{self.model_version} in {self.bucket}.")

    total_removed = 0
    failed = []
    progress = None
    task_id = None
    try:
      if show_progress:
        progress = Progress(
          SpinnerColumn(),
          TextColumn("[progress.description]{task.description}"),
          BarColumn(),
          TextColumn("{task.completed}/{task.total}"),
          TimeElapsedColumn(),
          console=logger.console,
          transient=False,
        )
        progress.__enter__()
        task_id = progress.add_task(
          f"Removing from [bold]{self.model_id}[/bold] → [bold]{self.bucket}[/bold]",
          total=len(chunk_keys),
        )
      for key in chunk_keys:
        try:
          rows_before, rows_after = self._rewrite_chunk(key, actually_present)
          total_removed += rows_before - rows_after
        except Exception as e:
          logger.error(f"[remove] chunk {key}: {e}")
          failed.append((key, e))
        if progress is not None and task_id is not None:
          progress.advance(task_id, 1)
    finally:
      if progress is not None:
        progress.__exit__(None, None, None)
    if failed:  # C9: leave the filter, indexes, access.json and catalog untouched; a re-run finishes
      raise RuntimeError(
        f"[remove] {len(failed)} of {len(chunk_keys)} chunk(s) could not be rewritten "
        f"(first: {failed[0][0]}: {failed[0][1]}); the Bloom filter and indexes were left unchanged, "
        "so the molecules still count as stored. Re-run remove to finish."
      )

    from pybloom_live import ScalableBloomFilter

    # C9: rebuild the filter and indexes from the surviving chunk files, one location per key.
    sink = scan_chunk_locations(self.store, self.bucket, self.base_prefix, self.tmpdir)
    try:
      sink._drain()
      drop_repeated_keys(sink.conn)
      remaining_keys = [r[0] for r in sink.conn.execute("SELECT key FROM loc")]
      entries = len(remaining_keys)
      bi.sbf = ScalableBloomFilter(
        mode=ScalableBloomFilter.SMALL_SET_GROWTH, initial_capacity=max(1000000, entries), error_rate=1e-14
      )
      for k in remaining_keys:
        bi.sbf.add(k)
      # index.json values are dummy [1, 1] coordinates (narrow keeps the file; nothing reads them).
      bi.index = dict.fromkeys(remaining_keys, [1, 1]) if has_json_index else None
      del remaining_keys
      bi._added = 1
      bi.persist()  # bloom (+ index.json when the model has one)
      if had_index_sqlite or not has_json_index:
        if entries > 0:
          build_location_index(sink, self.store, self.bucket, self.base_prefix, replace=True)
        else:
          self._delete_index_sqlite()
    finally:
      sink.close()

    self._update_access_json(actually_present)

    remaining_chunks = self._list_chunk_keys()
    upload_catalog_json(
      self.store, self.bucket, self.base_prefix, entries, len(remaining_chunks), self.tmpdir
    )

    return (total_removed, n_not_found)

  def close(self):
    """Release temporary directories."""
    release_temp_dirs(self)

  def __enter__(self):
    return self

  def __exit__(self, et, ev, tb):
    self.close()


class IsauraInspect:
  """Inspects models, buckets, and inputs in MinIO without modifying any data.

  Supports both local and cloud MinIO. Provides methods for listing models,
  checking which inputs are available, counting rows, and reading Parquet
  metadata (columns, row counts) via HTTP range requests to avoid full downloads.

  Args:
      model_id: If set, scopes all operations to this model.
      model_version: If set, further scopes to this version.
      cloud: If True, connects to cloud MinIO using cloud credentials.
      project_name: If set, operates on a custom bucket instead of the defaults.
      access: Which buckets to inspect — "public", "private", or "both".
      endpoint: Custom MinIO endpoint. Ignored if cloud=True.
      parquet_block_size: Block size for _S3RangeFile when reading Parquet metadata.
      max_small_json_bytes: Size limit for JSON files fetched inline (larger files are skipped).
  """

  def __init__(
    self,
    model_id=None,
    model_version=None,
    cloud=False,
    project_name=None,
    access="both",
    endpoint=None,
    parquet_block_size=262144,
    max_small_json_bytes=20000000,
  ):
    self.model_id, self.model_version = (model_id, model_version)
    self.cloud, self.project_name, self.access = (cloud, project_name, access)
    self.endpoint = MINIO_ENDPOINT_CLOUD if cloud else endpoint
    self.parquet_block_size = int(parquet_block_size)
    self.max_small_json_bytes = int(max_small_json_bytes)
    self._cache = {}
    self._rowcount_cache = {}

  def buckets(self):
    """Return the list of bucket names to operate on based on access and project_name."""
    if self.project_name:
      return [self.project_name]
    if self.access == "public":
      return [PUB]
    if self.access == "private":
      return [PRI]
    return [PUB, PRI]

  def _creds(self, bucket):
    """Return MinioStore constructor kwargs for the given bucket (local or cloud credentials)."""
    if not self.cloud:
      return {"endpoint": self.endpoint}
    return cloud_credentials(bucket)

  def _clients(self, bucket):
    k = (bucket, self.cloud, self.endpoint)
    if k not in self._cache:
      c = self._creds(bucket)
      self._cache[k] = (MinioStore(**c),)
    return self._cache[k]

  def _client(self, bucket):
    return self._clients(bucket)[0].client

  def _paginator(self, bucket):
    return self._client(bucket).get_paginator("list_objects_v2")

  def list_prefixes(self, bucket, prefix=""):
    """Yield common prefixes (virtual directories) under prefix, one level deep."""
    p = self._paginator(bucket)
    for page in p.paginate(Bucket=bucket, Prefix=prefix, Delimiter="/"):
      for cp in page.get("CommonPrefixes", []):
        yield cp["Prefix"]

  def iter_object_meta(self, bucket, prefix=""):
    """Yield metadata dicts (Key, Size, LastModified, ETag, StorageClass) for all objects under prefix."""
    p = self._paginator(bucket)
    for page in p.paginate(Bucket=bucket, Prefix=prefix):
      for obj in page.get("Contents", []):
        yield {
          "Key": obj.get("Key", ""),
          "Size": obj.get("Size", 0),
          "LastModified": obj.get("LastModified"),
          "ETag": obj.get("ETag"),
          "StorageClass": obj.get("StorageClass"),
        }

  def get_json(self, bucket, key, max_bytes=None):
    """Fetch and parse a JSON object from MinIO. Returns None if too large or on error."""
    client = self._client(bucket)
    lim = self.max_small_json_bytes if max_bytes is None else int(max_bytes)
    try:
      try:
        h = client.head_object(Bucket=bucket, Key=key)
        if h and int(h.get("ContentLength", 0) or 0) > lim:
          return None
      except Exception:
        pass
      o = client.get_object(Bucket=bucket, Key=key)
      body = o["Body"].read()
      try:
        o["Body"].close()
      except Exception:
        pass
      return json.loads(body.decode("utf-8"))
    except Exception:
      return None

  def iter_models(self, bucket, prefix_filter=""):
    """Yield (model_id, model_version) tuples for all models found in the bucket."""
    if self.model_id:
      m = self.model_id
      if self.model_version:
        yield (m, self.model_version)
        return
      for v_pref in self.list_prefixes(bucket, f"{m}/"):
        mv = v_pref[len(f"{m}/") :].strip("/")
        if mv:
          yield (m, mv)
      return
    for m_pref in self.list_prefixes(bucket, ""):
      mid = m_pref.strip("/")
      if prefix_filter and (not mid.startswith(prefix_filter)):
        continue
      for v_pref in self.list_prefixes(bucket, m_pref):
        mv = v_pref[len(m_pref) :].strip("/")
        if mv:
          yield (mid, mv)

  def _tmp(self):
    """Lazily create a temp dir for this inspector (used for index.sqlite fallback downloads)."""
    if not getattr(self, "_tmpdir", None):
      self._tmpdir = make_temp("isaura_inspect_")
    return self._tmpdir

  def load_index(self, bucket, model_id, model_version, force=False):
    """Return a {key: True}-style membership map for a model. Prefers the legacy JSON index;
    for new-style wide models (no JSON) falls back to keys from index.sqlite. Returns {} in
    cloud mode unless force (keeps cloud inspects lightweight)."""
    base = get_base(model_id, model_version)
    if self.cloud and not force:
      return {}
    j = self.get_json(bucket, get_idx_key(base), max_bytes=10**18)
    if j:
      return j
    keys, rebuilt = read_complete_keys(self._clients(bucket)[0], bucket, base, self._tmp())
    if rebuilt is not None:
      rebuilt.close()
    return {k: True for k in keys} if keys else {}

  def _indices_union(self, force=False):
    union, owner = ({}, {})
    for b in self.buckets():
      for mid, mv in self.iter_models(b):
        idx = self.load_index(b, mid, mv, force=force)
        for smi in idx.keys():
          if smi not in union:
            union[smi] = True
            owner[smi] = b
    return (union, owner)

  def _bloom_seen(self, wanted):
    """Inputs the Bloom filter of any selected model claims; the same membership test read uses (C12)."""
    found, todo = set(), set(wanted)
    for b in self.buckets():
      store = self._clients(b)[0]
      for mid, mv in self.iter_models(b):
        if not todo:
          return found
        d = os.path.join(self._tmp(), f"bloom_{uuid.uuid4().hex}")
        bi = BloomIndex(store, b, get_base(mid, mv), d, load_index=False)
        hits = {v for v in todo if bi.seen(v)}
        found |= hits
        todo -= hits
    return found

  def inspect_inputs(self, input_csv, output_csv=None):
    """Check which inputs from input_csv are available in the store.

    Returns a DataFrame with a single column: input. Raises ValueError without an input/smiles column.
    """
    with open(input_csv, newline="", encoding="utf-8") as f:
      reader = csv.DictReader(f)
      col = molecule_header(reader.fieldnames or [], input_csv)  # C12: same header rule as read
      wanted = [v for v in ((r.get(col) or "").strip() for r in reader) if v]
    found = self._bloom_seen(wanted)
    df = pd.DataFrame([{"input": s} for s in wanted if s in found])
    if output_csv:
      df.to_csv(output_csv, index=False)
    return df

  def parquet_num_rows(self, bucket, parquet_key, size=None):
    """Read the row count from a Parquet file's footer without downloading the full file.

    Uses _S3RangeFile for range-based HTTP access. Returns None on failure.
    Results are cached for the lifetime of this instance.
    """
    if pq is None or not parquet_key:
      return None
    ck = (bucket, parquet_key)
    if ck in self._rowcount_cache:
      return self._rowcount_cache[ck]
    client = self._client(bucket)
    try:
      if size is None:
        h = client.head_object(Bucket=bucket, Key=parquet_key)
        size = int(h.get("ContentLength", 0) or 0)
      size = int(size or 0)
      if size <= 0:
        return None
      f = _S3RangeFile(client, bucket, parquet_key, size=size, block_size=self.parquet_block_size)
      pf = pq.ParquetFile(f)
      md = pf.metadata
      n = int(md.num_rows) if md is not None else None
      try:
        f.close()
      except Exception:
        pass
      if n is not None:
        self._rowcount_cache[ck] = n
      return n
    except Exception:
      return None

  def model_listing(self, bucket, prefix=""):
    """S4: one LIST, grouped by model: {(mid, mv): {"chunks": [(key, size)], "bytes", "catalog"}}.

    "bytes" counts every file of the model (chunks, Bloom filter, indexes, catalog). A model_id
    (and model_version) given at construction limits the listing to it.
    """
    if self.model_id:
      prefix = f"{self.model_id}/" + (f"{self.model_version}/" if self.model_version else "")
    out = defaultdict(lambda: {"chunks": [], "bytes": 0, "catalog": None})
    for obj in self.iter_object_meta(bucket, prefix):
      k = obj.get("Key", "")
      parts = k.split("/")
      if len(parts) < 3:  # model/version/... ; skips the bucket's own access.json
        continue
      d = out[(parts[0], parts[1])]
      size = int(obj.get("Size") or 0)
      d["bytes"] += size
      if k.endswith(f"/{CATALOG_FILE}"):
        d["catalog"] = k
      elif is_chunk_key(k):
        d["chunks"].append((k, size))
    for d in out.values():
      d["chunks"].sort(key=lambda ks: chunk_order(ks[0]))
    return dict(out)

  def molecule_counts(self, bucket, listing):
    """S4: {model: molecules}: catalog.json entries, else the sum of its chunk footers' row counts."""
    counts = {}
    with_cat = [(m, d["catalog"]) for m, d in listing.items() if d["catalog"]]
    if with_cat:
      with ThreadPoolExecutor(max_workers=min(16, len(with_cat))) as pool:
        for (m, _), cat in zip(with_cat, pool.map(lambda mc: self.get_json(bucket, mc[1]), with_cat)):
          if cat and "entries" in cat:
            counts[m] = int(cat["entries"])
    tasks = [(m, k, sz) for m, d in listing.items() if m not in counts for k, sz in d["chunks"]]
    sums = defaultdict(int)
    if tasks:
      with ThreadPoolExecutor(max_workers=min(16, len(tasks))) as pool:
        for (m, _, _), n in zip(tasks, pool.map(lambda t: self.parquet_num_rows(bucket, t[1], t[2]), tasks)):
          sums[m] += int(n or 0)
    return {m: counts.get(m, sums.get(m, 0)) for m in listing}

  def inspect_models(self, bucket, prefix_filter=""):
    """One row per model: molecules, size of all its files and chunk count, the same way locally and
    on the cloud (S4)."""
    listing = self.model_listing(bucket, prefix_filter)
    counts = self.molecule_counts(bucket, listing)
    return [
      {"bucket": bucket, "model_id": mid, "model_version": mv, "model": f"{mid}/{mv}",
       "entries": counts[(mid, mv)], "size": self._fmt_size(d["bytes"]), "chunks": len(d["chunks"])}
      for (mid, mv), d in sorted(listing.items())
    ]

  @staticmethod
  def _fmt_size(b):
    """Human-readable, color-tiered byte size for catalog tables (rich markup)."""
    if b >= 1 << 30:
      return f"[bold red]{b / (1 << 30):.1f} GB[/]"
    if b >= 100 * (1 << 20):
      return f"[yellow]{b / (1 << 20):.1f} MB[/]"
    if b >= 1 << 20:
      return f"[green]{b / (1 << 20):.1f} MB[/]"
    if b >= 1 << 10:
      return f"[dim]{b / (1 << 10):.1f} KB[/]"
    return f"[dim]{b} B[/]"

  def parquet_columns(self, bucket, parquet_key):
    """Return the column names of a Parquet file by reading its footer via range request."""
    if not parquet_key or pq is None:
      return None
    client = self._client(bucket)
    try:
      h = client.head_object(Bucket=bucket, Key=parquet_key)
      size = int(h.get("ContentLength", 0) or 0)
      if size <= 0:
        return None
      f = _S3RangeFile(client, bucket, parquet_key, size=size, block_size=self.parquet_block_size)
      pf = pq.ParquetFile(f)
      cols = list(pf.schema_arrow.names)
      try:
        f.close()
      except Exception:
        pass
      return cols
    except Exception:
      return None


class IsauraStat:
  """Computes storage statistics across all models in one or more buckets.

  Produces a JSON report with per-model molecule counts, storage sizes, column
  counts, and GitHub metadata. In cloud mode uses a fast parallel path
  (_compute_cloud) that makes a single LIST per bucket and fetches counts from
  catalog.json. In local mode reads the full JSON index for exact counts.

  Args:
      project_name: If set, scopes stats to a custom bucket.
      access: Which buckets to include — "public", "private", or "both".
      cloud: If True, connects to cloud MinIO.
      endpoint: Custom MinIO endpoint.
      include_columns: If True, reads the number of output columns from each model's first chunk.
      include_column_names: If True, also includes the full list of column names.
      schema_version: Version tag included in the output JSON.
      producer: Producer label included in the output JSON.
      max_workers: Max parallel threads for fetching model data.
  """

  _MAX_WORKERS = 8

  def __init__(
    self,
    project_name=None,
    access="both",
    cloud=False,
    endpoint=None,
    include_columns=True,
    include_column_names=False,
    schema_version="1",
    producer="isaura stats",
    max_workers=None,
  ):
    self.insp = IsauraInspect(cloud=cloud, project_name=project_name, access=access, endpoint=endpoint)
    self.include_columns = bool(include_columns)
    self.include_column_names = bool(include_column_names)
    self.schema_version = str(schema_version)
    self.producer = str(producer)
    self.max_workers = int(max_workers) if max_workers is not None else self._MAX_WORKERS

  def _percentile(self, sorted_vals, p):
    """Return the p-th percentile of a pre-sorted list, or None if empty."""
    if not sorted_vals:
      return None
    n = len(sorted_vals)
    i = int(round(p / 100.0 * (n - 1)))
    i = max(0, min(i, n - 1))
    return sorted_vals[i]

  def _model_row(self, bucket, mid, mv, info, molecules):
    """Stats row for one model: counts and sizes from IsauraInspect (S4), plus metadata and columns."""
    cols = None
    if self.include_columns and info["chunks"]:
      cols = self.insp.parquet_columns(bucket, info["chunks"][0][0])
    row = {
      "bucket": bucket, "model_id": mid, "model_version": mv,
      "model_key": f"{bucket}:{mid}:{mv}", "model": f"{mid}/{mv}",
      "molecules": molecules, "total_bytes": info["bytes"],
      "total_gb": round(info["bytes"] / 1024**3, 6),
      "n_columns": len(cols) if cols else None, "metadata": fetch_schema_from_github(mid),
    }
    if self.include_column_names:
      row["columns"] = cols
    return row

  def _models_per_molecule(self, jobs):
    """Local only: how many models hold each molecule, from each model's index."""
    per = Counter()
    for b, mid, mv, _, _ in jobs:
      per.update(self.insp.load_index(b, mid, mv).keys())
    return per

  def compute(self):
    """Compute and return the full stats report as a dict.

    Molecule counts and sizes come from IsauraInspect, as for `isaura catalog` (S4). Locally the
    report also counts how many models hold each molecule (from the indexes).

    Returns:
        Dict with schema_version, generated_at_utc, models list, and aggregate stats.
    """
    generated_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    buckets = self.insp.buckets()
    jobs = []
    for b in buckets:
      listing = self.insp.model_listing(b)
      counts = self.insp.molecule_counts(b, listing)
      jobs += [(b, mid, mv, info, counts[(mid, mv)]) for (mid, mv), info in sorted(listing.items())]
    models = []
    if jobs:
      with ThreadPoolExecutor(max_workers=min(self.max_workers, len(jobs))) as pool:
        models = list(pool.map(lambda j: self._model_row(*j), jobs))
    per = Counter() if self.insp.cloud else self._models_per_molecule(jobs)
    counts = sorted(per.values())
    hist = Counter(counts)
    return {
      "schema_version": self.schema_version,
      "producer": self.producer,
      "generated_at_utc": generated_at,
      "buckets": buckets,
      "models_total": len(models),
      "models_total_by_bucket": dict(Counter(m["bucket"] for m in models)),
      "models": models,
      "models_per_molecule": {
        "molecules_total_unique": len(per) if per else sum(m["molecules"] for m in models),
        "min": min(counts) if counts else None,
        "max": max(counts) if counts else None,
        "p50": self._percentile(counts, 50),
        "p95": self._percentile(counts, 95),
        "histogram": [{"models": k, "molecules": v} for k, v in sorted(hist.items())],
      },
    }

  def write_json(self, output_path):
    """Compute stats and write the result to output_path as formatted JSON.

    Uses an atomic write (tmp file + rename) to avoid leaving a partial file.

    Returns:
        The output_path that was written.
    """
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    tmp = output_path + ".tmp"
    data = self.compute()
    with open(tmp, "w", encoding="utf-8") as f:
      json.dump(data, f, indent=2, ensure_ascii=False)
    os.replace(tmp, output_path)
    return output_path
