"""Local copies of a model's small files (Bloom filter, index.sqlite) for reads, reused while the
stored object's ETag is unchanged (WS4.1). Off for stores without `head`, or with ISAURA_CACHE_MAX_GB=0."""

import contextlib
import hashlib
import os
import shutil
import uuid
from isaura.const import CACHE_DIR, CACHE_MAX_GB
from isaura.logging import logger
from isaura.storage import download_if_exists


def enabled(store):
  return CACHE_MAX_GB > 0 and getattr(store, "supports_cache", False) is True


def _entry(store, bucket, key, etag):
  """Cache path of one stored version; the ETag is in the name, so a new version is a new file."""
  tag = hashlib.sha1(etag.encode()).hexdigest()[:16]
  return os.path.join(CACHE_DIR, store.cache_id(), bucket, f"{key}.{tag}")


def _keep(local, store, bucket, key, etag):
  """Copy local into the cache as this version; older versions of the key are dropped. Never raises."""
  dst = _entry(store, bucket, key, etag)
  tmp = None
  try:
    os.makedirs(CACHE_DIR, mode=0o700, exist_ok=True)  # index.sqlite lists molecules, private ones too: owner only
    os.makedirs(os.path.dirname(dst), mode=0o700, exist_ok=True)
    tmp = f"{dst}.{uuid.uuid4().hex}.tmp"
    shutil.copyfile(local, tmp)
    os.replace(tmp, dst)
    prefix = os.path.basename(key) + "."
    for name in os.listdir(os.path.dirname(dst)):
      if name.startswith(prefix) and name != os.path.basename(dst) and not name.endswith(".tmp"):
        with contextlib.suppress(OSError):
          os.remove(os.path.join(os.path.dirname(dst), name))
    _evict()
  except OSError as e:
    logger.debug(f"[cache] could not keep {bucket}/{key}: {e}")
    if tmp is not None:
      with contextlib.suppress(OSError):
        os.remove(tmp)


def _evict():
  """Delete the least recently used copies until the cache fits in CACHE_MAX_GB."""
  files = []
  for root, _, names in os.walk(CACHE_DIR):
    for n in names:
      p = os.path.join(root, n)
      with contextlib.suppress(OSError):
        st = os.stat(p)
        files.append((st.st_mtime, st.st_size, p))
  total, limit = sum(f[1] for f in files), CACHE_MAX_GB * 1024**3
  for _, size, p in sorted(files):
    if total <= limit:
      break
    with contextlib.suppress(OSError):
      os.remove(p)
      total -= size


def download(store, bucket, key, local):
  """download_if_exists, served from the cache when the stored ETag matches a kept copy."""
  if not enabled(store):
    return download_if_exists(store, bucket, key, local)
  head = store.head(bucket, key)
  if head is None:
    return False
  hit = _entry(store, bucket, key, head["etag"])
  try:
    shutil.copyfile(hit, local)
    os.utime(hit)  # recently used: evicted last
    logger.debug(f"[cache] {bucket}/{key} unchanged, local copy used")
    return True
  except OSError:
    pass
  if not download_if_exists(store, bucket, key, local):
    return False
  after = store.head(bucket, key)
  if after is not None and after["etag"] == head["etag"]:  # unchanged during the download
    _keep(local, store, bucket, key, head["etag"])
  return True
