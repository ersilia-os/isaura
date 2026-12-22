import atexit
import contextlib
import math
import os
import psutil
import re
import shutil
import tempfile
import threading
import time
import weakref

from isaura.const import (
  ACCESS_FILE, INDEX_FILE, TEMP_DIR,
)
from isaura.logging import logger

proc = psutil.Process(os.getpid())
_TEMP_DIRS = set()
_TEMP_DIRS_LOCK = threading.Lock()


def rss_mb():
  """Return the current process RSS memory usage in megabytes."""
  return proc.memory_info().rss / (1024 * 1024)


def log(msg):
  """Log a message at INFO level with a timestamp and current RSS."""
  logger.info(f"[{time.strftime('%H:%M:%S')}] {msg} | RSS={rss_mb():.1f} MB")


def avail_mem():
  """Return the number of bytes of available system memory."""
  return int(psutil.virtual_memory().available)


def mem_gb_lim(ratio=0.8, floor_gb=1):
  """Return a memory limit in GB as a fraction of available RAM, with a minimum floor.

  Args:
      ratio: Fraction of available memory to use (default 0.8).
      floor_gb: Minimum value to return in GB (default 1).
  """
  return max(floor_gb, int(avail_mem() * ratio / 1024**3))


def cpu_cnt(ratio=0.6):
  """Return a CPU thread count as a fraction of available cores, minimum 1.

  Args:
      ratio: Fraction of CPU cores to use (default 0.6).
  """
  return max(1, int(math.floor((os.cpu_count() or 1) * ratio)))


def cleanup_temp_dir(path):
  """Delete a temporary directory and remove it from the global tracking set."""
  if not path:
    return
  try:
    shutil.rmtree(path, ignore_errors=True)
  finally:
    with _TEMP_DIRS_LOCK:
      _TEMP_DIRS.discard(path)


def bind_temp_dirs(owner, *paths):
  """Register temp directories to be deleted when owner is garbage collected.

  Uses weakref finalizers so cleanup happens automatically even if close()
  is never called explicitly.

  Args:
      owner: Object whose lifetime governs the temp directories.
      *paths: Temp directory paths to register.

  Returns:
      List of weakref.finalize objects.
  """
  finalizers = [weakref.finalize(owner, cleanup_temp_dir, path) for path in paths if path]
  owner._temp_dir_finalizers = finalizers
  return finalizers


def release_temp_dirs(owner):
  """Immediately trigger and clear all registered temp dir finalizers for owner."""
  finalizers = list(getattr(owner, "_temp_dir_finalizers", []) or [])
  owner._temp_dir_finalizers = []
  for finalizer in finalizers:
    try:
      finalizer()
    except Exception:
      pass


@atexit.register
def _cleanup_registered_temp_dirs():
  with _TEMP_DIRS_LOCK:
    paths = list(_TEMP_DIRS)
  for path in paths:
    cleanup_temp_dir(path)


_STALE_SWEPT = False
_PID_IN_NAME = re.compile(r"^isaura_.*?_p(\d+)_")
LEGACY_TEMP_MAX_AGE_S = 24 * 3600


def _newest_mtime(path):
  newest = os.path.getmtime(path)
  for root, dirs, files in os.walk(path):
    for name in dirs + files:
      with contextlib.suppress(OSError):
        newest = max(newest, os.lstat(os.path.join(root, name)).st_mtime)
  return newest


def _tree_bytes(path):
  total = 0
  for root, _, files in os.walk(path):
    for name in files:
      with contextlib.suppress(OSError):
        total += os.lstat(os.path.join(root, name)).st_size
  return total


def sweep_stale_temp_dirs(directory=None, now=None):
  """R10: delete isaura_* temp folders left by crashed or killed runs. Returns (count, bytes).

  A folder named with its creator's process id is removed only when that process is gone;
  a folder from an older version (no id) only when nothing in it changed for 24 hours."""
  directory = directory or TEMP_DIR
  now = now or time.time()
  removed, freed = 0, 0
  try:
    names = os.listdir(directory)
  except OSError:
    return 0, 0
  for name in names:
    path = os.path.join(directory, name)
    if not name.startswith("isaura_") or not os.path.isdir(path) or os.path.islink(path):
      continue
    m = _PID_IN_NAME.match(name)
    try:
      if m:
        if int(m.group(1)) == os.getpid() or psutil.pid_exists(int(m.group(1))):
          continue
      elif now - _newest_mtime(path) < LEGACY_TEMP_MAX_AGE_S:
        continue
      size = _tree_bytes(path)
      shutil.rmtree(path)
      removed, freed = removed + 1, freed + size
    except OSError as e:
      logger.debug(f"could not remove leftover temp folder {path}: {e}")
  return removed, freed


def make_temp(pref):
  """Create a uniquely named temporary directory inside TEMP_DIR and track it for cleanup.

  The name carries this process id, so a later run can tell a crashed run's leftovers from a
  folder still in use. The first call in a process removes such leftovers (R10).

  Args:
      pref: Prefix for the directory name (e.g. "isaura_reader_").

  Returns:
      Absolute path to the created directory.
  """
  global _STALE_SWEPT
  os.makedirs(TEMP_DIR, exist_ok=True)
  if not _STALE_SWEPT:
    _STALE_SWEPT = True
    n, freed = sweep_stale_temp_dirs()
    if n:
      logger.info(f"Removed {n} leftover temporary folder(s) from earlier runs ({freed / 1024**2:,.0f} MB).")
  path = tempfile.mkdtemp(prefix=f"{pref}p{os.getpid()}_", dir=TEMP_DIR)
  with _TEMP_DIRS_LOCK:
    _TEMP_DIRS.add(path)
  return path


def get_base(mdi, ver):
  """Return the tranches key prefix for a model (e.g. "eos1234/v1/tranches")."""
  return f"{get_pref(mdi, ver)}/tranches"


def get_pref(mdi, ver):
  """Return the top-level key prefix for a model (e.g. "eos1234/v1")."""
  return f"{mdi}/{ver}"


def get_coll(mdi, ver):
  """Return the NNS collection name for a model (e.g. "eos1234_v1")."""
  return f"{mdi}_{ver}"


def hive_prefix(base):
  """Return the Hive-style data prefix for a model's Parquet chunks (base/data)."""
  return f"{base}/data"


def is_chunk_key(key):
  """True for a stored chunk file, .../chunk_<n>.parquet (S4: the one place that decides)."""
  return key.endswith(".parquet") and "/chunk_" in key


def chunk_index(key):
  """The n of .../chunk_<n>.parquet, or None."""
  try:
    return int(key.rsplit("/chunk_", 1)[1].split(".")[0])
  except (IndexError, ValueError):
    return None


def chunk_order(key):
  """Sort key: by chunk number, oldest first (P8 numbers grow with time); unnumbered last."""
  n = chunk_index(key)
  return (n is None, n or 0, key)


def list_chunks(store, bucket, base):
  """[(key, size)] of a model's chunk files under base (e.g. "eos1234/v1/tranches"), oldest first."""
  objs = store.list_keys(bucket, f"{hive_prefix(base.strip('/'))}/")
  return sorted(((o["Key"], int(o.get("Size") or 0)) for o in objs if is_chunk_key(o["Key"])),
                key=lambda ks: chunk_order(ks[0]))


def get_files_glob(bucket, base):
  """Return an S3 glob URI matching all Parquet chunk files for a model."""
  return f"s3://{bucket}/{base}/*/chunk_*.parquet"


def get_keys(file, base):
  """Return the full MinIO key for a metadata file under a model's base prefix."""
  return f"{base}/{file}"


def get_idx_key(base):
  """Return the MinIO key for a model's JSON index file."""
  return get_keys(INDEX_FILE, base)


def get_acc_key(base):
  """Return the MinIO key for a model's access metadata file."""
  return get_keys(ACCESS_FILE, base)

