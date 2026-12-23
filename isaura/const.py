import os
from pathlib import Path

import psutil


def write_private_file(path, text):
  """Write text readable by the owner only (P11: ~/.isaura/.env holds cloud secrets)."""
  path = Path(path)
  path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
  os.chmod(path.parent, 0o700)
  fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
  os.fchmod(fd, 0o600)  # O_CREAT's mode is ignored for an existing file
  with os.fdopen(fd, "w") as f:
    f.write(text)


# --- Settings (R2) -----------------------------------------------------------------------------
# Every setting is ISAURA_<NAME>. Lookup order: shell ISAURA_<NAME>, shell <NAME> (old name,
# deprecated, warned once; never for generic names), ~/.isaura/.env ISAURA_<NAME>, then its old
# <NAME>. Importing isaura writes nothing and does not change os.environ.
ENV_FILE = Path.home() / ".isaura" / ".env"
PREFIX = "ISAURA_"
RENAMED = {"STORE_DIRECTORY": "ISAURA_TEMP_DIR"}  # old name -> new name, when not PREFIX + old
NO_SHELL_FALLBACK = {"BATCH", "TIMEOUT", "FLUSH_EVERY", "STORE_DIRECTORY"}  # too generic
NO_OLD_NAME = {"NNS_ENDPOINT"}  # S9: old configure wrote it into every .env, so only the new name counts
DEPRECATED_SHELL_NAMES = []  # old names read from the shell, for the warning below


def read_env_file(path=ENV_FILE):
  """Key/value pairs of a .env file (comments and blanks ignored); {} if it does not exist."""
  out = {}
  try:
    text = Path(path).read_text()
  except OSError:
    return out
  for line in text.splitlines():
    line = line.strip()
    if line and not line.startswith("#") and "=" in line:
      k, _, v = line.partition("=")
      out[k.strip()] = v.strip().strip('"').strip("'")
  return out


def new_name(old):
  return RENAMED.get(old, old if old.startswith(PREFIX) else PREFIX + old)


_FILE = read_env_file()


def _raw(name):
  """(value, variable it came from) for a setting known by its old name, or (None, None)."""
  new = new_name(name)
  if os.environ.get(new, "") != "":
    return os.environ[new], new
  if name in NO_OLD_NAME:
    return (_FILE[new], new) if _FILE.get(new, "") != "" else (None, None)
  if name != new and name not in NO_SHELL_FALLBACK and os.environ.get(name, "") != "":
    DEPRECATED_SHELL_NAMES.append(name)
    return os.environ[name], name
  for key in (new, name):
    if _FILE.get(key, "") != "":
      return _FILE[key], key
  return None, None


def _parsed(name, default, parse, what):
  value, src = _raw(name)
  if value is None:
    return default
  try:
    return parse(value)
  except ValueError:
    if src == name and name != new_name(name):  # an old name: probably another program's variable
      DEPRECATED_SHELL_NAMES.append(f"{name} (ignored: {value!r} is not {what})")
      return default
    raise ValueError(f"isaura setting {src}={value!r}: expected {what}") from None


def _str(name, default=None):
  value, _ = _raw(name)
  return default if value is None else value


def _int(name, default):
  return _parsed(name, default, int, "a whole number")


def _float(name, default):
  return _parsed(name, default, float, "a number")


def _bool(name, default=False):
  def parse(v):
    v = v.strip().lower()
    if v in ("1", "true", "yes", "on"):
      return True
    if v in ("0", "false", "no", "off"):
      return False
    raise ValueError(v)
  return _parsed(name, default, parse, "true or false")


def tighten_env_file(path=ENV_FILE):
  """P11: make an existing ~/.isaura/.env (cloud secrets) owner-only. Called by the CLI, not at import."""
  path = Path(path)
  if path.exists() and path.stat().st_mode & 0o077:
    os.chmod(path.parent, 0o700)
    os.chmod(path, 0o600)


ACCESS_FILE = "access.json"
CATALOG_FILE = "catalog.json"
INDEX_FILE = "index.json"
# Workstream 4: real molecule->(chunk, row_group) index for wide models. Presence of
# this file with meta.format == INDEX_FORMAT marks a "real" index; absence => legacy full scan.
INDEX_SQLITE_FILE = "index.sqlite"
INDEX_FORMAT = "loc-v1"
INDEX_GRANULARITY = "chunk_rowgroup"
MIN_NNS_RESULT_SIZE = 1000
MAX_ROWS = 2000000

BUILD_STATUS_TIMEOUT = 5
BUILD_START_TIMEOUT = 30
BUILD_POLL_INTERVAL = 0.5
BUILD_MAX_WAIT = 1.0

GITHUB_ORG = "ersilia-os"
GITHUB_CONTENT_URL = f"https://raw.githubusercontent.com/{GITHUB_ORG}"
METADATA_JSON = "metadata.json"
METADATA_YML = "metadata.yml"
# Authoritative per-column output types: name,type,direction,description
RUN_COLUMNS_FILE = "model/framework/columns/run_columns.csv"  # layout: fixed (R2)

MINIO_ENDPOINT = _str("MINIO_ENDPOINT", "http://127.0.0.1:9000")
TIMEOUT = _int("TIMEOUT", 3600)
MINIO_ENDPOINT_CLOUD = _str("MINIO_ENDPOINT_CLOUD")  # no built-in address: set by isaura configure --remote
NNS_ENDPOINT_BASE = _str("NNS_ENDPOINT")  # S9: approximate search is off unless ISAURA_NNS_ENDPOINT is set

MINIO_LOCAL_AK = _str("MINIO_LOCAL_AK", "minioadmin123")
MINIO_LOCAL_SK = _str("MINIO_LOCAL_SK", "minioadmin1234")
MINIO_CLOUD_AK = _str("MINIO_CLOUD_AK")
MINIO_CLOUD_SK = _str("MINIO_CLOUD_SK")
MINIO_PRIV_CLOUD_AK = _str("MINIO_PRIV_CLOUD_AK")
MINIO_PRIV_CLOUD_SK = _str("MINIO_PRIV_CLOUD_SK")

# Temp folder (ISAURA_TEMP_DIR); created on first use by utils.make_temp, not at import.
TEMP_DIR = _str("STORE_DIRECTORY", os.path.join(Path.home(), "isaura", "isaura-temp"))  # setting: ISAURA_TEMP_DIR

# Local copies of small files reused by reads while unchanged (WS4.1); ISAURA_CACHE_MAX_GB=0 turns them off.
CACHE_DIR = _str("CACHE_DIR", os.path.join(Path.home(), "isaura", "isaura-cache"))
CACHE_MAX_GB = _float("CACHE_MAX_GB", 2.0)
# Threads that format CSV batches for `isaura read -o` (WS4.4); output order is unchanged.
CSV_WRITE_WORKERS = _int("CSV_WRITE_WORKERS", min(4, os.cpu_count() or 1))

# Wide-model chunk size. 10k rows keeps per-chunk RAM bounded (e.g. 10k x 3200
# float64 cols ~= 250MB vs ~2.5GB at 100k), which the read/pull path relies on.
MAX_ROWS_PER_FILE = _int("MAX_ROWS_PER_FILE", 10000)
WIDE_OUTPUT_DIM_THRESHOLD = 100  # layout: decides how a model is stored, so fixed (R2)

DEFAULT_WRITE_BATCH_ROWS = _int("DEFAULT_WRITE_BATCH_ROWS", 100000)
WIDE_WRITE_BATCH_ROWS = _int("WIDE_WRITE_BATCH_ROWS", 50000)
WRITE_INPUT_CHUNK_ROWS = _int("WRITE_INPUT_CHUNK_ROWS", 50000)

STREAM_DENSE_FILE_RATIO = _float("STREAM_DENSE_FILE_RATIO", 0.25)
STREAM_DENSE_BATCH_ROWS = _int("STREAM_DENSE_BATCH_ROWS", 16384)
STREAM_PARQUET_THRESHOLD = _int("STREAM_PARQUET_THRESHOLD", 200000)
STREAM_PREFETCH_FILES = _int("STREAM_PREFETCH_FILES", 6)
STREAM_DOWNLOAD_WORKERS = _int("STREAM_DOWNLOAD_WORKERS", 4)

# --- Wide-model read/pull speed knobs (auto-scaled to the machine; env wins) ---
# These tune ONLY the wide-model streaming path (output dim >= WIDE_OUTPUT_DIM_
# THRESHOLD). Narrow models keep the STREAM_* defaults above and the DuckDB path
# untouched. Defaults are computed from CPU/RAM so a server speeds up while a
# low-resource laptop stays conservative; any explicit env var overrides them.
# (const.py is imported by isaura.utils, so we can't import cpu_cnt/avail_mem
# from there without a circular import — the formulas below mirror those.)
def _cpu_frac(ratio):
  return max(1, int((os.cpu_count() or 1) * ratio))


def _avail_gb():
  try:
    return psutil.virtual_memory().available / 1024 ** 3
  except Exception:
    return 4.0


def _wide_dense_batch_default():
  g = _avail_gb()
  if g >= 8:
    return 32768
  if g >= 4:
    return 16384
  return 8192


# Downloads are IO-bound, so cap at 8 to avoid diminishing returns / churn.
WIDE_STREAM_DOWNLOAD_WORKERS = _int("WIDE_STREAM_DOWNLOAD_WORKERS", min(8, max(2, _cpu_frac(0.75))))
# Keep the prefetch window ahead of the workers without ballooning tmpdir use.
WIDE_STREAM_PREFETCH_FILES = _int("WIDE_STREAM_PREFETCH_FILES", min(16, WIDE_STREAM_DOWNLOAD_WORKERS * 2))
WIDE_STREAM_DENSE_BATCH_ROWS = _int("WIDE_STREAM_DENSE_BATCH_ROWS", _wide_dense_batch_default())
# 0/unset => compute adaptively at read time from available RAM and the model's
# output width (see IsauraReader); a positive value pins the wide read batch.
WIDE_READ_BATCH_ROWS = _int("WIDE_READ_BATCH_ROWS", 0)
# Per-batch RAM target (fraction of available memory) used for that adaptive
# calc, plus floor/ceiling clamps on the resulting row count.
WIDE_READ_BATCH_MEM_FRACTION = _float("WIDE_READ_BATCH_MEM_FRACTION", 0.10)
WIDE_READ_BATCH_ROWS_MIN = _int("WIDE_READ_BATCH_ROWS_MIN", 5000)
WIDE_READ_BATCH_ROWS_MAX = _int("WIDE_READ_BATCH_ROWS_MAX", 40000)
# Hard RAM ceiling per decoded batch, derived from each file's ACTUAL bytes/row
# (parquet metadata) rather than an assumed cell size. This is the safety net
# that bounds reads regardless of dtype: a model whose numeric outputs were
# stored as text (e.g. eos4u6p, 3200 string cols) has a huge bytes/row, so the
# stream auto-shrinks its batches; correctly-typed numeric models are unaffected.
WIDE_READ_TARGET_BYTES = _int("WIDE_READ_TARGET_BYTES", 128 * 1024 * 1024)

# Memory-bounded ordered wide-read reorder (external bucket-sort). Rows are
# scattered to on-disk "bucket" parquet files keyed by input position, then
# gathered one bucket at a time in input order so peak RAM is ~one bucket.
# Pass B does read_table(bucket).to_pandas(), so the bucket row count is the
# gather-phase RAM unit. Keep it small: for a string-typed wide model (e.g.
# eos4u6p, 3200 cols) a 50k-row bucket is ~8GB in pandas, a 5k-row one ~1GB.
# (Effective span is max(this, ceil(n_inputs / WIDE_REORDER_MAX_OPEN_BUCKETS)).)
WIDE_REORDER_BUCKET_ROWS = _int("WIDE_REORDER_BUCKET_ROWS", 5000)
WIDE_REORDER_MAX_OPEN_BUCKETS = _int("WIDE_REORDER_MAX_OPEN_BUCKETS", 256)
WIDE_REORDER_MIN_FREE_MB = _int("WIDE_REORDER_MIN_FREE_MB", 2048)
# WS4.3: found rows stay in memory up to this many MB before buckets spill to disk (small reads never spill).
WIDE_REORDER_BUFFER_MB = _int("WIDE_REORDER_BUFFER_MB", 1024)
# WS4.3: neighbouring buckets share a spill file up to this many MB (in pandas), so fewer files.
WIDE_REORDER_GROUP_MB = _int("WIDE_REORDER_GROUP_MB", 256)

CHECKPOINT_EVERY = _int("CHECKPOINT_EVERY", 50000)

PARQUET_ROW_GROUP_SIZE = _int("PARQUET_ROW_GROUP_SIZE", 500000)
# Fallback wide row-group size; used only if byte calibration can't run (empty batch).
WIDE_PARQUET_ROW_GROUP_SIZE = _int("WIDE_PARQUET_ROW_GROUP_SIZE", 10000)

# Wide chunk file / row-group byte targets (Workstream 3). Row counts are derived
# at write time from the first typed table's measured bytes/row (see ChunkState),
# so these replace the fixed MAX_ROWS_PER_FILE / WIDE_PARQUET_ROW_GROUP_SIZE for
# wide models. 256 MB files: the eos4u6p (3200-col) benchmark showed ~16 files
# saturate the download pool/prefetch window, keeping the heavy single-threaded
# decode fed — ~17% faster than 1 GB (4 files) on the widest models, and finer
# for W4 pruning. 64 MB row groups = lowest read RAM (safest at high width).
WIDE_TARGET_FILE_BYTES = _int("WIDE_TARGET_FILE_BYTES", 256 * 1024 * 1024)
WIDE_TARGET_ROWGROUP_BYTES = _int("WIDE_TARGET_ROWGROUP_BYTES", 64 * 1024 * 1024)
PARQUET_COMPRESSION = _str("PARQUET_COMPRESSION", "zstd")
PARQUET_COMPRESSION_LEVEL = _int("PARQUET_COMPRESSION_LEVEL", 1)
PARQUET_DATA_PAGE_SIZE = _int("PARQUET_DATA_PAGE_SIZE", 1048576)
WIDE_PARQUET_DATA_PAGE_SIZE = _int("WIDE_PARQUET_DATA_PAGE_SIZE", 2097152)
WIDE_PARQUET_USE_DICTIONARY = _bool("WIDE_PARQUET_USE_DICTIONARY")
WIDE_PARQUET_WRITE_STATISTICS = _bool("WIDE_PARQUET_WRITE_STATISTICS")

MINIO_MULTIPART_THRESHOLD = _int("MINIO_MULTIPART_THRESHOLD", 8 * 1024 * 1024)
MINIO_MULTIPART_CHUNKSIZE = _int("MINIO_MULTIPART_CHUNKSIZE", 8 * 1024 * 1024)
MINIO_MAX_CONCURRENCY = _int("MINIO_MAX_CONCURRENCY", 10)
# Files uploaded in parallel by `isaura push` (each one split into up to MINIO_MAX_CONCURRENCY
# parallel parts). Lower it when the cloud answers "please reduce your request rate".
PUSH_WORKERS = _int("PUSH_WORKERS", 4)
# urllib3 connection-pool size for the boto3 S3 client. Default is botocore's 10,
# which throttles concurrent transfers (each wide download worker can open up to
# MINIO_MAX_CONCURRENCY part connections). Size it off the busiest path — the
# wide download workers — plus headroom for the prefetch boundary.
MINIO_MAX_POOL_CONNECTIONS = _int("MINIO_MAX_POOL_CONNECTIONS", WIDE_STREAM_DOWNLOAD_WORKERS * MINIO_MAX_CONCURRENCY + 8)

BLOOM_FILENAME = "bloom.pkl"  # layout: fixed (R2)
INPUT_C = ["input", "smiles"]
DEFAULT_BUCKET_NAME = _str("DEFAULT_BUCKET_NAME", "isaura-public")
DEFAULT_PRIVATE_BUCKET_NAME = _str("DEFAULT_PRIVATE_BUCKET_NAME", "isaura-private")
BATCH = _int("BATCH", 10000)
FLUSH_EVERY = _int("FLUSH_EVERY", 10000)

MKEYS = [
  "Status", "Deployment", "Source", "Source Type", "Task", "Subtask",
  "Output", "Output Dimension", "Tag", "Biomedical Area",
  "Target Organism", "Publication Type", "Publication Year",
]
_INT_KEYS = {"Output Dimension", "Publication Year"}
_KEYMAP = {
  "Source Type": "SourceType",
  "Output Dimension": "OutputDimension",
  "Biomedical Area": "BiomedicalArea",
  "Target Organism": "TargetOrganism",
  "Publication Type": "PublicationType",
  "Publication Year": "PublicationYear",
}

inspect_table = [  # S4: one catalog table, local and cloud
  {"key": "model", "name": "model/version", "justify": "left", "style": "bold"},
  {"key": "entries", "name": "molecules", "justify": "right"},
  {"key": "size", "name": "size", "justify": "right"},
  {"key": "chunks", "name": "chunks", "justify": "right"},
]


if DEPRECATED_SHELL_NAMES:  # one line per process, so old names get renamed before they stop working
  from isaura.logging import logger as _logger

  _old = sorted(set(DEPRECATED_SHELL_NAMES))
  _logger.warning(
    "Old isaura setting names in your environment: " + ", ".join(_old) + ". Rename them to "
    + ", ".join(new_name(n.split(" ")[0]) for n in _old) + "; old names stop working in the next release."
  )
