"""What a model stores and where: Bloom filter, location index (index.sqlite), catalog.json."""

import collections
import json
import os
import pandas as pd
import pickle
import pyarrow.parquet as pq
import sqlite3
import uuid
from pybloom_live import ScalableBloomFilter
from isaura.const import (
  BLOOM_FILENAME, CATALOG_FILE, CHECKPOINT_EVERY, INDEX_FILE, INDEX_FORMAT, INDEX_GRANULARITY,
  INDEX_SQLITE_FILE, INPUT_C as _INPUT_C,
)
from isaura.logging import logger
from isaura.metadata import output_dimension_from_metadata
from isaura.utils import chunk_index, list_chunks
from isaura.storage import _S3RangeFile, download_if_exists, upload_or_raise
from isaura import cache as _cache
import contextlib


class BloomIndex:
  """Bloom filter and JSON index for the Parquet store, persisted on MinIO.

  The Bloom filter answers "have we already stored this molecule?" without
  scanning any Parquet files, preventing duplicate writes cheaply. The JSON
  index maps each molecule SMILES to its (row, chunk) coordinates so that
  exact lookups can open just the one relevant chunk file instead of all of them.

  Both files are downloaded from MinIO on construction (or created fresh if
  absent; any other load error raises) and re-uploaded on every call to persist().

  Args:
      store: MinioStore used for uploads and downloads.
      bucket: Bucket where the Bloom filter and index files live.
      base_prefix: Key prefix for this model (e.g. "eos1234/v1").
      local_dir: Local directory used to cache the downloaded files.
      bloom_filename: Object key suffix for the Bloom filter file.
      error_rate: Acceptable false-positive rate for the Bloom filter (default ~0).
      initial_capacity: Expected number of entries at creation time.
      load_index: If False, skip loading the JSON index. Useful during bulk
          writes where only duplicate-checking is needed, not coordinate lookup.
  """

  def __init__(
    self,
    store,
    bucket,
    base_prefix,
    local_dir,
    bloom_filename=BLOOM_FILENAME,
    error_rate=1e-14,
    initial_capacity=1000000,
    load_index=True,
    cache=False,
  ):
    self.store = store
    self.bucket = bucket
    self.base = base_prefix.strip("/")
    self.bloom_key = f"{self.base}/{bloom_filename}"
    self.index_key = f"{self.base}/{INDEX_FILE}"
    self.local_bloom = os.path.join(local_dir, bloom_filename)
    self.local_index = os.path.join(local_dir, "index.json")
    os.makedirs(local_dir, exist_ok=True)
    # P6: only "not found" means a new store; any other download or unpickle error raises, so a
    # transient failure never yields an empty filter that persist() would upload over the real one.
    get = _cache.download if cache else download_if_exists  # WS4.1: readers reuse unchanged local copies
    if get(self.store, self.bucket, self.bloom_key, self.local_bloom):
      with open(self.local_bloom, "rb") as f:
        self.sbf = pickle.load(f)
      logger.debug(f"loaded bloom {self.bucket}/{self.bloom_key}")
    else:
      self.sbf = ScalableBloomFilter(
        mode=ScalableBloomFilter.SMALL_SET_GROWTH, initial_capacity=initial_capacity, error_rate=error_rate
      )
      logger.debug("created new bloom")
    if load_index:
      if get(self.store, self.bucket, self.index_key, self.local_index):
        with open(self.local_index, "r", encoding="utf-8") as f:
          self.index = json.load(f)
        logger.debug(f"loaded index {self.bucket}/{self.index_key} entries={len(self.index)}")
      else:
        self.index = {}
        logger.debug("created new index")
    else:
      self.index = None
      logger.debug("skipped index load")
    self._added = 0

  def seen(self, v):
    """Return True if v is in the Bloom filter (molecule was previously stored)."""
    return v in self.sbf

  def seen_many(self, vs):
    """Check multiple values against the Bloom filter at once.

    Returns:
        Dict mapping each value to [bool_seen, bucket_name].
    """
    sbf = self.sbf
    b = self.bucket
    return {v: [v in sbf, b] for v in vs}

  def register(self, v, rc=None):
    """Add v to the Bloom filter and optionally record its (row, chunk) coordinates.

    Never uploads (P9): callers persist() only once the rows for v are stored.

    Args:
        v: Molecule SMILES string to register.
        rc: Optional (row, chunk) tuple to store in the JSON index.
    """
    self.sbf.add(v)
    if rc is not None and self.index is not None and (v not in self.index):
      self.index[v] = list(rc)
    self._added += 1

  def persist(self):
    """Save the Bloom filter and JSON index to MinIO with atomic local writes.

    Each file is written to a `.tmp` sibling first, then renamed to avoid
    leaving a corrupt file if the process is interrupted.

    Raises:
        RuntimeError: If an upload fails (after boto's own retries, S5).
    """
    tb = f"{self.local_bloom}.tmp"
    with open(tb, "wb") as f:
      pickle.dump(self.sbf, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tb, self.local_bloom)
    upload_or_raise(self.store, self.local_bloom, self.bucket, self.bloom_key, "bloom filter")
    if self.index is not None:
      ti = f"{self.local_index}.tmp"
      with open(ti, "w", encoding="utf-8") as f:
        json.dump(self.index, f, separators=(",", ":"), ensure_ascii=False)
      os.replace(ti, self.local_index)
      upload_or_raise(self.store, self.local_index, self.bucket, self.index_key, "index.json")
    self._added = 0


def molecule_keys(df):
  """Return (column, stripped keys) for the molecule column ("input", else "smiles"); NaN/None become ""."""
  col = "input" if "input" in df.columns else ("smiles" if "smiles" in df.columns else None)
  if col is None:
    return None, pd.Series([""] * len(df), index=df.index, dtype="object")
  vals = df[col]
  return col, vals.astype(str).str.strip().where(vals.notna(), "")


class PendingKeys:
  """Molecules queued in row order; they join the Bloom filter only once ChunkState reports
  their rows uploaded (P9), so a persisted filter never claims a row that is not stored."""

  def __init__(self, bi, chunk_state):
    self.bi, self.cs = bi, chunk_state
    self.queue = collections.deque()
    self.keys = set()
    self.done = 0

  def __contains__(self, v):
    return v in self.keys

  def add(self, vs):
    self.queue.extend(vs)
    self.keys.update(vs)

  def commit(self, everything=False):
    """Register the keys whose rows are uploaded (all queued keys if everything); return the count."""
    n = len(self.queue) if everything else max(0, min(self.cs.uploaded_rows - self.done, len(self.queue)))
    for _ in range(n):
      v = self.queue.popleft()
      self.keys.discard(v)
      self.bi.register(v, rc=(1, 1))
    self.done += n
    return n

  def checkpoint(self):
    """Commit uploaded keys; upload the filter every CHECKPOINT_EVERY new keys (it may lag the
    rows after a crash, causing re-writes, but never claims rows that are not stored)."""
    self.commit()
    if self.bi._added >= CHECKPOINT_EVERY:
      self.bi.persist()


class LocationSink:
  """On-disk capture of {key -> (chunk, row_group)} as wide chunks are written (Workstream 4).

  Backed by a local SQLite `loc` table with NO index yet — step 2 adds the unique index
  and `meta` marker and uploads it as index.sqlite. Rows are inserted in batches so peak
  RAM stays ~one batch, never the full ~1.35M-key set (the ~300 MB the JSON location dict
  cost — the OOM this workstream removes)."""

  def __init__(self, path, batch=50000):
    self.path = path
    self.batch = batch
    self.count = 0
    self._buf = []
    self.conn = sqlite3.connect(path)
    self.conn.execute("PRAGMA journal_mode=OFF")
    self.conn.execute("PRAGMA synchronous=OFF")
    self.conn.execute("CREATE TABLE IF NOT EXISTS loc (key TEXT, chunk INTEGER, rg INTEGER)")

  def add(self, keys, chunk, rgs):
    """Buffer (key, chunk, rg) triples; keys and rgs are equal-length sequences."""
    self._buf.extend((k, chunk, rg) for k, rg in zip(keys, rgs))
    self.count += len(keys)
    if len(self._buf) >= self.batch:
      self._drain()

  def _drain(self):
    if not self._buf:
      return
    self.conn.executemany("INSERT INTO loc(key, chunk, rg) VALUES (?, ?, ?)", self._buf)
    self.conn.commit()
    self._buf = []

  def finalize_index(self, chunks=None):
    """Turn the raw loc table into the queryable index: a unique key index for fast
    batched lookups + a `meta` marker table (format/granularity/indexed_chunks/entries).
    Commits but stays open, so a writer can keep adding across write() calls. Returns entries.
    `chunks`: the chunk indices the index covers (default: those its rows point to)."""
    self._drain()
    self.conn.execute("CREATE UNIQUE INDEX IF NOT EXISTS idx_loc_key ON loc(key)")
    (entries,) = self.conn.execute("SELECT COUNT(*) FROM loc").fetchone()
    if chunks is None:
      chunks = [r[0] for r in self.conn.execute("SELECT DISTINCT chunk FROM loc ORDER BY chunk")]
    chunks = sorted(chunks)
    self.conn.execute("CREATE TABLE IF NOT EXISTS meta (k TEXT PRIMARY KEY, v TEXT)")
    self.conn.executemany(
      "INSERT OR REPLACE INTO meta(k, v) VALUES (?, ?)",
      [
        ("format", INDEX_FORMAT),
        ("granularity", INDEX_GRANULARITY),
        ("indexed_chunks", json.dumps(chunks)),
        ("entries", str(entries)),
      ],
    )
    self.conn.commit()
    return entries

  def close(self):
    if self.conn is None:
      return
    self._drain()
    self.conn.close()
    self.conn = None


def drop_repeated_keys(conn):
  """Keep the first location of each key (legacy data can repeat rows) so UNIQUE(key) builds."""
  conn.execute("DELETE FROM loc WHERE rowid NOT IN (SELECT MIN(rowid) FROM loc GROUP BY key)")


def chunk_files(store, bucket, base):
  """{chunk index: object key} of a model's chunk_*.parquet files."""
  return {chunk_index(k): k for k, _ in list_chunks(store, bucket, base) if chunk_index(k) is not None}


def _stored_index_copy(store, bucket, key, path):
  """Download the stored index.sqlite to path; return the chunks it covers, None if absent or unusable."""
  if not download_if_exists(store, bucket, key, path):
    return None
  try:
    conn = sqlite3.connect(path)
    try:
      fmt = conn.execute("SELECT v FROM meta WHERE k='format'").fetchone()
      if not fmt or fmt[0] != INDEX_FORMAT:
        raise ValueError(f"format {fmt!r}")
      meta = conn.execute("SELECT v FROM meta WHERE k='indexed_chunks'").fetchone()
      covered = set(json.loads(meta[0])) if meta else set()
      covered.update(r[0] for r in conn.execute("SELECT DISTINCT chunk FROM loc"))
      return covered
    finally:
      conn.close()
  except Exception as e:
    logger.warning(f"[loc] stored {key} is unusable ({e}); rebuilding it from the chunk files")
    os.remove(path)
    return None


def _merge_with_stored(loc_sink, store, bucket, base):
  """K8: (sink, covered chunks) holding the stored index plus loc_sink's rows; chunks the stored
  index does not cover (none for a model without one) are scanned in once. Returns (loc_sink, None)
  when the model has no index and no older chunks, so this session's rows are the whole index."""
  loc_sink._drain()
  tmpdir = os.path.dirname(loc_sink.path)
  path = os.path.join(tmpdir, f"merged_{uuid.uuid4().hex}.sqlite")
  covered = _stored_index_copy(store, bucket, f"{base.strip('/')}/{INDEX_SQLITE_FILE}", path)
  session = {r[0] for r in loc_sink.conn.execute("SELECT DISTINCT chunk FROM loc")}
  older = set(chunk_files(store, bucket, base)) - session - (covered or set())
  if covered is None and not older:
    return loc_sink, None
  merged = LocationSink(path)  # the downloaded copy, or a fresh file
  merged.conn.execute("CREATE UNIQUE INDEX IF NOT EXISTS idx_loc_key ON loc(key)")
  if older:
    logger.info(f"[loc] indexing {len(older)} chunk(s) of {bucket}/{base} missing from index.sqlite")
    scanned = scan_chunk_locations(store, bucket, base, tmpdir, only=older)
    scanned._drain()
    drop_repeated_keys(scanned.conn)
    _copy_loc_rows(scanned.conn, merged.conn, "INSERT OR IGNORE")  # an indexed location wins
    scanned.close()
    os.remove(scanned.path)
  _copy_loc_rows(loc_sink.conn, merged.conn, "INSERT OR REPLACE")  # this session's rows are certain
  merged.conn.commit()
  return merged, (covered or set()) | older | session


def _copy_loc_rows(src, dst, verb, batch=50000):
  cur = src.execute("SELECT key, chunk, rg FROM loc")
  while rows := cur.fetchmany(batch):
    dst.executemany(f"{verb} INTO loc(key, chunk, rg) VALUES (?, ?, ?)", rows)


def build_location_index(loc_sink, store, bucket, base, replace=False):
  """Finalize a LocationSink into index.sqlite and upload it to {base}/index.sqlite (a
  single-object PUT is atomic). No-op when nothing was captured — never overwrites an existing
  index with an empty one. Returns entries indexed.

  K8: a write merges its rows into the stored index (indexing older chunks it lacks, once), so
  the stored index lists every molecule. replace=True uploads loc_sink as the complete index
  (remove and push, which rebuild it from all chunks). Indexes written before K8 may still be
  partial; readers keep their full-scan fallback and read_complete_keys its rebuild for them."""
  if loc_sink is None:
    return 0
  if loc_sink.count == 0:
    return 0
  target, chunks = (loc_sink, None) if replace else _merge_with_stored(loc_sink, store, bucket, base)
  try:
    entries = target.finalize_index(chunks)
    key = f"{base.strip('/')}/{INDEX_SQLITE_FILE}"
    upload_or_raise(store, target.path, bucket, key, "index.sqlite")
  finally:
    if target is not loc_sink:
      target.close()
      os.remove(target.path)
  logger.debug(f"[loc] uploaded index.sqlite entries={entries} -> {bucket}/{key}")
  return entries


def read_index_keys(store, bucket, base, tmpdir):
  """Return the key list from {base}/index.sqlite (a loc-v1 index), or None if there is no
  usable index. Materializes the key list — for admin/merge paths (push, inspect), NOT the
  hot read path (which uses the bounded batched lookup instead)."""
  local = os.path.join(tmpdir, f"idxkeys_{uuid.uuid4().hex}.sqlite")
  try:
    store.download_file(bucket, f"{base.strip('/')}/{INDEX_SQLITE_FILE}", local)
  except Exception:
    return None
  try:
    conn = sqlite3.connect(f"file:{local}?mode=ro", uri=True)
    try:
      fmt = conn.execute("SELECT v FROM meta WHERE k='format'").fetchone()
      if not fmt or fmt[0] != INDEX_FORMAT:
        return None
      return [r[0] for r in conn.execute("SELECT key FROM loc")]
    finally:
      conn.close()
  except Exception:
    return None
  finally:
    with contextlib.suppress(Exception):
      os.remove(local)


def read_catalog(store, bucket, base, tmpdir):
  """{base}/catalog.json as a dict, or None if it is absent or can't be read."""
  local = os.path.join(tmpdir, f"catalog_{uuid.uuid4().hex}.json")
  try:
    store.download_file(bucket, f"{base.strip('/')}/{CATALOG_FILE}", local)
    with open(local, encoding="utf-8") as f:
      cat = json.load(f)
    return cat if isinstance(cat, dict) else None
  except Exception:
    return None
  finally:
    if os.path.exists(local):
      os.remove(local)


def _catalog_entries(store, bucket, base, tmpdir):
  """Entries recorded in {base}/catalog.json, or None if it can't be read."""
  try:
    return int(read_catalog(store, bucket, base, tmpdir)["entries"])
  except Exception:
    return None


def stored_schema(store, bucket, base):
  """Arrow schema of one stored chunk, read from its footer only; None if there is no readable chunk."""
  try:
    chunks = list_chunks(store, bucket, base)
    if not chunks:
      return None
    key, size = chunks[0]
    return pq.ParquetFile(_S3RangeFile(store.client, bucket, key, size=size)).schema_arrow
  except Exception as e:
    logger.debug(f"[schema] could not read a chunk footer under {bucket}/{base}: {e}")
    return None


def stored_columns(store, bucket, base):
  """Column names of one stored chunk (footer only), or None."""
  schema = stored_schema(store, bucket, base)
  return None if schema is None else list(schema.names)


def resolve_output_dimension(store, bucket, base, tmpdir, github, required=False):
  """C6: output dimension from catalog.json, else GitHub metadata (`github()`), else one stored chunk.

  None when nothing gives it; with required=True a failed GitHub fetch then raises.
  """
  try:
    return int((read_catalog(store, bucket, base, tmpdir) or {})["output_dimension"])
  except Exception:
    pass
  err = None
  try:
    dim = output_dimension_from_metadata(github())
  except Exception as e:
    err, dim = e, None
  if dim is None:
    cols = stored_columns(store, bucket, base)
    if cols:
      dim = len([c for c in cols if c != "key" and c not in _INPUT_C])
      logger.debug(f"[schema] output dimension {dim} counted from a stored chunk of {bucket}/{base}")
  if dim is None and err is not None:
    if required:
      raise err
    logger.warning(f"[schema] output dimension of {base} unknown ({err}); treating it as narrow")
  return dim


def read_complete_keys(store, bucket, base, tmpdir):
  """Every molecule key stored for a model, as (keys, rebuilt_sink); (None, None) without index.sqlite.

  Safety net for indexes written before K8, which cover only one write session: when index.sqlite
  holds fewer keys than catalog.json records, the keys are rebuilt from the chunk files and the
  complete index is returned as a finalized LocationSink (the caller closes it); otherwise None."""
  keys = read_index_keys(store, bucket, base, tmpdir)
  if keys is None:
    return None, None
  expected = _catalog_entries(store, bucket, base, tmpdir)
  if expected is not None and len(keys) >= expected:
    return keys, None
  logger.debug(f"[index] index.sqlite has {len(keys)} keys, catalog.json {expected}: rebuilding from chunks")
  sink = scan_chunk_locations(store, bucket, base, tmpdir)
  sink._drain()
  drop_repeated_keys(sink.conn)
  sink.finalize_index()
  return [r[0] for r in sink.conn.execute("SELECT key FROM loc")], sink


def scan_chunk_locations(store, bucket, base, tmpdir, key_cols=_INPUT_C, only=None):
  """Rebuild-from-data counterpart to write-time capture (Option B): read the input/smiles
  column back from every chunk_*.parquet under {base}/data/, one row group at a time (no
  output decode), into a fresh LocationSink recording exact (key, chunk, row_group). Used to
  rebuild the index after a delete rewrites chunks, and as the offline backfill for legacy
  models. Bounded RAM — one chunk file + one string column at a time. `only`: chunk indices
  to scan (default all). Returns the sink."""
  sink = LocationSink(os.path.join(tmpdir, f"rescan_{uuid.uuid4().hex}.sqlite"))
  try:
    for cidx, okey in sorted(chunk_files(store, bucket, base).items()):
      if only is not None and cidx not in only:
        continue
      local = os.path.join(tmpdir, f"rescan_{uuid.uuid4().hex}.parquet")
      try:  # C9: a download or read error raises; an index missing a chunk is silently wrong
        store.download_file(bucket, okey, local)
        pf = pq.ParquetFile(local)
        kc = next((c for c in key_cols if c in pf.schema_arrow.names), None)
        if kc is None:
          logger.warning(f"[rescan] skip {okey}: no {'/'.join(key_cols)} column")
          continue
        for rg in range(pf.metadata.num_row_groups):
          col = pf.read_row_group(rg, columns=[kc]).column(kc).to_pylist()
          sink.add(col, cidx, [rg] * len(col))
      finally:
        with contextlib.suppress(Exception):
          os.remove(local)
  except BaseException:
    sink.close()
    raise
  return sink


def upload_catalog_json(store, bucket, base_prefix, entries, chunks, tmpdir, output_dimension=None):
  """Write catalog.json (entries, chunks, output_dimension) to MinIO, keeping its other keys.

  catalog.json is a small summary file used by the catalog and stats commands to report model
  sizes without scanning Parquet files; output_dimension fixes the wide/narrow layout (C6).

  Args:
      store: MinioStore used for the upload.
      bucket: Target bucket.
      base_prefix: Key prefix for this model.
      entries: Total number of stored molecule entries.
      chunks: Total number of Parquet chunk files.
      tmpdir: Local directory to write the temporary JSON file.
      output_dimension: Number of output columns; None keeps the stored value.
  """
  cat = read_catalog(store, bucket, base_prefix, tmpdir) or {}
  cat.update({"entries": int(entries), "chunks": int(chunks)})
  if output_dimension is not None:
    cat["output_dimension"] = int(output_dimension)
  local = os.path.join(tmpdir, f"catalog_{uuid.uuid4().hex}.json")
  try:
    with open(local, "w", encoding="utf-8") as f:
      json.dump(cat, f, separators=(",", ":"))
    key = f"{base_prefix.strip('/')}/{CATALOG_FILE}"
    store.upload_file(local, bucket, key)
    logger.debug(f"[catalog] {CATALOG_FILE} -> {bucket}/{key} {cat}")
  except Exception as e:
    logger.warning(f"catalog.json upload failed: {e}")
  finally:
    with contextlib.suppress(Exception):
      os.remove(local)
