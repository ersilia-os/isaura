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
  """A model's Bloom filter, persisted on MinIO.

  It answers "have we already stored this molecule?" without scanning any Parquet
  files. It cannot list molecules: index.sqlite does that (WS5.1).

  The file is downloaded on construction (or created fresh if absent; any other
  load error raises) and re-uploaded on every call to persist().

  Args:
      store: MinioStore used for uploads and downloads.
      bucket: Bucket where the Bloom filter lives.
      base_prefix: Key prefix for this model (e.g. "eos1234/v1").
      local_dir: Local directory used to cache the downloaded file.
      bloom_filename: Object key suffix for the Bloom filter file.
      error_rate: Acceptable false-positive rate for the Bloom filter (default ~0).
      initial_capacity: Expected number of entries at creation time.
      cache: Reuse an unchanged local copy (readers only, WS4.1).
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
    cache=False,
  ):
    self.store = store
    self.bucket = bucket
    self.base = base_prefix.strip("/")
    self.bloom_key = f"{self.base}/{bloom_filename}"
    self.local_bloom = os.path.join(local_dir, bloom_filename)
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

  def register(self, v):
    """Add v to the Bloom filter. Never uploads (P9): callers persist() only once its row is stored."""
    self.sbf.add(v)
    self._added += 1

  def persist(self):
    """Save the Bloom filter to MinIO, through a `.tmp` file so an interrupted save leaves no corrupt one.

    Raises:
        RuntimeError: If an upload fails (after boto's own retries, S5).
    """
    tb = f"{self.local_bloom}.tmp"
    with open(tb, "wb") as f:
      pickle.dump(self.sbf, f, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tb, self.local_bloom)
    upload_or_raise(self.store, self.local_bloom, self.bucket, self.bloom_key, "bloom filter")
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
      self.bi.register(v)
    self.done += n
    return n

  def checkpoint(self):
    """Commit uploaded keys; upload the filter every CHECKPOINT_EVERY new keys (it may lag the
    rows after a crash, causing re-writes, but never claims rows that are not stored)."""
    self.commit()
    if self.bi._added >= CHECKPOINT_EVERY:
      self.bi.persist()


class LocationSink:
  """On-disk {key -> (chunk, row_group)} table, filled as chunks are written or scanned.

  A local SQLite `loc` table, first in write order (it may hold repeats). finalize_index sorts it by
  molecule, so each name is stored once (WS5.3), and adds the `meta` marker. Rows are inserted in
  batches so peak RAM stays ~one batch, never the full ~1.35M-key set."""

  def __init__(self, path, batch=50000):
    self.path = path
    self.batch = batch
    self.count = 0
    self.chunks = None  # chunk indices the rows cover; None: those the rows point to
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

  def covered(self):
    """Chunk indices this table covers."""
    if self.chunks is not None:
      return set(self.chunks)
    self._drain()
    return {r[0] for r in self.conn.execute("SELECT DISTINCT chunk FROM loc")}

  def keys(self):
    """Every molecule in the table."""
    self._drain()
    return [r[0] for r in self.conn.execute("SELECT key FROM loc")]

  def sort_by_key(self):
    """Store loc sorted by molecule (WITHOUT ROWID), as its own lookup index, instead of a table plus a
    unique index repeating every name (WS5.3). The same queries work on both. Repeated molecules raise;
    blank ones are dropped."""
    self._drain()
    (ddl,) = self.conn.execute("SELECT sql FROM sqlite_master WHERE type='table' AND name='loc'").fetchone()
    if "WITHOUT ROWID" in ddl.upper():
      return
    self.conn.execute("CREATE TABLE sorted_loc (key TEXT PRIMARY KEY, chunk INTEGER, rg INTEGER) WITHOUT ROWID")
    self.conn.execute(
      "INSERT INTO sorted_loc SELECT key, chunk, rg FROM loc WHERE key IS NOT NULL ORDER BY key"
    )
    self.conn.execute("DROP TABLE loc")  # and its unique index, if it has one
    self.conn.execute("ALTER TABLE sorted_loc RENAME TO loc")
    self.conn.commit()
    self.conn.execute("VACUUM")  # give back the space of the old table

  def finalize_index(self):
    """Turn the loc table into the queryable index: sorted by molecule for fast batched lookups
    + a `meta` marker table (format/granularity/indexed_chunks/entries).
    Commits but stays open, so a writer can keep adding across write() calls. Returns entries."""
    self.sort_by_key()
    (entries,) = self.conn.execute("SELECT COUNT(*) FROM loc").fetchone()
    self.conn.execute("CREATE TABLE IF NOT EXISTS meta (k TEXT PRIMARY KEY, v TEXT)")
    self.conn.executemany(
      "INSERT OR REPLACE INTO meta(k, v) VALUES (?, ?)",
      [
        ("format", INDEX_FORMAT),
        ("granularity", INDEX_GRANULARITY),
        ("indexed_chunks", json.dumps(sorted(self.covered()))),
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


def complete_index(store, bucket, base, tmpdir, skip=frozenset()):
  """LocationSink of every molecule stored for a model (the caller closes it): index.sqlite, completed by
  scanning the chunks it does not cover (all of them for a model without one). None if nothing is
  stored. `skip`: chunks the caller adds itself."""
  path = os.path.join(tmpdir, f"stored_{uuid.uuid4().hex}.sqlite")
  covered = _stored_index_copy(store, bucket, f"{base.strip('/')}/{INDEX_SQLITE_FILE}", path)
  older = set(chunk_files(store, bucket, base)) - skip - (covered or set())
  if covered is None and not older:
    return None
  sink = LocationSink(path)  # the downloaded copy, or a fresh file
  try:
    sink.sort_by_key()  # also converts an index stored before WS5.3
    if older:
      logger.info(f"[loc] indexing {len(older)} chunk(s) of {bucket}/{base} missing from index.sqlite")
      scanned = scan_chunk_locations(store, bucket, base, tmpdir, only=older)
      scanned._drain()
      drop_repeated_keys(scanned.conn)
      _copy_loc_rows(scanned.conn, sink.conn, "INSERT OR IGNORE")  # an indexed location wins
      scanned.close()
      os.remove(scanned.path)
    sink.conn.commit()
    sink.chunks = (covered or set()) | older
    (sink.count,) = sink.conn.execute("SELECT COUNT(*) FROM loc").fetchone()
  except BaseException:
    sink.close()
    raise
  return sink


def _merge_with_stored(loc_sink, store, bucket, base):
  """K8: the stored index plus loc_sink's rows, as a new sink; loc_sink itself when it covers every
  stored chunk (a first write, or a repeated push), so its rows are the whole index."""
  loc_sink._drain()
  session = loc_sink.covered()
  if not set(chunk_files(store, bucket, base)) - session:
    return loc_sink
  merged = complete_index(store, bucket, base, os.path.dirname(loc_sink.path), skip=session)
  if session & merged.chunks:  # push replaced these chunks: their old locations are wrong now
    merged.conn.executemany("DELETE FROM loc WHERE chunk = ?", [(c,) for c in session & merged.chunks])
  _copy_loc_rows(loc_sink.conn, merged.conn, "INSERT OR REPLACE")  # this session's rows are certain
  merged.conn.commit()
  merged.chunks |= session
  return merged


def _copy_loc_rows(src, dst, verb, batch=50000):
  cur = src.execute("SELECT key, chunk, rg FROM loc WHERE key IS NOT NULL ORDER BY key")  # sorted: fast inserts
  while rows := cur.fetchmany(batch):
    dst.executemany(f"{verb} INTO loc(key, chunk, rg) VALUES (?, ?, ?)", rows)


def build_location_index(loc_sink, store, bucket, base, replace=False):
  """Finalize a LocationSink into index.sqlite and upload it to {base}/index.sqlite (a
  single-object PUT is atomic). No-op when nothing was captured — never overwrites an existing
  index with an empty one. Returns entries indexed.

  K8: a write merges its rows into the stored index (indexing older chunks it lacks, once), so
  the stored index lists every molecule. replace=True uploads loc_sink as the complete index
  (remove, which rebuilds it from all chunks). Indexes written before K8 may still be partial;
  readers keep their full-scan fallback for them, other commands use complete_index.

  WS5.1: index.sqlite replaces index.json for every model, so an old index.json is deleted."""
  if loc_sink is None:
    return 0
  if loc_sink.count == 0:
    return 0
  target = loc_sink if replace else _merge_with_stored(loc_sink, store, bucket, base)
  try:
    entries = target.finalize_index()
    key = f"{base.strip('/')}/{INDEX_SQLITE_FILE}"
    upload_or_raise(store, target.path, bucket, key, "index.sqlite")
  finally:
    if target is not loc_sink:
      target.close()
      os.remove(target.path)
  logger.debug(f"[loc] uploaded index.sqlite entries={entries} -> {bucket}/{key}")
  delete_json_index(store, bucket, base)
  return entries


def delete_json_index(store, bucket, base):
  """Delete a model's old index.json; a failure is harmless (it is only read without an index.sqlite)."""
  try:
    store.client.delete_object(Bucket=bucket, Key=f"{base.strip('/')}/{INDEX_FILE}")
  except Exception as e:
    logger.debug(f"[loc] could not delete {bucket}/{base}/{INDEX_FILE}: {e}")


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


def scan_chunk_locations(store, bucket, base, tmpdir, key_cols=_INPUT_C, only=None):
  """Rebuild-from-data counterpart to write-time capture (Option B): read the input/smiles
  column back from every chunk_*.parquet under {base}/data/, one row group at a time (no
  output decode), into a fresh LocationSink recording exact (key, chunk, row_group). Used to
  rebuild the index after a delete rewrites chunks, and as the offline backfill for legacy
  models. Bounded RAM — one chunk file + one string column at a time. `only`: chunk indices
  to scan (default all). Returns the sink."""
  sink = LocationSink(os.path.join(tmpdir, f"rescan_{uuid.uuid4().hex}.sqlite"))
  sink.chunks = set()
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
        sink.chunks.add(cidx)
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
