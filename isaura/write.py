"""Writing: IsauraWriter, the shared writer core and chunk files."""

import json
import os
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import random
import time
import uuid
from rich.progress import (
  BarColumn, Progress, SpinnerColumn, TaskProgressColumn, TextColumn, TimeElapsedColumn, TimeRemainingColumn,
)
from isaura.const import (
  ACCESS_FILE, BLOOM_FILENAME, INPUT_C as _INPUT_C, MAX_ROWS, WIDE_TARGET_FILE_BYTES,
  WIDE_TARGET_ROWGROUP_BYTES, WRITE_INPUT_CHUNK_ROWS,
)
from isaura.logging import console, logger
from isaura.metadata import fetch_schema_from_github
from isaura.parquet import (
  build_typed_column, chunk_row_limit, chunk_write_batch_rows, is_wide, parquet_writer_kwargs,
  resolve_copy_types, resolve_write_types,
)
from isaura.utils import (
  bind_temp_dirs, chunk_index, get_acc_key, get_base, hive_prefix, list_chunks, make_temp, release_temp_dirs,
)
from isaura.storage import bucket_access, download_if_exists, MinioStore
from isaura.index import (
  BloomIndex, build_location_index, LocationSink, molecule_keys, PendingKeys, resolve_output_dimension,
  upload_catalog_json,
)
import contextlib


def new_chunk_idx(after=0):
  """Number for a new chunk file, unique across machines (P8) and increasing in time.

  Microseconds since 1970 x 1000 plus 3 random digits (fits SQLite's 64-bit INTEGER until 2262),
  and always above `after`, so chunks a process writes stay in order. Readers of any version
  parse chunk_<int>.parquet, so the format is unchanged."""
  idx = (time.time_ns() // 1000) * 1000 + random.randrange(1000)
  return max(idx, int(after or 0) + 1)


class ChunkState:
  """Manages chunked Parquet writes to MinIO for a single model.

  Rows are written into chunk_<n>.parquet files under a Hive-style prefix on
  MinIO, each n above every stored chunk (P8). A chunk is uploaded once and never
  appended to (K4): narrow models write at most max_rows per chunk, wide models
  cut chunks by size.

  Args:
      store: MinioStore used for uploads and downloads.
      bucket: Target bucket.
      base_prefix: Key prefix for this model (e.g. "eos1234/v1").
      tmpdir: Local directory for temporary files during writes.
      max_rows: Maximum number of rows per chunk file.
      output_dimension: Number of output columns. Used to tune Parquet
          writer settings (compression, row group size) for wide tables.
  """

  def __init__(self, store, bucket, base_prefix, tmpdir, max_rows, output_dimension=None):
    self.store = store
    self.bucket = bucket
    self.base = base_prefix.strip("/")
    self.tmpdir = tmpdir
    self.max_rows = max_rows
    self.wide = is_wide(output_dimension)
    self.write_batch_rows = chunk_write_batch_rows(output_dimension)
    self.pq_ctor_kw, self.pq_wt_kw = parquet_writer_kwargs(output_dimension)
    # {column_name: arrow type} from run_columns.csv; set by the writer once the
    # schema is known. Empty => fall back to per-column type inference.
    self.column_types = {}
    # W4 location capture (wide-only): the writer attaches a LocationSink and rows'
    # (chunk, row_group) are recorded as they are written. key_col is resolved from
    # the schema on first capture. None => no capture (narrow / not wired).
    self.loc_sink = None
    self.key_col = None
    self.state = {}
    # Rows of this session already uploaded, in write order (P9: PendingKeys commits by it).
    self.uploaded_rows = 0
    # Wide byte-sized accumulation (Workstream 3): file/row-group sizes are
    # derived from the first typed table (_calibrate); rows stream into one
    # ParquetWriter kept open on local disk across flushes and uploaded at
    # file_rows, with the trailing partial flushed by finalize_chunks().
    self._ensured = False
    self._calibrated = False
    self._open_writer = None
    self._open_path = None
    self._open_schema = None
    self._open_idx = None
    self._open_rows = 0
    # Rows accumulated across flushes but not yet cut into a row group; coalesced
    # to whole row groups (write_batch_rows) so the byte-sized row-group target is
    # honored regardless of how small each incoming flush is.
    self._pending = []
    self._pending_rows = 0
    self._pending_schema = None

  def _normalize_scalar(self, value):
    """Return None for NaN/None values, otherwise return the value unchanged."""
    if value is None:
      return None
    try:
      if pd.isna(value):
        return None
    except Exception:
      pass
    return value

  def _stringify_scalar(self, value):
    """Convert a value to a string, encoding bytes and serialising collections to JSON."""
    if value is None:
      return None
    if isinstance(value, bytes):
      return value.decode("utf-8", errors="replace")
    if isinstance(value, (list, dict)):
      return json.dumps(value, ensure_ascii=False)
    if isinstance(value, (tuple, set)):
      return json.dumps(list(value), ensure_ascii=False)
    return str(value)

  def _build_array(self, series, col=None):
    """Build a PyArrow array from a pandas Series.

    When the column has a declared type (from run_columns.csv via the writer),
    build that exact type and hard-fail on bad data. Otherwise fall back to native
    type inference, then to string for heterogeneous/non-serialisable columns.
    """
    target = self.column_types.get(col) if col is not None else None
    if target is not None:
      return build_typed_column(series, target)
    if series.dtype.name in ("int64", "float64", "bool"):  # same type as inferring from the values
      return pa.Array.from_pandas(series)
    normalized = [self._normalize_scalar(v) for v in series.tolist()]
    try:
      return pa.array(normalized, from_pandas=True)
    except Exception:
      return pa.array([self._stringify_scalar(v) for v in normalized], type=pa.string())

  def _frame_to_table(self, df, schema_cols):
    """Convert a DataFrame slice to a PyArrow Table with schema_cols columns."""
    df = self._ensure_cols(df, schema_cols)
    arrays = [self._build_array(df[col], col) for col in schema_cols]
    return pa.Table.from_arrays(arrays, names=schema_cols)

  def _ensure_cols(self, df, schema_cols):
    """Add any missing schema columns as None and return df restricted to schema_cols."""
    for col in schema_cols:
      if col not in df.columns:
        df[col] = None
    return df[schema_cols]

  def _iter_tables(self, parts, schema_cols):
    """Yield Arrow tables of write_batch_rows rows from a list of DataFrames, removing each one
    from the list once used, so a flush never holds a second full copy of the buffer (S3)."""
    rg, pending, n = self.write_batch_rows, [], 0
    while parts:
      p = parts.pop(0)
      while len(p):
        head, p = p.iloc[: rg - n], p.iloc[rg - n :]
        pending.append(head)
        n += len(head)
        if n == rg:
          yield self._frame_to_table(pd.concat(pending) if len(pending) > 1 else pending[0], schema_cols)
          pending, n = [], 0
    if pending:
      yield self._frame_to_table(pd.concat(pending) if len(pending) > 1 else pending[0], schema_cols)

  @staticmethod
  def _take(parts, n):
    """Remove the first n rows from parts (a list of DataFrames) and return them as a list."""
    out = []
    while n > 0 and parts:
      if len(parts[0]) <= n:
        n -= len(parts[0])
        out.append(parts.pop(0))
      else:
        out.append(parts[0].iloc[:n])
        parts[0] = parts[0].iloc[n:]
        n = 0
    return out

  def ensure(self):
    """Initialise chunk state by inspecting existing chunks on MinIO.

    Sets self.state["data"]["next"], the next chunk index to write (above every
    stored chunk, so a write never overwrites one). Called before every narrow flush.
    """
    keys = self._list_chunks()
    last = (chunk_index(keys[-1]) or 0) if keys else 0
    self.state["data"] = {"next": new_chunk_idx(last)}
    logger.debug(f"chunk next: {self.state['data']['next']}")

  def _list_chunks(self):
    """This model's chunk keys, oldest first."""
    return [k for k, _ in list_chunks(self.store, self.bucket, self.base)]

  def _write_chunk(self, parts, schema_cols, idx):
    """Write a list of DataFrames (consumed) to a new chunk_{idx}.parquet and upload it to MinIO.

    Returns:
        The MinIO object key of the written chunk.
    """
    os_key = f"{hive_prefix(self.base)}/chunk_{idx}.parquet"
    local = os.path.join(self.tmpdir, f"chunk_{uuid.uuid4().hex}.parquet")
    ctor_kw, wt_kw = self.pq_ctor_kw, self.pq_wt_kw
    tmp = local + ".tmp"
    writer = None
    rows = sum(len(p) for p in parts)
    try:
      for table in self._iter_tables(parts, schema_cols):
        if writer is None:
          writer = pq.ParquetWriter(tmp, table.schema, **ctor_kw)
        writer.write_table(table, **wt_kw)
    finally:
      if writer is not None:
        writer.close()
    os.replace(tmp, local)
    self.store.upload_file(local, self.bucket, os_key)
    self.uploaded_rows += rows
    with contextlib.suppress(OSError):
      os.remove(local)
    return os_key

  def _ensure_once(self):
    """Initialise chunk state from MinIO on the first wide flush only.

    Unlike the narrow path (which re-lists on every flush), the wide path keeps
    a writer open across flushes, so it must inspect the existing chunks exactly
    once to learn the next chunk index.
    """
    if not self._ensured:
      self.ensure()
      self._ensured = True

  def _calibrate(self, table):
    """Size the chunk file (self.max_rows) and row group from the table's measured
    bytes/row, so both are bounded in bytes regardless of width/dtype."""
    self._calibrated = True
    n = table.num_rows
    if n <= 0:
      return
    bytes_per_row = max(1.0, table.nbytes / n)
    file_rows = max(1, int(WIDE_TARGET_FILE_BYTES / bytes_per_row))
    rg_rows = max(1, int(WIDE_TARGET_ROWGROUP_BYTES / bytes_per_row))
    rg_rows = min(rg_rows, file_rows)
    file_rows = max(rg_rows, (file_rows // rg_rows) * rg_rows)  # whole row groups per file
    self.max_rows = file_rows
    self.write_batch_rows = rg_rows
    self.pq_wt_kw["row_group_size"] = rg_rows
    logger.debug(
      f"[chunk] calibrated bytes/row={bytes_per_row:.0f} file_rows={file_rows} rg_rows={rg_rows}"
    )

  def _open_new_writer(self, schema):
    """Open a fresh ParquetWriter on local disk for the next chunk index."""
    self._open_idx = self.state["data"]["next"]
    self._open_path = os.path.join(self.tmpdir, f"chunk_{uuid.uuid4().hex}.parquet")
    self._open_schema = schema
    self._open_writer = pq.ParquetWriter(self._open_path, schema, **self.pq_ctor_kw)
    self._open_rows = 0

  def _close_and_upload_open(self):
    """Close the open chunk writer, upload it to MinIO, and advance the index."""
    if self._open_writer is None:
      return
    self._open_writer.close()
    self._open_writer = None
    os_key = f"{hive_prefix(self.base)}/chunk_{self._open_idx}.parquet"
    self.store.upload_file(self._open_path, self.bucket, os_key)
    self.uploaded_rows += self._open_rows
    logger.debug(f"[chunk] uploaded chunk idx={self._open_idx} rows={self._open_rows}")
    with contextlib.suppress(Exception):
      os.remove(self._open_path)
    self.state["data"]["next"] = new_chunk_idx(self._open_idx)
    self._open_path = None
    self._open_idx = None
    self._open_rows = 0

  def _flush_accum(self, tables):
    """Accumulate typed tables and cut them into whole row groups (write_batch_rows) as
    they fill, streaming into the open chunk and rolling at file_rows. This makes the
    byte-sized row-group target real even when each incoming flush is small; pyarrow
    never merges across write_table calls, so we coalesce here instead. The trailing
    partial row group + chunk are flushed by finalize_chunks(); peak RAM ~= one row group."""
    for table in tables:
      if table.num_rows == 0:
        continue
      if not self._calibrated:
        self._calibrate(table)
      if self._pending_schema is None:
        self._pending_schema = table.schema
      self._pending.append(table.cast(self._pending_schema))
      self._pending_rows += table.num_rows
      if self._pending_rows >= self.write_batch_rows:
        self._drain_pending(final=False)

  def _drain_pending(self, final):
    """Write accumulated rows into the open chunk in whole row groups. Mid-run writes
    only complete row groups (write_batch_rows); the trailing partial is written when final."""
    if not self._pending_rows:
      return
    rg = self.write_batch_rows
    combined = self._pending[0] if len(self._pending) == 1 else pa.concat_tables(self._pending)
    n_write = combined.num_rows if final else (combined.num_rows // rg) * rg
    if n_write <= 0:
      return
    self._write_to_open(combined.slice(0, n_write), final=final)
    remainder = combined.slice(n_write)
    self._pending = [remainder.combine_chunks()] if remainder.num_rows else []
    self._pending_rows = remainder.num_rows

  def _write_to_open(self, table, final=False):
    """Append a table to the open chunk, rolling to a new chunk at file_rows; row groups
    are sized by pq_wt_kw['row_group_size'] (= write_batch_rows)."""
    n = table.num_rows
    offset = 0
    while offset < n:
      if self._open_writer is None:
        self._open_new_writer(table.schema)
      take = min(self.max_rows - self._open_rows, n - offset)
      sub = table.slice(offset, take)
      self._open_writer.write_table(sub.cast(self._open_schema), **self.pq_wt_kw)
      if self.loc_sink is not None:
        self._capture_locs(sub, self._open_idx, self._open_rows, final)
      self._open_rows += take
      offset += take
      if self._open_rows >= self.max_rows:
        self._close_and_upload_open()

  def _capture_locs(self, table, chunk_idx, start_row, final):
    """Record (key, chunk_idx, row_group) for each row in `table` into the location sink.

    Rows occupy [start_row, start_row + n) within chunk_idx; row_group = row // rg_rows.
    The W3 write path only ever cuts whole row groups (write_batch_rows) except the final
    trailing partial, so mid-run writes MUST be row-group-aligned for the ordinal to be
    exact. Assert it: a mislocated key is not caught by the read-side full-scan fallback
    (that only fires on keys fully absent), so it would return a silent blank row."""
    rg = self.write_batch_rows
    n = table.num_rows
    if not final and (start_row % rg or n % rg):
      raise RuntimeError(
        f"[loc] unaligned wide write (start_row={start_row} n={n} rg={rg}); "
        "row-group index would mislocate keys — aborting"
      )
    if self.key_col is None:
      self.key_col = next((c for c in _INPUT_C if c in table.schema.names), None)
    if self.key_col is None:
      return
    keys = table.column(self.key_col).to_pylist()
    rgs = [(start_row + i) // rg for i in range(n)]
    self.loc_sink.add(keys, chunk_idx, rgs)

  def finalize_chunks(self):
    """Flush the trailing partial row group and open chunk. Call once after all flushes.

    No-op for narrow models (which upload every chunk inside flush).
    """
    if not self.wide:
      return
    if self._pending_rows:
      self._drain_pending(final=True)
    if self._open_writer is not None and self._open_rows > 0:
      self._close_and_upload_open()

  def flush(self, df, schema_cols):
    """Write a DataFrame, or a list of DataFrames (consumed as written), to MinIO as Parquet chunk
    files. S3: the only write path.

    Narrow models: new chunks of at most max_rows each, never appended to (K4).
    Wide models: rows go to the open writer, which cuts chunks by size.

    Args:
        df: DataFrame or list of DataFrames to write.
        schema_cols: Ordered column names for the Parquet schema.
    """
    parts = df if isinstance(df, list) else [df]
    parts[:] = [p for p in parts if p is not None and len(p)]  # in place: the caller's list empties too
    if self.wide:
      self._ensure_once()
      if parts:
        self._flush_accum(self._iter_tables(parts, schema_cols))
      return
    self.ensure()
    st = self.state["data"]
    remaining = sum(len(p) for p in parts)
    logger.debug(f"flush: chunk rows={remaining} cols={len(schema_cols or [])} limit={self.max_rows}")
    while remaining > 0:
      take = min(self.max_rows, remaining)
      os_key = self._write_chunk(self._take(parts, take), schema_cols, st["next"])
      st["next"] = new_chunk_idx(st["next"])
      logger.debug(f"flush: wrote chunk key={os_key} rows={take}")
      remaining -= take


def merge_access_records(store, bucket, base, tmpdir, inputs, access):
  """Tag molecules `inputs` with `access` in a model's access.json; a molecule's newest tag wins (S2).

  WS3.3: takes names, not one dict per molecule; records are built 50,000 at a time while saving."""
  key = f"{base}/{ACCESS_FILE}"
  local = os.path.join(tmpdir, ACCESS_FILE)
  new = list(dict.fromkeys(inputs))  # first-seen order, no repeats
  new_set = set(new)
  old = []
  if download_if_exists(store, bucket, key, local):
    with open(local, encoding="utf-8") as f:
      old = json.load(f)
  old = [r for r in old if r.get("input") and r["input"] not in new_set]
  n_old, total = len(old), len(old) + len(new)

  def piece(i):
    if i + 50_000 <= n_old:
      return old[i : i + 50_000]
    tail = [{"input": m, "access": access} for m in new[max(i - n_old, 0) : i + 50_000 - n_old]]
    return old[i:n_old] + tail if i < n_old else tail

  with open(local, "w", encoding="utf-8") as f:  # fast C encoder (dumps), in pieces so the text is never whole in memory
    f.write("[")
    for i in range(0, total, 50_000):
      f.write((", " if i else "") + json.dumps(piece(i))[1:-1])
    f.write("]")
  store.upload_file(local, bucket, key)


class WriteCore:
  """S2: what every writer does (isaura write, copy, persist, pull): skip molecules already stored,
  buffer the new rows as DataFrames, write chunks, then the Bloom filter, indexes, access tags and
  catalog.json. The caller builds the Bloom filter and chunk state, and picks the column types:
  strict for new data, lossless for copies.

  Args:
      store, bucket, base: where the model lives.
      tmpdir: local working folder.
      bi, chunk_state: the model's BloomIndex and ChunkState.
      output_dimension: recorded in catalog.json.
      column_types: callable(first DataFrame) -> {column: Arrow type}, called once.
  """

  def __init__(self, store, bucket, base, tmpdir, bi, chunk_state, output_dimension, column_types):
    self.store, self.bucket, self.base, self.tmpdir = store, bucket, base, tmpdir
    self.bi, self.chunk_state = bi, chunk_state
    self.output_dimension = output_dimension
    self.column_types = column_types
    # W4: wide writes capture (chunk, row group) locations for index.sqlite.
    if getattr(chunk_state, "wide", False):
      chunk_state.loc_sink = LocationSink(os.path.join(tmpdir, "loc_index.sqlite"))
    self.pending = PendingKeys(bi, chunk_state)
    self.buffers = []
    self.buf_rows = 0
    self.schema_cols = None

  def add(self, df, source="the input"):
    """Buffer the rows of df whose molecule is not stored yet; flush when a chunk is full.

    Returns (added molecules, number of blank inputs). Errors propagate (C10).
    """
    col, inputs = molecule_keys(df)
    if col is None:  # C2: fail instead of reporting every row as a duplicate
      raise ValueError(f"{source} has no 'input' or 'smiles' column (found: {', '.join(map(str, df.columns))})")
    if self.schema_cols is None:
      self.schema_cols = list(df.columns)
      self.chunk_state.column_types = self.column_types(df)
    non_blank = inputs != ""
    sbf, pending = self.bi.sbf, self.pending
    not_seen = non_blank & ~inputs.map(lambda v: v in sbf or v in pending)
    # Inputs repeated within one batch all read as new; keep the first (no dup rows, wide UNIQUE(key)).
    not_seen &= ~inputs.duplicated(keep="first")
    added = inputs.loc[not_seen].tolist()
    if added:
      self.buffers.append(df.loc[not_seen].assign(**{col: inputs.loc[not_seen]}))  # C1: stripped molecule
      self.buf_rows += len(added)
      self.pending.add(added)
      if self.buf_rows >= self.chunk_state.max_rows:
        self._flush(checkpoint=True)
    return added, int((~non_blank).sum())

  def _flush(self, checkpoint):
    if not self.buffers:
      return
    parts, self.buffers, self.buf_rows = self.buffers, [], 0
    self.chunk_state.flush(parts, self.schema_cols)  # S3: written piece by piece, no full copy, no gc pass
    if checkpoint:
      self.pending.checkpoint()  # P9: the filter is uploaded only after the rows it covers

  def finalize(self, access_inputs=None, access=None):
    """Store the remaining rows, then the Bloom filter, indexes, access tags and catalog.json.

    Returns the model's molecule count after this write. The writer stays usable for another write
    (IsauraWriter allows repeated write calls); close() releases the location index.
    """
    self._flush(checkpoint=False)
    self.chunk_state.finalize_chunks()  # the open wide chunk (no-op for narrow)
    build_location_index(getattr(self.chunk_state, "loc_sink", None), self.store, self.bucket, self.base)
    self.pending.commit(everything=True)  # every row is uploaded by now
    self.bi.persist()
    if access_inputs:
      merge_access_records(self.store, self.bucket, self.base, self.tmpdir, access_inputs, access)
    entries = len(self.bi.index) if self.bi.index is not None else len(self.bi.sbf)
    chunks = len(self.chunk_state._list_chunks())
    upload_catalog_json(self.store, self.bucket, self.base, entries, chunks, self.tmpdir, self.output_dimension)
    return entries

  def close(self):
    """Close the wide location index (a local SQLite file)."""
    loc_sink = getattr(self.chunk_state, "loc_sink", None)
    if loc_sink is not None:
      loc_sink.close()


class _SinkWriter:
  """Writer for copy, persist and pull: re-writes stored rows keeping their column types (C8).

  Args:
      store: MinioStore used for uploads and downloads.
      bucket: Target bucket.
      model_id: Ersilia model identifier (e.g. "eos1234").
      model_version: Model version string.
      tmpdir: Local directory for temporary files.
      max_rows: Rows per narrow chunk. Defaults to MAX_ROWS.
      output_dimension: Number of output columns, used to tune Parquet settings.
      source_schema: Arrow schema of the stored rows being copied (keeps their column types).
  """

  def __init__(
    self, store, bucket, model_id, model_version, tmpdir, max_rows=None, output_dimension=None, source_schema=None
  ):
    self.store = store
    self.bucket = bucket
    self.model_id = model_id
    self.base = get_base(model_id, model_version)
    # Own subfolder: persist runs a public and a private writer side by side, and shared local
    # files (index database, bloom, index.json) would mix their molecules.
    self.tmpdir = os.path.join(tmpdir, f"sink_{uuid.uuid4().hex}")
    os.makedirs(self.tmpdir)
    self.store.ensure_bucket(self.bucket)
    # W4: wide models track molecules via index.sqlite + bloom, not the JSON index.
    self.bi = BloomIndex(self.store, self.bucket, self.base, self.tmpdir, load_index=not is_wide(output_dimension))
    self.chunk_state = ChunkState(
      self.store, self.bucket, self.base, self.tmpdir, int(max_rows or MAX_ROWS), output_dimension=output_dimension
    )
    # Copies keep the source types exactly and heal only numeric-as-text losslessly; the
    # run_columns contract is for new ingestions only.
    self.core = WriteCore(
      self.store, self.bucket, self.base, self.tmpdir, self.bi, self.chunk_state, output_dimension,
      lambda df: resolve_copy_types(model_id, df, source_schema),
    )
    self.last_added_inputs = []

  def add_rows(self, df):
    """Buffer df's molecules that are not stored yet; return how many (errors propagate, C10)."""
    self.last_added_inputs = [] if df is None or df.empty else self.core.add(df)[0]
    return len(self.last_added_inputs)

  def finalize(self, access_inputs=None, access=None):
    """Store the rest and finish the model (see WriteCore.finalize); a sink is used once."""
    try:
      self.core.finalize(access_inputs, access)
    finally:
      self.core.close()


class IsauraWriter:
  """Reads a CSV of model outputs and stores them as chunked Parquet files on MinIO.

  Skips molecules already stored, so re-running on a partly stored dataset adds only the new
  rows. Column types follow the model's run_columns contract. The work is done by WriteCore (S2).

  Args:
      input_csv: Path to the CSV file containing model outputs.
      model_id: Ersilia model identifier.
      model_version: Model version string.
      access: Access level for the stored data ("public" or "private").
      bucket: Target MinIO bucket. Defaults to the public bucket.
      endpoint: MinIO endpoint URL. Defaults to local MinIO.
      access_key: MinIO access key.
      secret: MinIO secret key.
  """

  def __init__(
    self,
    input_csv,
    model_id,
    model_version,
    bucket=None,
    endpoint=None,
    access_key=None,
    secret=None,
  ):
    self.input_csv = input_csv
    self.model_id = model_id
    self.model_version = model_version
    # Require an explicit bucket (like the CLI's required -pn); don't silently default to
    # the canonical isaura-public.
    if not bucket:
      raise ValueError(
        "IsauraWriter requires an explicit bucket (project name), e.g. "
        "bucket='isaura-public' or a staging project like 'ersilia-hiv'."
      )
    self.bucket = bucket
    self.base_prefix = get_base(self.model_id, model_version)
    self.access_json_key = get_acc_key(self.base_prefix)
    self.store = MinioStore(endpoint=endpoint, access=access_key, secret=secret)
    self.store.require_bucket(self.bucket)
    self.tmpdir = make_temp("isaura_writer_")
    bind_temp_dirs(self, self.tmpdir)
    # C6: a stored model keeps its recorded layout; a new one needs GitHub metadata (a failed fetch raises).
    self.output_dimension = resolve_output_dimension(
      self.store, self.bucket, self.base_prefix, self.tmpdir, lambda: fetch_schema_from_github(self.model_id),
      required=True,
    )
    self.max_rows = int(chunk_row_limit(self.output_dimension))
    self.access = self._read_bucket_access()
    # W4: wide models track molecules via index.sqlite + bloom, not the JSON index — skip
    # loading/writing it (saves ~300 MB RAM on wide writes). Narrow keeps the JSON index.
    self.bi = BloomIndex(
      self.store,
      self.bucket,
      self.base_prefix,
      self.tmpdir,
      bloom_filename=BLOOM_FILENAME,
      load_index=not is_wide(self.output_dimension),
    )
    self.chunk_state = ChunkState(
      self.store,
      self.bucket,
      self.base_prefix,
      self.tmpdir,
      self.max_rows,
      output_dimension=self.output_dimension,
    )
    # New data meets the run_columns contract (strict types); copies use lossless ones (S2).
    self.core = WriteCore(
      self.store, self.bucket, self.base_prefix, self.tmpdir, self.bi, self.chunk_state, self.output_dimension,
      lambda df: resolve_write_types(self.model_id, list(df.columns)),
    )
    logger.debug(
      f"writer init: bucket={self.bucket} base={self.base_prefix} csv={self.input_csv} output_dim={self.output_dimension} chunk_limit={self.max_rows}"
    )

  def _read_bucket_access(self):
    """Resolve access level: hardcoded for canonical buckets, read from access.json for custom ones.

    P3: only a truly absent access.json means public; unreadable or unknown values raise."""
    return bucket_access(self.store, self.bucket, self.tmpdir)

  def write(self, df=None, show_progress: bool = True):
    """Write model outputs to MinIO, skipping rows already in the store.

    Reads from self.input_csv by default. Pass a DataFrame via df to write
    from memory instead. Deduplicates against the Bloom filter, buffers new
    rows, flushes to Parquet chunks, and finalises the Bloom filter, access
    metadata, and catalog.json when done.

    Args:
        df: Optional DataFrame to write instead of reading from input_csv.
        show_progress: Whether to display a Rich progress bar.
    """
    rows_in = blanks = 0
    new = []
    old_entries = len(self.bi.index) if self.bi.index is not None else len(self.bi.sbf)
    if df is not None:
      total_rows = len(df)
      chunk_iter = (
        df.iloc[start : start + WRITE_INPUT_CHUNK_ROWS] for start in range(0, len(df), WRITE_INPUT_CHUNK_ROWS)
      )
    else:
      try:
        with open(self.input_csv, "rb") as _f:
          total_rows = sum(1 for _ in _f) - 1  # subtract header
      except Exception:
        total_rows = None
      chunk_iter = pd.read_csv(self.input_csv, chunksize=WRITE_INPUT_CHUNK_ROWS)
    progress = None
    task_id = None
    try:
      if show_progress:
        progress = Progress(
          SpinnerColumn(),
          TextColumn("[progress.description]{task.description}"),
          BarColumn(),
          TaskProgressColumn(text_format="[bold bright_cyan]{task.percentage:>3.0f}%[/]"),
          TextColumn("{task.completed}" + ("/{task.total}" if total_rows else "")),
          TimeElapsedColumn(),
          TimeRemainingColumn(),
          console=logger.console,
          transient=False,
        )
        progress.__enter__()
        task_id = progress.add_task(
          f"Writing [bold]{self.model_id}[/bold] → [bold]{self.bucket}[/bold]",
          total=total_rows,
        )
      src = "the DataFrame" if df is not None else self.input_csv
      for chunk in chunk_iter:
        if chunk is None or chunk.empty:
          continue
        added, n_blank = self.core.add(chunk, source=src)
        new.extend(added)
        blanks += n_blank
        rows_in += len(chunk)
        if progress is not None and task_id is not None:
          progress.advance(task_id, len(chunk))
    finally:
      if progress is not None:
        progress.__exit__(None, None, None)
    entries = self.core.finalize(new, self.access)
    actual_new = entries - old_entries
    actual_dupes = rows_in - blanks - actual_new
    dupes_str = f", [dim]{actual_dupes} duplicates skipped[/dim]" if actual_dupes else ""
    blanks_str = f", [yellow]{blanks} blank inputs skipped[/yellow]" if blanks else ""
    console.print(f"[green]✓[/green] [bold]{self.model_id}/{self.model_version}[/bold] → [bold]{self.bucket}[/bold]: [bold]{actual_new}[/bold] molecules written{dupes_str}{blanks_str}")

  def close(self):
    """Close the location sink and release temporary directories created during construction."""
    self.core.close()
    release_temp_dirs(self)

  def __enter__(self):
    return self

  def __exit__(self, et, ev, tb):
    self.close()
