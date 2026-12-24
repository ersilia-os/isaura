"""Reading: IsauraReader (DuckDB, streaming and wide paths, reordering) and IsauraChecker."""

import csv
import json
import os
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import shutil
import sqlite3
import time
import uuid
from contextlib import AbstractContextManager, suppress
from isaura.const import (
  BLOOM_FILENAME, DEFAULT_BUCKET_NAME as PUB, INDEX_FORMAT, INDEX_SQLITE_FILE, INPUT_C, MIN_NNS_RESULT_SIZE,
  STREAM_PARQUET_THRESHOLD, WIDE_READ_BATCH_MEM_FRACTION, WIDE_READ_BATCH_ROWS, WIDE_READ_BATCH_ROWS_MAX,
  WIDE_READ_BATCH_ROWS_MIN, WIDE_REORDER_BUCKET_ROWS, WIDE_REORDER_BUFFER_MB, WIDE_REORDER_GROUP_MB, WIDE_REORDER_MAX_OPEN_BUCKETS,
  WIDE_REORDER_MIN_FREE_MB, WIDE_STREAM_DENSE_BATCH_ROWS, WIDE_STREAM_DOWNLOAD_WORKERS,
  WIDE_STREAM_PREFETCH_FILES,
)
from isaura import cache as _cache
from isaura.errors import IsauraError
from isaura.logging import logger
from isaura.metadata import fetch_schema_from_github
from isaura.nns import get_apprx, group_inputs, require_nns
from isaura.parquet import is_wide, list_parquet_keys
from isaura.progress import ReadProgress, StreamingCsvSink
from isaura.query import query_batched
from isaura.stream import stream_parquet_filtered
from isaura.utils import (
  avail_mem, bind_temp_dirs, get_base, get_coll, get_idx_key, get_pref, hive_prefix, make_temp,
  release_temp_dirs, rss_mb,
)
from isaura.storage import DuckDBMinio, MinioStore
from isaura.index import BloomIndex, resolve_output_dimension, stored_columns


class IsauraChecker(AbstractContextManager):
  """Read-only check of which molecules a model already has stored (Bloom filter).

  Useful before running an expensive model. It never adds molecules: only a
  writer does, once their rows are stored (S6).

  Args:
      bucket: MinIO bucket to operate on.
      model_id: Ersilia model identifier.
      model_version: Model version string.
      store: Optional pre-built MinioStore. Creates one from env vars if absent.
      bloom_filename: Object key suffix for the Bloom filter file.
  """

  def __init__(
    self,
    bucket,
    model_id,
    model_version,
    store=None,
    bloom_filename=BLOOM_FILENAME,
  ):
    self.bucket = bucket
    self.base_prefix = get_base(model_id, model_version)
    self.store = store or MinioStore()
    self.local_dir = make_temp("isaura_checker_")
    bind_temp_dirs(self, self.local_dir)
    self.bi = BloomIndex(
      self.store, self.bucket, self.base_prefix, self.local_dir, bloom_filename=bloom_filename, cache=True
    )

  def seen(self, v):
    """Return True if v has been previously stored (Bloom filter check)."""
    return self.bi.seen(v)

  def seen_many(self, vs):
    """Check multiple values at once. Returns dict mapping each value to [bool_seen, bucket]."""
    return self.bi.seen_many(vs)

  def close(self):
    """Release temporary directories."""
    release_temp_dirs(self)

  def __enter__(self):
    return self

  def __exit__(self, et, ev, tb):
    self.close()


def molecule_header(columns, source):
  """Return the molecule column ("input", else "smiles") among columns; raise ValueError if neither."""
  header = next((c for c in INPUT_C if c in columns), None)
  if header is None:
    raise ValueError(
      f"No molecule column found in {source}. Expected a header named one of "
      f"{list(INPUT_C)}, but found: {list(columns) or 'no columns'}. "
      f"Rename the column to 'input' or 'smiles' and try again."
    )
  return header


class IsauraReader:
  """Retrieves precalculated model outputs from MinIO for a list of molecule inputs.

  Supports two lookup modes:
  - **Exact**: checks the Bloom filter to confirm all inputs are stored, then
    queries Parquet files via DuckDB or streaming.
  - **Approximate**: replaces inputs with their nearest-neighbor equivalents
    from the Milvus NNS service, then retrieves those stored outputs.

  Automatically switches between DuckDB and incremental Parquet streaming
  based on query size, and between normal and wide-table paths based on
  output dimension.

  Args:
      model_id: Ersilia model identifier.
      model_version: Model version string.
      input_csv: Path to a CSV file with an "input" or "smiles" column.
      approximate: If True, use nearest-neighbor search instead of exact lookup.
      bucket: Source MinIO bucket. Defaults to the public bucket.
      endpoint: MinIO endpoint URL.
      access_key: MinIO access key.
      secret: MinIO secret key.
  """

  def __init__(
    self,
    model_id,
    model_version,
    input_csv,
    approximate,
    bucket=None,
    endpoint=None,
    access_key=None,
    secret=None,
  ):
    self.model_id = model_id
    self.model_version = model_version
    self.approximate = approximate
    self.input_csv = input_csv
    self.bucket = bucket or PUB
    self.endpoint = endpoint
    self.base = get_base(self.model_id, model_version)
    self.pref = get_pref(self.model_id, self.model_version)
    self.collection = get_coll(self.model_id, self.model_version)
    self.index_key = get_idx_key(self.base)
    self.tmpdir = make_temp("isaura_reader_")
    bind_temp_dirs(self, self.tmpdir)
    self.store = MinioStore(endpoint=self.endpoint, access=access_key, secret=secret)
    self.store.require_bucket(self.bucket)
    self.duck = DuckDBMinio(endpoint=self.endpoint, access=access_key, secret=secret)
    self.bi = BloomIndex(
      self.store,
      self.bucket,
      self.base,
      self.tmpdir,
      bloom_filename=BLOOM_FILENAME,
      load_index=False,
      cache=True,
    )
    # C6: layout from the stored catalog.json first, GitHub only as a fallback.
    self.output_dimension = resolve_output_dimension(
      self.store, self.bucket, self.base, self.tmpdir, lambda: fetch_schema_from_github(self.model_id)
    )
    self.wide_model = is_wide(self.output_dimension)
    logger.debug(
      f"reader init bucket={self.bucket} base={self.base} csv={self.input_csv} output_dim={self.output_dimension} wide={self.wide_model}"
    )

  def close(self):
    release_temp_dirs(self)

  def __enter__(self):
    return self

  def __exit__(self, et, ev, tb):
    self.close()

  def _wanted(self, df=None):
    """Parse molecule inputs from input_csv or a DataFrame.

    Returns:
        Tuple of (list_of_input_strings, column_header_name). The header is
        always "input" (canonical output label) regardless of whether the
        source column was named "input" or "smiles".
    """
    if df is None and hasattr(self, "_cached_wanted"):
      return self._cached_wanted
    wanted = []
    if df is not None:
      logger.debug(f"[read:wanted] parsing inputs from dataframe rows={len(df)}")
      in_col = self._resolve_input_header(list(df.columns), source="input dataframe")
      for v in df[in_col].tolist():
        v = ("" if v is None else str(v)).strip()
        if v:
          wanted.append(v)
    else:
      logger.debug(f"[read:wanted] parsing inputs from csv={self.input_csv}")
      with open(self.input_csv, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        in_col = self._resolve_input_header(reader.fieldnames or [], source=self.input_csv)
        for row in reader:
          v = (row.get(in_col) or "").strip()
          if v:
            wanted.append(v)
    # Downstream (streamer rename, reorder, output CSV) uses this only as the
    # molecule column label — always emit "input", never the stored "smiles".
    header = "input"
    logger.debug(f"[read:wanted] collected inputs={len(wanted)} in_col={in_col} header={header}")
    if df is None:
      self._cached_wanted = (wanted, header)
    return (wanted, header)

  def _resolve_input_header(self, columns, source):
    """Return the molecule column among `columns`, or exit with a clear error.

    The input must have a column named one of INPUT_C ("input" or "smiles").
    A wrong/missing header is the usual cause of a "0 found" result, so fail
    loudly here naming the expected vs actual headers instead of silently
    collecting no inputs.
    """
    try:
      return molecule_header(columns, source)
    except ValueError as e:
      raise IsauraError(str(e)) from e

  def _prepare_read(self, df=None, missing_note="they come back as blank rows"):
    """Validate inputs and resolve them to queryable molecule strings.

    Exact mode: the Bloom filter marks unstored inputs; one warning names them (C4: no exit).
    Approximate mode: replaces inputs with their nearest stored neighbors.

    Returns:
        Tuple of (start_time, resolved_wanted_list, header_column_name, unstored_set).
    """
    # Only the input_csv path (df=None) is cached; a df may differ on every call.
    if df is None and hasattr(self, "_cached_prepare"):
      return self._cached_prepare
    index = None
    unstored = set()
    t0 = time.time()
    wanted, header = self._wanted(df=df)
    if self.approximate:
      require_nns()  # S9: fail before downloading the index
      logger.debug(f"[read:prepare] approximate mode — loading index for collection={self.collection}")
      index = self._load_index()
      if index and len(index) < MIN_NNS_RESULT_SIZE:
        raise IsauraError(
          f"Approximate search needs at least {MIN_NNS_RESULT_SIZE} stored molecules, found {len(index)}."
        )
      st = time.perf_counter()
      wanted = get_apprx(wanted, self.collection)
      et = time.perf_counter()
      logger.debug(f"Approximate inputs are retrieved {len(wanted)} in {et - st:.2f} seconds!")
      group_inputs(wanted, index, bloom=self.bi)
    else:
      logger.debug(f"[read:prepare] exact mode — checking bloom filter for {len(wanted)} inputs")
      bloom_t0 = time.perf_counter()
      missing = list(dict.fromkeys(v for v in wanted if not self.bi.seen(v)))
      bloom_dt = time.perf_counter() - bloom_t0
      logger.debug(f"[read:prepare] bloom check done in {bloom_dt:.3f}s missing={len(missing)}")
      if missing:
        ex = ", ".join(missing[:5]) + (", ..." if len(missing) > 5 else "")
        logger.warning(
          f"{len(missing)} of {len(set(wanted))} molecules are not stored for {self.pref} in {self.bucket}; "
          f"{missing_note}: {ex}"
        )
      unstored = set(missing)
    prep_dt = time.time() - t0
    logger.debug(f"[read:prepare] ready inputs={len(wanted)} header={header} prep_time={prep_dt:.2f}s")
    if df is None:
      self._cached_prepare = (t0, wanted, header, unstored)
    return (t0, wanted, header, unstored)

  def _detect_parquet_col(self, header):
    """Return the molecule column name actually used in stored Parquet files, else header.

    WS4.2: reads one chunk's footer (range requests), not the whole chunk.
    """
    names = set(self._stored_names())
    return next((c for c in [header] + INPUT_C if c in names), header)

  def _open_source(self, wanted, fetch, header, batch_size, ordered, progress, found):
    """Rows for `wanted`, looking up only `fetch` (C3); every found molecule is added to `found`.

    ordered=True: one row per input, in input order, repeats repeated, first stored copy wins,
    blank rows for misses. ordered=False: found rows only, any order (pull).
    Strategy: "wide" streams chunk files; "stream" for >= STREAM_PARQUET_THRESHOLD inputs; else DuckDB.
    Ordered streams are reordered on disk (_reorder_external); DuckDB reads are small, reordered in memory.
    """
    prefix = hive_prefix(self.base) + "/"
    if self.wide_model:
      wbs = self._wide_batch_size()
      logger.debug(f"[read] wide streaming n={len(wanted)} ordered={ordered} bucket={self.bucket}")
      raw = _track_found(stream_parquet_filtered(
        self.store, self.bucket, prefix, fetch, header=header, batch_size=wbs, progress=progress,
        locations=self._wide_locations(fetch), as_arrow=ordered, **self._wide_stream_kwargs(),
      ), header, found)
      return self._reorder_external(wanted, header, raw, wbs) if ordered else raw
    if len(wanted) >= STREAM_PARQUET_THRESHOLD:
      logger.debug(f"[read] streaming n={len(wanted)} bucket={self.bucket}")
      raw = _track_found(stream_parquet_filtered(
        self.store, self.bucket, prefix, fetch, header=header, batch_size=batch_size, progress=progress,
        as_arrow=ordered,
      ), header, found)
      return self._reorder_external(wanted, header, raw, batch_size) if ordered else raw  # S1: bounded memory
    logger.debug(f"[read] duckdb n={len(wanted)} bucket={self.bucket}")
    if fetch:
      files = list_parquet_keys(self.store, self.bucket, self.base)
      parquet_col = self._detect_parquet_col(header)
      raw = query_batched(self.duck.con, parquet_col, fetch, files, batch_size=batch_size, tmpdir=self.tmpdir)
      if parquet_col != header:
        raw = _rename_col(raw, parquet_col, header)
    else:
      raw = iter(())
    raw = _track_found(raw, header, found)
    return self._reorder_batched(wanted, header, raw, batch_size) if ordered else raw

  def _stored_names(self):
    """Column names of one stored chunk, read once per reader from its footer; [] if none."""
    if not hasattr(self, "_cached_names"):
      self._cached_names = stored_columns(self.store, self.bucket, self.base) or []
    return self._cached_names

  def _stored_columns(self, header):
    """Column names of the stored chunks (one footer read), molecule column named `header`."""
    if not hasattr(self, "_cached_columns"):
      names = self._stored_names()
      mol = next((c for c in [header] + INPUT_C if c in names), None)
      self._cached_columns = [header if c == mol else c for c in names] if mol else [header]
    return self._cached_columns

  def _warn_not_found(self, fetch, found):
    """C3: molecules the Bloom filter claims but no stored row holds are reported once."""
    lost = [v for v in fetch if v not in found]
    if lost:
      ex = ", ".join(lost[:5]) + (", ..." if len(lost) > 5 else "")
      logger.warning(
        f"{len(lost)} molecules are marked as stored for {self.pref} in {self.bucket} but have no stored row; "
        f"they come back blank: {ex}"
      )

  def _wide_stream_kwargs(self):
    """Auto-scaled download/decode knobs for the wide-model streaming path.

    Returns the kwargs to pass to stream_parquet_filtered so wide reads/pulls
    get more parallel downloads, a deeper prefetch window, and larger dense
    batches. Values come from const (machine-computed, env-overridable) and
    apply ONLY here — narrow models keep stream_parquet_filtered's defaults.
    """
    return {
      "download_workers": WIDE_STREAM_DOWNLOAD_WORKERS,
      "prefetch_files": WIDE_STREAM_PREFETCH_FILES,
      "dense_batch_rows": WIDE_STREAM_DENSE_BATCH_ROWS,
    }

  def _wide_batch_size(self):
    """Rows per batch for a wide read, sized to keep one batch within a RAM budget.

    A pinned WIDE_READ_BATCH_ROWS env value wins; otherwise compute from
    available RAM and the model's output width (a wider model → fewer rows per
    batch for the same memory), clamped to [MIN, MAX]. Reduces the number of
    .to_pandas() conversions on capable machines while staying safe on a
    low-resource laptop.
    """
    width = self.output_dimension or 100
    if WIDE_READ_BATCH_ROWS > 0:
      rows = WIDE_READ_BATCH_ROWS
    else:
      # ~8 bytes/cell; the Arrow→pandas copy is transient on top of this budget.
      rows = int(avail_mem() * WIDE_READ_BATCH_MEM_FRACTION / (max(1, width) * 8))
      rows = max(WIDE_READ_BATCH_ROWS_MIN, min(WIDE_READ_BATCH_ROWS_MAX, rows))
    logger.debug(
      f"[read] wide knobs: batch_size={rows} width={width} workers={WIDE_STREAM_DOWNLOAD_WORKERS} "
      f"prefetch={WIDE_STREAM_PREFETCH_FILES} dense_batch={WIDE_STREAM_DENSE_BATCH_ROWS}"
    )
    return rows

  def _load_index(self):
    """Download and parse the JSON index for this model. Returns [] on failure."""
    local = os.path.join(self.tmpdir, f"{uuid.uuid4().hex}.json")
    downloaded = False
    try:
      try:
        self.store.download_file(self.bucket, self.index_key, local)
        downloaded = True
      except Exception as e:
        logger.error(
          f"Exception occurred when downloading the index (bucket={self.bucket}, key={self.index_key}, local={local}): {e}"
        )
        return []
      if not downloaded or not os.path.exists(local):
        return []
      try:
        with open(local, "r", encoding="utf-8") as f:
          return json.load(f)
      except Exception as e:
        logger.error(f"Exception occurred when reading/parsing index JSON (local={local}): {e}")
        return []
    finally:
      try:
        if os.path.exists(local):
          os.remove(local)
      except Exception as e:
        logger.error(f"Exception occurred when removing temp index file (local={local}): {e}")

  def _wide_locations(self, wanted):
    """Allow-set {chunk: set(row_groups)} for `wanted` from index.sqlite, or None → full scan.

    Correctness-first: returns None (scan everything, exactly as before) whenever the index
    can't be fully trusted — absent, wrong format, query error, OR any wanted key not found
    in it (a partial/stale index must never silently drop a present molecule). The per-row-group
    is_in re-check in the streamer guards against index false positives. Kill switch:
    ISAURA_DISABLE_INDEX_PRUNE=1.
    """
    if os.getenv("ISAURA_DISABLE_INDEX_PRUNE"):
      return None
    # Reuse the allow-set only for the same `wanted` list it was built from; a reader
    # reused across read(df=...) calls gets a new list each time.
    cached = getattr(self, "_cached_locations", None)
    if cached is None or cached[0] is not wanted:
      self._cached_locations = (wanted, self._compute_wide_locations(wanted))
    return self._cached_locations[1]

  def _compute_wide_locations(self, wanted):
    local = os.path.join(self.tmpdir, f"index_{uuid.uuid4().hex}.sqlite")
    try:
      if not _cache.download(self.store, self.bucket, f"{self.base}/{INDEX_SQLITE_FILE}", local):  # WS4.1
        raise FileNotFoundError(INDEX_SQLITE_FILE)
    except Exception:
      logger.debug("[read] no index.sqlite — full scan")
      return None
    try:
      conn = sqlite3.connect(f"file:{local}?mode=ro", uri=True)
      try:
        fmt = conn.execute("SELECT v FROM meta WHERE k='format'").fetchone()
        if not fmt or fmt[0] != INDEX_FORMAT:
          logger.debug(f"[read] index.sqlite format={fmt!r} != {INDEX_FORMAT!r} — full scan")
          return None
        uniq = list(set(wanted))
        locs, found = {}, 0
        for i in range(0, len(uniq), 900):  # under SQLite's default host-parameter limit
          batch = uniq[i : i + 900]
          rows = conn.execute(
            f"SELECT chunk, rg FROM loc WHERE key IN ({','.join('?' * len(batch))})", batch
          ).fetchall()
          found += len(rows)
          for c, g in rows:
            locs.setdefault(c, set()).add(g)
      finally:
        conn.close()
    except Exception as e:
      logger.warning(f"[read] index.sqlite lookup failed: {e} — full scan")
      return None
    finally:
      with suppress(Exception):
        os.remove(local)
    if found < len(uniq):
      logger.debug(f"[read] index covers {found}/{len(uniq)} keys — full scan (fallback)")
      return None
    logger.debug(f"[read] index prune: {len(uniq)} keys -> {len(locs)} chunks selected")
    return locs

  def _reorder(self, wanted, header, result_df):
    """One row per input in `wanted` order: the first stored copy, or a blank row for a miss."""
    if result_df.empty and list(result_df.columns) in ([], [header]):
      return pd.DataFrame({header: list(wanted)})
    cols = list(result_df.columns)
    keys = result_df[header].astype(str).str.strip()
    first = ~keys.duplicated()
    out = result_df[first.to_numpy()].set_axis(keys[first].to_numpy(), axis=0).reindex(list(wanted))
    out = out.reset_index(drop=True)
    out[header] = list(wanted)
    return out[cols]

  def _reorder_batched(self, wanted, header, source_iter, batch_size=10000):
    """Collect found rows, reorder them to `wanted`, then yield batch_size chunks."""
    parts = [c for c in source_iter if c is not None and len(c)]
    found = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=[header])
    del parts
    ordered = self._reorder(wanted, header, found)
    for start in range(0, len(ordered), batch_size):
      yield ordered.iloc[start : start + batch_size].copy()

  def _reorder_external(self, wanted, header, source_iter, batch_size=10000):
    """Reorder streamed rows to wanted order with bounded memory (external sort): wide reads and large
    narrow reads (S1).

    Consumes ``source_iter`` — DataFrames of found rows in arbitrary store order
    (e.g. from stream_parquet_filtered) — and yields DataFrames in exact
    ``wanted`` order, batch_size rows at a time. Rows are scattered to on-disk
    "bucket" Parquet files keyed by input position (Pass A), then gathered one
    bucket at a time in order (Pass B), so peak RAM is ~one bucket rather than
    the full result set.

    Guarantees: output has exactly len(wanted) rows; misses appear as
    None-filled rows in their input position; duplicate inputs are emitted once
    per occurrence; pairing is matched by ``header`` value, with a guard that
    raises if any row would land against the wrong input (a fatal data error).
    """
    import numpy as np

    n = len(wanted)
    if n == 0:
      return

    # input value -> list of positions (preserves order and duplicates)
    wanted_norm = [str(v).strip() for v in wanted]
    positions = {}
    for i, k in enumerate(wanted_norm):
      positions.setdefault(k, []).append(i)

    # Widen the bucket span so the number of open writers/files stays under the
    # cap, then size buckets so one fits comfortably in RAM during the gather.
    span = max(WIDE_REORDER_BUCKET_ROWS, (n + WIDE_REORDER_MAX_OPEN_BUCKETS - 1) // WIDE_REORDER_MAX_OPEN_BUCKETS)
    n_buckets = (n + span - 1) // span

    spill = os.path.join(self.tmpdir, f"reorder_{uuid.uuid4().hex}")
    os.makedirs(spill, exist_ok=True)
    try:
      free_mb = shutil.disk_usage(spill).free // (1024 * 1024)
      if free_mb < WIDE_REORDER_MIN_FREE_MB:
        logger.warning(
          f"[reorder] low spill space: {free_mb}MB free at {spill} (< {WIDE_REORDER_MIN_FREE_MB}MB)"
        )
    except Exception:
      pass

    # WS4.3: spill files hold `per_group` neighbouring buckets (up to WIDE_REORDER_GROUP_MB in pandas);
    # the gather still aligns one bucket at a time, so output batches and dtypes are unchanged.
    group_paths = {}   # group idx -> spill files, in write order
    held, held_bytes = {}, 0  # group idx -> Arrow pieces kept in memory until the budget is hit
    per_group = 1

    def spill_held(gs):
      # One closed file per group per spill: an open writer keeps ~1.9 MB per row group for 2,048 columns.
      for g in gs:
        paths = group_paths.setdefault(g, [])
        paths.append(os.path.join(spill, f"group_{g}_{len(paths)}.parquet"))
        pq.write_table(pa.concat_tables(held.pop(g)), paths[-1])
    locked_schema = None
    scattered = 0
    try:
      # --- Pass A: scatter found rows to per-position-range bucket files ---
      # WS4.3: in Arrow; pieces may be DataFrames or Arrow tables. The bucket schema is the
      # first piece's pandas round trip, as before, so bucket files and output types are unchanged.
      for chunk in source_iter:
        if chunk is None or len(chunk) == 0:
          continue
        tbl = chunk if isinstance(chunk, pa.Table) else pa.Table.from_pandas(chunk, preserve_index=False)
        # Fan each row out to every position its input occupies (duplicates).
        rows, pos = [], []
        for r, k in enumerate(tbl.column(header).to_pylist()):
          p = positions.get(str(k).strip())
          if p:
            rows.extend([r] * len(p))
            pos.extend(p)
        if not rows:
          continue
        scattered += len(rows)

        def as_pandas():  # the pre-WS4 path: whole-piece pandas dtypes, then the kept rows
          return (chunk if isinstance(chunk, pd.DataFrame) else tbl.to_pandas()).iloc[rows].assign(__order=pos)

        if locked_schema is None:
          first = as_pandas()
          locked_schema = pa.Table.from_pandas(first, preserve_index=False).schema
          for i, f in enumerate(locked_schema):  # pandas types an all-blank text column as null: keep the stored type
            if pa.types.is_null(f.type) and f.name in tbl.column_names:
              locked_schema = locked_schema.set(i, f.with_type(tbl.schema.field(f.name).type))
          row_bytes = max(1, int(first.memory_usage(deep=True).sum()) // len(first))
          per_group = max(1, int(WIDE_REORDER_GROUP_MB * 1024 * 1024 // (span * row_bytes)))
          del first
        try:
          part_tbl = tbl.take(pa.array(rows, pa.int64())).append_column("__order", pa.array(pos, pa.int64()))
          part_tbl = part_tbl.select(locked_schema.names)
          if part_tbl.schema.equals(locked_schema):  # usual case: skip a no-op cast per column
            part_tbl = part_tbl.replace_schema_metadata(locked_schema.metadata)
          else:
            part_tbl = part_tbl.cast(locked_schema)
        except (pa.ArrowInvalid, pa.ArrowNotImplementedError, pa.ArrowTypeError):  # rare: e.g. all-blank text
          part_tbl = pa.Table.from_pandas(as_pandas(), schema=locked_schema, preserve_index=False)
        groups = np.asarray(pos, dtype=np.int64) // span // per_group
        order = np.argsort(groups, kind="stable")  # stable: arrival order kept, first stored copy still wins
        if (order != np.arange(len(order))).any():
          part_tbl, groups = part_tbl.take(pa.array(order)), groups[order]
        held_bytes += part_tbl.nbytes
        gs, starts = np.unique(groups, return_index=True)
        for g, a, z in zip(gs, starts, list(starts[1:]) + [len(groups)]):
          held.setdefault(int(g), []).append(part_tbl.slice(a, z - a))  # zero-copy slices
        del part_tbl
        if held_bytes > WIDE_REORDER_BUFFER_MB * 1024 * 1024:
          spill_held(list(held))
          held_bytes = 0
      spill_held([g for g in held if g in group_paths])  # a group is all on disk or all in memory

      logger.debug(
        f"[reorder] scattered rows={scattered} groups spilled={len(group_paths)} span={span} "
        f"buckets per group={per_group} n={n} rss={rss_mb():.0f}MB"
      )

      # --- Pass B: gather one bucket at a time, in input order ---
      cols = [c for c in (locked_schema.names if locked_schema is not None else self._stored_columns(header)) if c != "__order"]
      gtbl, gbuckets = None, None
      for b in range(n_buckets):
        if b % per_group == 0:  # load the next group once
          g = b // per_group
          paths = group_paths.get(g)
          gtbl = pa.concat_tables([pq.read_table(f) for f in paths] if paths else held.pop(g)) if paths or g in held else None
          gbuckets = gtbl.column("__order").to_numpy() // span if gtbl is not None else None
        lo = b * span
        hi = min((b + 1) * span, n)
        idxrange = list(range(lo, hi))
        want_slice = wanted_norm[lo:hi]
        mask = gbuckets == b if gbuckets is not None else None
        if mask is not None and mask.any():
          bdf = (gtbl if mask.all() else gtbl.filter(pa.array(mask))).to_pandas()
          if "__order" in bdf.columns:
            bdf = bdf.drop_duplicates(subset="__order", keep="first").set_index("__order")
          aligned = bdf.reindex(idxrange)
        else:
          aligned = pd.DataFrame(index=idxrange)
        aligned = aligned.reindex(columns=cols)
        # Fatal pairing guard: any present row must match its position's input.
        present = aligned[header].notna().to_numpy()
        if present.any():
          stored = aligned[header].astype(str).str.strip().to_numpy()
          mism = present & (stored != np.asarray(want_slice, dtype=object))
          if mism.any():
            j = int(np.argmax(mism))
            raise ValueError(
              f"[reorder] FATAL input/output mismatch at position {lo + j}: stored input "
              f"{stored[j]!r} does not match requested {want_slice[j]!r}"
            )
        # Misses keep blank descriptors; set header for every position.
        aligned[header] = want_slice
        aligned = aligned.reset_index(drop=True)
        for start in range(0, len(aligned), batch_size):
          yield aligned.iloc[start : start + batch_size].copy()
    finally:
      shutil.rmtree(spill, ignore_errors=True)

  def _rows(self, wanted, unstored, header, batch_size, ordered, progress):
    """Yield result frames for `wanted` (see _open_source) and warn about claimed-but-missing rows."""
    fetch = [v for v in dict.fromkeys(wanted) if v not in unstored]
    found = set()
    source = self._open_source(wanted, fetch, header, batch_size, ordered, progress, found)
    try:
      for chunk in source:
        if ordered and list(chunk.columns) == [header]:
          chunk = chunk.reindex(columns=self._stored_columns(header))
        yield chunk
    finally:
      close = getattr(source, "close", None)
      if close is not None:
        close()
    self._warn_not_found(fetch, found)

  def read(self, output_csv=None, df=None):
    """Retrieve stored outputs and return them as a DataFrame (or write to CSV).

    C3/C4: one row per non-blank input, in input order, repeats repeated; molecules that are
    not stored come back as blank rows (input filled) with one warning. S1: read_batched, collected.

    Args:
        output_csv: Optional path to write results to. If set, returns empty DataFrame.
        df: Optional DataFrame of inputs to use instead of input_csv.

    Returns:
        DataFrame of results, or empty DataFrame if written to output_csv.
    """
    if output_csv:
      for _ in self.read_batched(output_csv=output_csv, df=df):
        pass
      return pd.DataFrame()
    parts = list(self.read_batched(df=df))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()

  def read_batched(self, batch_size=10000, output_csv=None, df=None, ordered=True):
    """Retrieve stored outputs as a generator of DataFrames, optionally writing to CSV.

    Memory-efficient alternative to read() for large result sets. Yields one
    DataFrame per batch. If output_csv is set, also streams results to disk.

    Args:
        batch_size: Number of rows per yielded DataFrame.
        output_csv: Optional path to write all results to as they are streamed.
        df: Optional DataFrame of inputs to use instead of input_csv.
        ordered: True (default): the read() contract, one row per input in input order, blank
            rows for misses. False: only found rows, in any order, no padding (pull); bounded
            memory, which matters for wide models (output dimension >= 100) over large inputs.

    Yields:
        DataFrames of matching rows in batch_size chunks.
    """
    note = "they come back as blank rows" if ordered else "they are skipped"
    t0, wanted, header, unstored = self._prepare_read(df=df, missing_note=note)
    if not wanted:
      logger.debug("[read_batched] no inputs — returning")
      return
    total_rows = 0
    n_chunks = 0
    sink = None
    source = None
    try:
      with ReadProgress(
        total_inputs=len(wanted),
        console=logger.console,
        description=f"Reading [bold]{self.model_id}[/bold] → [bold]{self.bucket}[/bold]",
        writing_description=(f"Writing [bold]{self.model_id}[/bold] → [bold]{output_csv}[/bold]" if output_csv else None),
      ) as progress:
        source = self._rows(wanted, unstored, header, batch_size, ordered, progress)
        if output_csv:
          logger.debug(f"[read_batched] streaming csv to {output_csv}")
          sink = StreamingCsvSink(output_csv)
          sink.__enter__()
        for chunk in source:
          n_chunks += 1
          if sink is not None:
            sink.write_df(chunk)
          total_rows += len(chunk)
          progress.update(
            stage="emitting", emitted_rows=total_rows, unresolved=max(0, len(wanted) - total_rows)
          )
          yield chunk
    except IsauraError:
      raise
    except Exception as e:
      raise IsauraError(f"Read failed: {e}") from e
    finally:
      if sink is not None:
        sink.__exit__(None, None, None)
        logger.debug(f"[read_batched] csv closed rows={total_rows} path={output_csv}")
      close = getattr(source, "close", None)
      if close is not None:
        close()
    elapsed = time.time() - t0
    rate = total_rows / elapsed if elapsed > 0 and total_rows else 0.0
    logger.debug(
      f"[read_batched] done model={self.pref} inputs={len(wanted)} matched={total_rows} "
      f"chunks={n_chunks} elapsed={elapsed:.2f}s rate={rate:.1f}/s rss={rss_mb():.0f}MB"
    )


def _track_found(source, header, found):
  """Pass frames through, adding each frame's molecules to `found`; closes `source` when done."""
  try:
    for chunk in source:
      if chunk is not None and len(chunk):
        if isinstance(chunk, pa.Table):
          found.update(str(v).strip() for v in chunk.column(header).to_pylist())
        else:
          found.update(chunk[header].astype(str).str.strip())
      yield chunk
  finally:
    close = getattr(source, "close", None)
    if close is not None:
      close()


def _rename_col(batches, src, dst):
  for chunk in batches:
    if src in chunk.columns:
      chunk = chunk.rename(columns={src: dst})
    yield chunk


def _reader_creds(c):
  """cloud_credentials() as IsauraReader keyword arguments."""
  return {"endpoint": c["endpoint"], "access_key": c["access"], "secret": c["secret"]}
