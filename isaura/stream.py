import os
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from isaura.const import (
  INPUT_C,
  STREAM_DENSE_BATCH_ROWS,
  STREAM_DENSE_FILE_RATIO,
  STREAM_DOWNLOAD_WORKERS,
  STREAM_PREFETCH_FILES,
  WIDE_READ_TARGET_BYTES,
)
from isaura.logging import logger
from isaura.utils import cleanup_temp_dir, make_temp, rss_mb


def _safe_decode_rows(pf, target_bytes=WIDE_READ_TARGET_BYTES, floor=256, ceil=1_000_000):
  """Max rows to decode/convert at once so one batch stays within target_bytes.

  Derived from the file's ACTUAL uncompressed bytes/row (parquet metadata), so
  it bounds RAM regardless of how the data was typed: a file whose numeric
  outputs were stored as wide string columns has a large bytes/row and shrinks
  automatically, while a compact numeric file is left at the generous ceiling
  (so narrow/typed reads behave exactly as before).
  """
  md = pf.metadata
  if md is None or md.num_rows <= 0 or md.num_row_groups <= 0:
    return ceil
  rg = md.row_group(0)
  rows = rg.num_rows or 1
  bytes_per_row = max(1, rg.total_byte_size // rows)
  return max(floor, min(ceil, int(target_bytes // bytes_per_row)))


DOWNLOAD_RETRIES = 3  # C3: retries per chunk file before the read fails
DOWNLOAD_BACKOFF = 0.5  # seconds, doubled per retry


def _download_with_retry(store, bucket, key, local):
  """Download one chunk file, retrying DOWNLOAD_RETRIES times with backoff; then raise."""
  for attempt in range(DOWNLOAD_RETRIES + 1):
    try:
      return store.download_file(bucket, key, local)
    except Exception as e:
      if attempt == DOWNLOAD_RETRIES:
        raise RuntimeError(f"[stream] download of {key} failed after {attempt + 1} attempts: {e}") from e
      logger.warning(f"[stream] download of {key} failed ({e}); retrying")
      time.sleep(DOWNLOAD_BACKOFF * (2 ** attempt))


def _chunk_idx_of(key):
  """Parse the integer chunk index N from a `.../chunk_<N>.parquet` key, or None."""
  try:
    return int(key.rsplit("/chunk_", 1)[1].split(".")[0])
  except Exception:
    return None


def _yield_filtered_chunks(filtered, header, batch_size, wanted_set, progress_cb):
  """Slice a filtered PyArrow Table into DataFrames and track resolved molecules.

  Yields each slice as a DataFrame and removes matched molecules from
  wanted_set so the caller knows which inputs are still outstanding.

  Args:
      filtered: PyArrow Table already filtered to matching rows.
      header: Column name identifying each molecule (e.g. "input").
      batch_size: Maximum rows per yielded DataFrame.
      wanted_set: Mutable set of molecule strings still to be found. Modified in place.
      progress_cb: Optional callable receiving the row count of each batch.

  Yields:
      Tuple of (DataFrame, n_newly_resolved).
  """
  remaining_delta = 0
  for start in range(0, filtered.num_rows, batch_size):
    chunk = filtered.slice(start, batch_size).to_pandas(split_blocks=True, self_destruct=True)
    matched = set(chunk[header].astype(str).str.strip())
    n = len(matched & wanted_set)
    wanted_set -= matched
    remaining_delta += n
    if progress_cb:
      progress_cb(len(chunk))
    yield chunk, n
    del chunk


def stream_parquet_filtered(
  store,
  bucket,
  prefix,
  wanted,
  header="input",
  batch_size=10000,
  dense_file_ratio=STREAM_DENSE_FILE_RATIO,
  progress=None,
  download_workers=None,
  prefetch_files=None,
  dense_batch_rows=None,
  locations=None,
):
  """Stream matching rows from Parquet chunk files on MinIO without loading all files into memory.

  Downloads one chunk file at a time, filters it for the wanted molecules,
  and yields matching rows as DataFrames. Stops early once all wanted molecules
  have been found. Two read strategies are used per file:

  - **Dense mode**: when most rows in a file are expected to match (ratio >= dense_file_ratio),
    reads the file in large batches and filters each batch in memory.
  - **Row-group mode**: reads only the input column first to check for matches,
    then fetches the full row group only if matches exist (saves I/O on sparse queries).

  Args:
      store: MinioStore used to download chunk files.
      bucket: Source bucket.
      prefix: Key prefix under which chunk files are listed.
      wanted: List or set of molecule input strings to look up.
      header: Column name identifying each molecule (default "input").
      batch_size: Maximum rows per yielded DataFrame.
      dense_file_ratio: Fraction of a file's rows that must be wanted to use dense mode.
      progress: Optional ReadProgress instance for live progress updates.
      download_workers: Concurrent download threads. None → STREAM_DOWNLOAD_WORKERS.
          The wide-model call site passes the auto-scaled WIDE_STREAM_DOWNLOAD_WORKERS.
      prefetch_files: Download window size. None → STREAM_PREFETCH_FILES.
      dense_batch_rows: Dense-mode batch size. None → STREAM_DENSE_BATCH_ROWS.
      locations: Optional {chunk_idx: set(row_group_idx)} allow-set from the W4 index.
          When given, only those chunks are downloaded and only those row groups scanned
          (the per-row-group is_in re-check below stays as superset safety). None → scan
          every chunk/row group exactly as before. The caller passes None to force a full
          scan whenever the index can't be trusted to cover all wanted keys.

  Yields:
      DataFrames of matching rows, in file order.
  """
  download_workers = STREAM_DOWNLOAD_WORKERS if download_workers is None else download_workers
  prefetch_files = STREAM_PREFETCH_FILES if prefetch_files is None else prefetch_files
  dense_batch_rows = STREAM_DENSE_BATCH_ROWS if dense_batch_rows is None else dense_batch_rows
  wanted_set = set(wanted) if not isinstance(wanted, set) else wanted
  remaining = len(wanted_set)
  wanted_arr = pa.array(list(wanted_set))
  tmpdir = make_temp("isaura_stream_")
  keys = []
  total_rows_yielded = 0
  n_chunks_yielded = 0
  chunks_total = 0
  rgs_scanned = 0
  rgs_available = 0
  executor = None
  try:
    keys = sorted(
      (
        obj["Key"]
        for obj in store.list_keys(bucket, prefix)
        if obj["Key"].endswith(".parquet") and "/chunk_" in obj["Key"]
      )
    )

    # W4 chunk-level prune: skip whole chunk files the index says hold no wanted key.
    chunks_total = len(keys)
    if locations is not None:
      keys = [k for k in keys if _chunk_idx_of(k) in locations]
      logger.debug(f"[stream] index prune: {len(keys)}/{chunks_total} chunks selected")

    logger.debug(f"[stream] starting: {len(keys)} files, {remaining} wanted, batch_size={batch_size}")
    if progress is not None:
      progress.update(
        stage="starting",
        files_done=0,
        files_total=len(keys),
        found_rows=0,
        emitted_rows=0,
        unresolved=remaining,
      )

    # Download chunk files concurrently, a bounded window ahead of the consumer,
    # so network I/O overlaps the (single-threaded) decode/filter/yield below and
    # the downstream local-MinIO write. Only downloads run on the pool; all arrow/
    # pandas work stays on this thread. The window bounds disk use and caps wasted
    # downloads at `window` files past the point all wanted inputs are resolved.
    executor = ThreadPoolExecutor(max_workers=max(1, download_workers))
    window = max(1, prefetch_files)
    inflight = deque()
    next_submit = 0

    def _submit_more():
      nonlocal next_submit
      while len(inflight) < window and next_submit < len(keys):
        si = next_submit
        skey = keys[si]
        slocal = os.path.join(tmpdir, f"s_{si}.parquet")
        fut = executor.submit(_download_with_retry, store, bucket, skey, slocal)
        inflight.append((si, skey, slocal, fut))
        next_submit += 1

    _submit_more()
    while inflight:
      if remaining <= 0:
        break
      ki, key, local, fut = inflight.popleft()
      # Keep the window full while this file is decoded/filtered below.
      _submit_more()
      if remaining < len(wanted_arr) * 0.5:
        wanted_arr = pa.array(list(wanted_set))
      if progress is not None:
        progress.update(stage="scanning file", files_done=ki, files_total=len(keys), unresolved=remaining)

      try:
        fut.result()  # C3: a chunk that keeps failing fails the read instead of being skipped
      except Exception:
        try:
          os.remove(local)
        except Exception:
          pass
        raise

      try:
        pf = pq.ParquetFile(local)
        n_rg = pf.metadata.num_row_groups
        n_rows = pf.metadata.num_rows
        # W4 row-group prune: within a selected chunk, scan only the row groups the index
        # points at (default = all). The per-row-group is_in re-check below is unchanged.
        allowed_rgs = locations.get(_chunk_idx_of(key)) if locations is not None else None
        rg_list = (
          sorted(r for r in allowed_rgs if 0 <= r < n_rg) if allowed_rgs is not None else list(range(n_rg))
        )
        rgs_available += n_rg
        rgs_scanned += len(rg_list)
        if not rg_list:
          continue
        use_dense = (
          bool(dense_file_ratio) and n_rows > 0 and remaining >= max(1, int(n_rows * dense_file_ratio))
        )

        schema_names = set(pf.schema_arrow.names)
        parquet_col = next((c for c in [header] + INPUT_C if c in schema_names), header)

        # Bound the per-batch RAM from the file's ACTUAL bytes/row: keeps peak
        # memory safe even for models whose numeric outputs were stored as wide
        # string columns. Numeric/narrow files leave safe_rows at the ceiling, so
        # _dec/_emit reduce to the previous values (behaviour unchanged there).
        safe_rows = _safe_decode_rows(pf)
        _dec = min(max(batch_size, dense_batch_rows), safe_rows)
        _emit = min(batch_size, safe_rows)

        if use_dense:
          for batch in pf.iter_batches(batch_size=_dec, row_groups=rg_list):
            if remaining <= 0:
              break
            table = pa.Table.from_batches([batch])
            mask = pc.is_in(table.column(parquet_col), wanted_arr)
            if pc.any(mask).as_py() is not True:
              continue
            filtered = table.filter(mask)
            if filtered.num_rows == 0:
              continue
            for start in range(0, filtered.num_rows, _emit):
              chunk = filtered.slice(start, _emit).to_pandas(split_blocks=True, self_destruct=True)
              if parquet_col != header:
                chunk = chunk.rename(columns={parquet_col: header})
              matched = set(chunk[header].astype(str).str.strip())
              remaining -= len(matched & wanted_set)
              wanted_set -= matched
              n_chunks_yielded += 1
              total_rows_yielded += len(chunk)
              if progress is not None:
                progress.update(
                  stage=f"yielding matches {ki + 1}/{len(keys)}",
                  files_done=ki + 1,
                  files_total=len(keys),
                  found_rows=total_rows_yielded,
                  emitted_rows=total_rows_yielded,
                  unresolved=remaining,
                )
              yield chunk
              del chunk
        else:
          for rg_idx in rg_list:
            if remaining <= 0:
              break
            key_col = pf.read_row_group(rg_idx, columns=[parquet_col]).column(parquet_col)
            has_match = pc.any(pc.is_in(key_col, wanted_arr)).as_py() is True
            del key_col
            if not has_match:
              continue
            # Read the whole row group when it fits the RAM budget (narrow/typed,
            # unchanged); otherwise decode it in safe-sized sub-batches so a wide
            # string row group never lands in memory all at once.
            if safe_rows >= pf.metadata.row_group(rg_idx).num_rows:
              group_tables = [pf.read_row_group(rg_idx)]
            else:
              group_tables = (
                pa.Table.from_batches([b])
                for b in pf.iter_batches(batch_size=_dec, row_groups=[rg_idx])
              )
            for table in group_tables:
              if remaining <= 0:
                break
              mask = pc.is_in(table.column(parquet_col), wanted_arr)
              if pc.any(mask).as_py() is not True:
                continue
              filtered = table.filter(mask)
              if filtered.num_rows == 0:
                continue
              for start in range(0, filtered.num_rows, _emit):
                chunk = filtered.slice(start, _emit).to_pandas(split_blocks=True, self_destruct=True)
                if parquet_col != header:
                  chunk = chunk.rename(columns={parquet_col: header})
                matched = set(chunk[header].astype(str).str.strip())
                remaining -= len(matched & wanted_set)
                wanted_set -= matched
                n_chunks_yielded += 1
                total_rows_yielded += len(chunk)
                if progress is not None:
                  progress.update(
                    stage=f"yielding matches {ki + 1}/{len(keys)}",
                    files_done=ki + 1,
                    files_total=len(keys),
                    found_rows=total_rows_yielded,
                    emitted_rows=total_rows_yielded,
                    unresolved=remaining,
                  )
                yield chunk
                del chunk
              del filtered

        logger.debug(
          f"[stream] file {ki + 1}/{len(keys)} done key={key.split('/')[-1]} "
          f"yielded={total_rows_yielded} remaining={remaining} rss={rss_mb():.0f}MB"
        )
        if progress is not None:
          progress.update(stage="advancing", files_done=ki + 1, files_total=len(keys), unresolved=remaining)
        del pf
      except Exception as e:
        raise RuntimeError(f"[stream] error reading {key}: {e}") from e
      finally:
        try:
          os.remove(local)
        except Exception:
          pass
  finally:
    # Stop pending/in-flight downloads before wiping tmpdir to avoid racing a
    # download thread writing into a directory being removed (early-exit / close).
    if executor is not None:
      executor.shutdown(wait=True, cancel_futures=True)
    prune = (
      f" pruned chunks={len(keys)}/{chunks_total} rowgroups={rgs_scanned}/{rgs_available}"
      if locations is not None
      else ""
    )
    logger.debug(
      f"[stream] finished: files={len(keys)} yielded={total_rows_yielded} "
      f"chunks={n_chunks_yielded} remaining={remaining} rss={rss_mb():.0f}MB{prune}"
    )
    cleanup_temp_dir(tmpdir)


def stream_parquet_filtered_ordered(
  store,
  bucket,
  prefix,
  wanted,
  header="input",
  batch_size=10000,
  progress=None,
  fetch=None,
  found=None,
):
  """Stream matching rows from MinIO in the same order as the wanted input list.

  Wraps stream_parquet_filtered and buffers resolved rows until they can be
  emitted in the original wanted order. Molecules not found in the store are
  emitted as None-filled placeholder rows so the output always has exactly
  len(wanted) rows.

  Args:
      store: MinioStore used to download chunk files.
      bucket: Source bucket.
      prefix: Key prefix under which chunk files are listed.
      wanted: Ordered list of molecule input strings.
      header: Column name identifying each molecule (default "input").
      batch_size: Maximum rows per yielded DataFrame.
      progress: Optional ReadProgress instance for live progress updates.
      fetch: Molecules to look up (default all of wanted); the rest are emitted blank without a lookup.
      found: Optional set, filled with every molecule found.

  Yields:
      DataFrames of rows aligned to the wanted order, with None rows for misses.
  """
  wanted_list = [str(v).strip() for v in wanted if str(v).strip()]
  if not wanted_list:
    return

  unresolved = set(wanted_list) if fetch is None else set(wanted_list) & {str(v).strip() for v in fetch}
  resolved = {}
  schema_cols = None
  next_idx = 0
  emitted = 0

  def missing_row(key):
    base = {header: key}
    if schema_cols:
      for col in schema_cols:
        if col != header:
          base[col] = None
    return base

  def make_frame(rows):
    if not rows:
      return pd.DataFrame(columns=schema_cols or [header])
    if schema_cols:
      return pd.DataFrame.from_records(rows, columns=schema_cols)
    return pd.DataFrame.from_records(rows)

  def flush_ready():
    nonlocal next_idx, emitted
    rows = []
    while next_idx < len(wanted_list):
      key = wanted_list[next_idx]
      row = resolved.get(key)
      if row is None:
        if key in unresolved:
          break
        rows.append(missing_row(key))
      else:
        rows.append(dict(row))
      next_idx += 1
      emitted += 1
      if len(rows) >= batch_size:
        yield make_frame(rows)
        rows = []
    if rows:
      yield make_frame(rows)

  source = stream_parquet_filtered(
    store,
    bucket,
    prefix,
    set(unresolved),
    header=header,
    batch_size=batch_size,
    progress=progress,
  ) if unresolved else iter(())
  try:
    for chunk in source:
      if chunk is None or chunk.empty:
        continue
      if schema_cols is None:
        schema_cols = list(chunk.columns)
      for row in chunk.to_dict("records"):
        key = str(row.get(header) or "").strip()
        if key and key not in resolved:
          resolved[key] = row
          unresolved.discard(key)
          if found is not None:
            found.add(key)
      for ready in flush_ready():
        yield ready
      if not unresolved:
        break
  finally:
    close = getattr(source, "close", None)
    if close is not None:
      close()

  unresolved.clear()
  if next_idx < len(wanted_list):
    tail = []
    for key in wanted_list[next_idx:]:
      row = resolved.get(key)
      tail.append(dict(row) if row is not None else missing_row(key))
      if len(tail) >= batch_size:
        yield make_frame(tail)
        tail = []
    if tail:
      yield make_frame(tail)
