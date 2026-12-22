import time

import numpy as np
import pandas as pd

from isaura.logging import logger
from isaura.utils import cpu_cnt, mem_gb_lim, rss_mb


def query(conn, header, wanted, file_glob, columns="*", tmpdir="/tmp", preserve_order=False):
  """Run a batched DuckDB query and return all results as a single DataFrame.

  Convenience wrapper around query_batched that concatenates all batches.

  Args:
      conn: DuckDB connection pre-configured with S3 credentials.
      header: Column name to filter on (e.g. "input").
      wanted: List of values to look up.
      file_glob: S3 URI glob or list of S3 URIs pointing to Parquet files.
      columns: SQL column expression (default "*" for all columns).
      tmpdir: Directory for DuckDB to spill temporary data to disk.
      preserve_order: If True, results are returned in the same order as wanted.

  Returns:
      DataFrame of all matching rows, or an empty DataFrame if none found.
  """
  chunks = list(
    query_batched(conn, header, wanted, file_glob, columns=columns, tmpdir=tmpdir, preserve_order=preserve_order)
  )
  if not chunks:
    return pd.DataFrame()
  return pd.concat(chunks, ignore_index=True)


def _configure_conn(conn, tmpdir):
  """Set DuckDB memory limit, temp directory, and thread count based on available resources."""
  mem_lim = mem_gb_lim()
  threads = cpu_cnt(ratio=0.8)
  try:
    conn.execute(f"SET memory_limit='{mem_lim}GB'")
    conn.execute(f"SET temp_directory='{tmpdir}'")
    conn.execute("PRAGMA enable_object_cache")
    conn.execute(f"SET threads TO {threads}")
  except Exception:
    pass
  return mem_lim, threads


def _arrow_reader(conn, sql, batch_size):
  """Stream a query as Arrow batches via the relation API, which works on duckdb 1.x and 2.x
  (2.x dropped conn.execute(...).fetch_record_batch). Prefers the newer to_arrow_reader."""
  rel = conn.sql(sql)
  make = getattr(rel, "to_arrow_reader", None) or rel.fetch_arrow_reader
  return make(batch_size)


def _release(conn, reader, view):
  """Close the reader (duckdb 2 keeps the connection busy until then), then drop the view.
  Never raises, so cleanup can't mask the error that got us here."""
  if reader is not None:
    try:
      reader.close()
    except Exception as e:
      logger.warning(f"[query] closing reader failed: {type(e).__name__}: {e}")
  try:
    conn.unregister(view)
  except Exception as e:
    logger.warning(f"[query] unregister {view} failed: {type(e).__name__}: {e}")


def _src_expr(file_glob):
  """Build a DuckDB read_parquet() SQL expression from a glob string or list of URIs."""
  if isinstance(file_glob, list):
    escaped = ", ".join(f"'{u}'" for u in file_glob)
    return f"read_parquet([{escaped}])", f"{len(file_glob)} files"
  return f"read_parquet('{file_glob}')", f"glob={file_glob}"


def query_batched(
  conn, header, wanted, file_glob,
  batch_size=10000, columns="*", tmpdir="/tmp", preserve_order=False,
):
  """Query Parquet files on S3 via DuckDB and yield results as DataFrames in batches.

  Registers the wanted list as a temporary DuckDB table and runs a single SQL
  query with an IN filter. Memory limit and thread count are set automatically
  based on available system resources.

  Args:
      conn: DuckDB connection pre-configured with S3 credentials.
      header: Column name to filter on (e.g. "input").
      wanted: List of values to look up.
      file_glob: S3 URI glob or list of S3 URIs pointing to Parquet files.
      batch_size: Number of rows per yielded DataFrame.
      columns: SQL column expression (default "*" for all columns).
      tmpdir: Directory for DuckDB to spill temporary data to disk.
      preserve_order: If True, results are returned in the same order as wanted.

  Yields:
      DataFrames of matching rows in batch_size chunks.
  """
  if not wanted:
    return

  mem_lim, threads = _configure_conn(conn, tmpdir)
  wanted_list = list(wanted)
  src, src_desc = _src_expr(file_glob)

  logger.debug(
    f"[query_batched] inputs={len(wanted_list)} "
    f"batch_size={batch_size} mem={mem_lim}GB threads={threads} src={src_desc}"
  )

  if preserve_order:
    sql = f"""
      WITH p AS (
        SELECT {columns} FROM {src}
        WHERE {header} IN (SELECT {header} FROM __wanted_inputs)
      )
      SELECT p.* FROM p
      JOIN __wanted_inputs w ON p.{header} = w.{header}
      ORDER BY w.__o
    """
    wdf = pd.DataFrame({
      header: wanted_list,
      "__o": np.arange(len(wanted_list), dtype=np.int64),
    })
  else:
    sql = f"""
      SELECT {columns} FROM {src}
      WHERE {header} IN (SELECT {header} FROM __wanted_inputs)
    """
    wdf = pd.DataFrame({header: wanted_list})

  conn.register("__wanted_inputs", wdf)
  total_rows = 0
  n_batches = 0
  t0 = time.perf_counter()

  reader = None
  try:
    reader = _arrow_reader(conn, sql, batch_size)
    for batch in reader:
      n_batches += 1
      df = batch.to_pandas(split_blocks=True, self_destruct=True)
      total_rows += len(df)
      logger.debug(f"[query_batched] batch#{n_batches} rows={len(df)} total={total_rows} rss={rss_mb():.0f}MB")
      yield df
  finally:
    _release(conn, reader, "__wanted_inputs")

  dt = time.perf_counter() - t0
  logger.debug(f"[query_batched] done rows={total_rows} batches={n_batches} elapsed={dt:.2f}s rss={rss_mb():.0f}MB")

