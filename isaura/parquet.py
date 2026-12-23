import json
import os
import time

import pyarrow as pa
import pyarrow.compute as pc

from isaura.const import (
  DEFAULT_WRITE_BATCH_ROWS,
  MAX_ROWS, MAX_ROWS_PER_FILE,
  PARQUET_COMPRESSION, PARQUET_COMPRESSION_LEVEL,
  PARQUET_DATA_PAGE_SIZE, PARQUET_ROW_GROUP_SIZE,
  WIDE_OUTPUT_DIM_THRESHOLD,
  WIDE_PARQUET_DATA_PAGE_SIZE, WIDE_PARQUET_ROW_GROUP_SIZE,
  WIDE_PARQUET_USE_DICTIONARY, WIDE_PARQUET_WRITE_STATISTICS,
  WIDE_WRITE_BATCH_ROWS,
)
from isaura.logging import logger
from isaura.utils import get_files_glob, hive_prefix, list_chunks


def is_wide(output_dimension):
  """Return True if the output dimension meets the threshold for wide-table mode."""
  return output_dimension is not None and int(output_dimension) >= WIDE_OUTPUT_DIM_THRESHOLD


def chunk_row_limit(output_dimension):
  """Return the max rows per Parquet chunk file, using a lower limit for wide models."""
  return MAX_ROWS_PER_FILE if is_wide(output_dimension) else MAX_ROWS


def chunk_write_batch_rows(output_dimension):
  """Return the number of rows to write per batch, using a smaller batch for wide models."""
  return WIDE_WRITE_BATCH_ROWS if is_wide(output_dimension) else DEFAULT_WRITE_BATCH_ROWS


def parquet_writer_kwargs(output_dimension):
  """Return (constructor_kwargs, write_table_kwargs) for PyArrow ParquetWriter.

  Wide models (100+ output columns) use smaller row groups, disabled
  dictionary encoding, and no statistics to keep file sizes manageable.
  Narrow models use standard compression and row group settings.

  Args:
      output_dimension: Number of output columns, or None if unknown.

  Returns:
      Tuple of (ctor_kw dict, wt_kw dict) to pass to ParquetWriter.
  """
  wide = is_wide(output_dimension)
  ctor_kw = {
    "compression": PARQUET_COMPRESSION,
    "compression_level": PARQUET_COMPRESSION_LEVEL,
  }
  wt_kw = {}
  if wide:
    wt_kw["row_group_size"] = WIDE_PARQUET_ROW_GROUP_SIZE
    ctor_kw["use_dictionary"] = WIDE_PARQUET_USE_DICTIONARY
    ctor_kw["write_statistics"] = WIDE_PARQUET_WRITE_STATISTICS
    ctor_kw["write_batch_size"] = WIDE_PARQUET_DATA_PAGE_SIZE
  else:
    wt_kw["row_group_size"] = PARQUET_ROW_GROUP_SIZE
    ctor_kw["write_batch_size"] = PARQUET_DATA_PAGE_SIZE
  return ctor_kw, wt_kw


def list_parquet_keys(store, bucket, base):
  """List all Parquet chunk keys for a model and return them as s3:// URIs.

  Falls back to a glob URI if the boto3 listing fails.

  Args:
      store: MinioStore used for listing.
      bucket: Source bucket.
      base: Model tranches prefix (e.g. "eos1234/v1/tranches").

  Returns:
      List of s3:// URIs, or a glob URI string if listing fails.
  """
  prefix = hive_prefix(base) + "/"
  t0 = time.perf_counter()
  try:
    uris = [f"s3://{bucket}/{k}" for k, _ in list_chunks(store, bucket, base)]
    dt = time.perf_counter() - t0
    logger.debug(f"[list_parquet_keys] listed {len(uris)} files in {dt:.3f}s bucket={bucket} prefix={prefix}")
    return uris or get_files_glob(bucket, base)
  except Exception as e:
    logger.warning(f"[list_parquet_keys] boto3 listing failed ({e}), falling back to glob")
    return get_files_glob(bucket, base)


# --- Column dtype handling (run_columns.csv -> parquet types) -----------------
# Declared run_columns type -> arrow type. float->float32, integer->int32 keep
# files compact; numeric outputs stored as text are the source of the bloat/OOM.
_DECLARED_ARROW_TYPES = {
  "float": pa.float32(),
  "integer": pa.int32(),
  "int": pa.int32(),
  "string": pa.string(),
  "text": pa.string(),
}
# Columns isaura adds itself (not in run_columns); always stored as string.
PREFIX_STRING_COLS = ("key", "input", "smiles")


def arrow_type_for(declared_type):
  """Map a run_columns declared type (e.g. 'float') to an arrow type, or None if unknown."""
  return _DECLARED_ARROW_TYPES.get((declared_type or "").strip().lower())


def resolve_column_types(run_columns, schema_cols):
  """Build {column_name: arrow type} for a model's stored schema.

  Prefix columns (key/input/smiles) are always string; output columns take their
  declared type from run_columns (float->float32, integer->int32, string->string).
  A column absent from run_columns (and not a prefix) defaults to string. Returns
  {} when run_columns is falsy so callers fall back to inference.
  """
  if not run_columns:
    return {}
  types = {}
  for col in schema_cols:
    if col in PREFIX_STRING_COLS:
      types[col] = pa.string()
      continue
    at = arrow_type_for(run_columns.get(col))
    types[col] = at if at is not None else pa.string()
  return types


def validate_columns(run_columns, schema_cols):
  """Check the stored schema's output columns exactly match run_columns (by name).

  schema_cols includes isaura's prefix (key + input/smiles); the rest must equal the
  run_columns declaration, order-independent. Returns (ok, message); the caller
  decides whether to hard-fail. (ok, "") when run_columns is unavailable.
  """
  if not run_columns:
    return True, ""
  output_cols = [c for c in schema_cols if c not in PREFIX_STRING_COLS]
  declared, actual = set(run_columns), set(output_cols)
  if declared == actual:
    return True, ""
  missing, extra = declared - actual, actual - declared
  msg = (
    f"column contract mismatch vs run_columns.csv: {len(actual)} output cols present "
    f"vs {len(declared)} declared; missing={sorted(missing)[:5]} extra={sorted(extra)[:5]}"
  )
  return False, msg


def _stringify(v):
  """Coerce a scalar to str for a string column (None/NaN -> None, collections -> JSON)."""
  if v is None or (isinstance(v, float) and v != v):
    return None
  if isinstance(v, bytes):
    return v.decode("utf-8", errors="replace")
  if isinstance(v, (list, dict)):
    return json.dumps(v, ensure_ascii=False)
  if isinstance(v, (tuple, set)):
    return json.dumps(list(v), ensure_ascii=False)
  return v if isinstance(v, str) else str(v)


def build_typed_array(values, target_type):
  """Build an arrow array of target_type from python values, hard-failing on bad data.

  String targets stringify (collections->JSON). Numeric targets treat blanks/NaN as
  null and then do a SAFE cast that RAISES on a value that cannot be represented (a
  non-numeric in a float/int column, or an integer outside the target's range) — we
  never silently coerce bad values to null.
  """
  if target_type is None or pa.types.is_string(target_type):
    return pa.array([_stringify(v) for v in values], type=pa.string())
  norm = []
  for v in values:
    if v is None or (isinstance(v, float) and v != v) or (isinstance(v, str) and v.strip() == ""):
      norm.append(None)
    else:
      norm.append(v)
  try:
    arr = pa.array(norm)
    if pa.types.is_integer(target_type) and pa.types.is_string(arr.type):
      # "535.0" (ints printed by a float column) -> "535"; truly fractional text still fails
      arr = pc.replace_substring_regex(pc.utf8_trim_whitespace(arr), r"^([+-]?\d+)\.0*$", r"\1")
    return arr.cast(target_type)  # safe cast: raises on overflow/parse failure
  except (pa.ArrowInvalid, pa.ArrowNotImplementedError, pa.ArrowTypeError) as e:
    raise ValueError(f"failed to cast column to {target_type}: {e}") from e


def build_typed_column(series, target_type):
  """build_typed_array for a pandas Series: numpy number/bool columns are cast as a whole column
  (same safe cast, NaN -> null); anything else (text, mixed, nullable dtypes) goes value by value."""
  fast = series.dtype.kind in "biu" or series.dtype.name in ("float32", "float64")
  if fast and target_type is not None and not pa.types.is_string(target_type):
    try:
      return pa.Array.from_pandas(series).cast(target_type)
    except (pa.ArrowInvalid, pa.ArrowNotImplementedError, pa.ArrowTypeError) as e:
      raise ValueError(f"failed to cast column to {target_type}: {e}") from e
  return build_typed_array(series.tolist(), target_type)


def env_flag(name):
  """True when env var `name` is set to 1/true/yes (read at call time)."""
  return os.getenv(name, "").strip().lower() in ("1", "true", "yes")


_INFER_HINT = "set ISAURA_ALLOW_INFERRED_TYPES=1 to store inferred types instead (they may differ between batches)"


def resolve_write_types(model_id, schema_cols):
  """Resolve {column_name: arrow type} for a write, enforcing the run_columns contract.

  Raises RuntimeError on a column mismatch (unless ISAURA_SKIP_COLUMN_CHECK), and (C7) when
  run_columns.csv cannot be fetched or declares an unknown type (unless ISAURA_ALLOW_INFERRED_TYPES).
  """
  from isaura.metadata import fetch_run_columns  # local import avoids any import-cycle risk

  allow_inferred = env_flag("ISAURA_ALLOW_INFERRED_TYPES")
  run_columns = fetch_run_columns(model_id)
  if not run_columns:
    if not allow_inferred:
      raise RuntimeError(
        f"[dtype] {model_id}: run_columns.csv could not be fetched from GitHub, so the output types "
        f"are unknown; retry later, or {_INFER_HINT}"
      )
    logger.warning(
      f"[dtype] {model_id}: run_columns.csv unavailable — storing INFERRED types (ISAURA_ALLOW_INFERRED_TYPES set)"
    )
    return {}
  ok, msg = validate_columns(run_columns, schema_cols)
  if not ok:
    if env_flag("ISAURA_SKIP_COLUMN_CHECK"):
      logger.warning(f"[dtype] {model_id}: {msg} — proceeding (ISAURA_SKIP_COLUMN_CHECK set)")
    else:
      raise RuntimeError(f"[dtype] {model_id}: {msg}")
  unknown = {c: t for c, t in run_columns.items() if c in schema_cols and arrow_type_for(t) is None}
  if unknown:
    found = ", ".join(f"{c}={t!r}" for c, t in list(unknown.items())[:5])
    if not allow_inferred:
      raise RuntimeError(
        f"[dtype] {model_id}: run_columns.csv declares types isaura does not know ({found}); "
        f"known types are {sorted(_DECLARED_ARROW_TYPES)}. Fix run_columns.csv, or {_INFER_HINT}"
      )
    logger.warning(f"[dtype] {model_id}: unknown declared types ({found}) stored as string (ISAURA_ALLOW_INFERRED_TYPES set)")
  types = resolve_column_types(run_columns, schema_cols)
  n_typed = sum(1 for t in types.values() if not pa.types.is_string(t))
  logger.debug(f"[dtype] {model_id}: applied run_columns types ({n_typed} numeric columns)")
  return types


# Lossless targets when healing numeric-as-text on copy (never downcast stored data).
_COPY_HEAL_TYPES = {"float": pa.float64(), "integer": pa.int64(), "int": pa.int64()}


def _declared_for_copy(model_id, output_cols):
  """Declared run_columns type per stored output column; name drift is a warning, not fatal.

  Stored names win (models keep their ingestion-time names). When names differ but the
  count matches and every declared type is the same, that type applies to all columns.
  """
  from isaura.metadata import fetch_run_columns  # local import avoids any import-cycle risk

  run_columns = fetch_run_columns(model_id)
  if not run_columns:
    logger.warning(f"[dtype] {model_id}: run_columns.csv unavailable — text columns stay text")
    return {}
  if set(output_cols) == set(run_columns):
    return run_columns
  kinds = set(run_columns.values())
  if len(run_columns) == len(output_cols) and len(kinds) == 1:
    logger.info(f"[dtype] {model_id}: stored names differ from run_columns; all declared {next(iter(kinds))!r}")
    return {c: next(iter(kinds)) for c in output_cols}
  _, msg = validate_columns(run_columns, ["key", "input", *output_cols])
  logger.warning(f"[dtype] {model_id}: {msg} — copying as stored, text columns stay text")
  return {}


def resolve_copy_types(model_id, df, source_schema=None):
  """{column: arrow type} for copying already-stored rows (pull/copy) faithfully.

  Numeric/bool columns keep their source type exactly (float32 stays float32, float64 is
  never downcast). Only text columns that run_columns declares numeric are healed, losslessly
  (float->float64, integer->int64). The run_columns contract is never enforced on a copy.
  C8: types come from the stored Parquet schema when given (pandas turns int32 with nulls into float64).
  """
  src = pa.Schema.from_pandas(df.iloc[:0], preserve_index=False)
  stored = set(source_schema.names) if source_schema is not None else set()
  types, text = {}, []
  for col in df.columns:
    t = (source_schema if col in stored else src).field(col).type
    if col in PREFIX_STRING_COLS:
      types[col] = pa.string()
    elif pa.types.is_floating(t) or pa.types.is_integer(t) or pa.types.is_boolean(t):
      types[col] = t
    else:
      text.append(col)
  if text:
    declared = _declared_for_copy(model_id, [c for c in df.columns if c not in PREFIX_STRING_COLS])
    for col in text:
      types[col] = _COPY_HEAL_TYPES.get((declared.get(col) or "").strip().lower(), pa.string())
  n_kept = sum(1 for c in df.columns if c not in text and c not in PREFIX_STRING_COLS)
  logger.debug(f"[dtype] {model_id}: copy types — {n_kept} numeric kept as stored, {len(text)} text columns resolved")
  return types
