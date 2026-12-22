"""Moving data between buckets and servers: copy, pull, push."""

import gc
import json
import os
import pandas as pd
import shutil
import time
import uuid
from concurrent.futures import as_completed, ThreadPoolExecutor
from isaura.const import (
  ACCESS_FILE, BLOOM_FILENAME, CATALOG_FILE, DEFAULT_BUCKET_NAME as PUB,
  DEFAULT_PRIVATE_BUCKET_NAME as PRI, INDEX_FILE,
  INPUT_C as _INPUT_C, PUSH_WORKERS,
)
from isaura.errors import IsauraError
from isaura.logging import console, logger
from isaura.metadata import fetch_schema_from_github
from isaura.nns import nns_enabled, post_apprx
from isaura.parquet import chunk_row_limit
from isaura.utils import (
  bind_temp_dirs, get_acc_key, get_base, get_coll, get_pref, list_chunks, make_temp, release_temp_dirs,
  rss_mb,
)
from isaura.storage import bucket_access, cloud_credentials, DuckDBMinio, MinioStore
from isaura.index import (
  BloomIndex, build_location_index, read_catalog, read_complete_keys, resolve_output_dimension,
  stored_schema, upload_catalog_json,
)
from isaura.write import _SinkWriter
from isaura.read import _reader_creds, IsauraReader
import contextlib


class _BaseTransfer:
  """Base class for the transfer operations (copy, push, pull, persist).

  Sets up the shared infrastructure each operation needs: a MinioStore, a
  DuckDB connection and two temporary directories (one for general use, one for the SinkWriter). Implements
  context-manager protocol so resources are cleaned up with `with` blocks.

  Subclasses in manage.py implement specific operations by calling the
  helper methods here (_pull_batched, _copy, etc.).

  Args:
      model_id: Ersilia model identifier (e.g. "eos1234").
      model_version: Model version string.
      bucket: MinIO bucket to operate on.
  """

  def __init__(self, model_id, model_version, bucket):
    self.model_id = model_id
    self.model_version = model_version
    self.bucket = bucket
    self.base = get_base(model_id, model_version)
    self.collection = get_coll(self.model_id, self.model_version)
    self.store = MinioStore()
    self.store.require_bucket(self.bucket)
    self.tmpdir = make_temp("isaura_xfer_")
    self.tmpdir_sinkw = make_temp("isaura_sinkw_")
    bind_temp_dirs(self, self.tmpdir, self.tmpdir_sinkw)
    self.duck = DuckDBMinio(endpoint=self.store.endpoint, access=self.store.access, secret=self.store.secret)
    self._output_dimension = None

  def close(self):
    """Release temporary directories created during construction."""
    release_temp_dirs(self)

  def __enter__(self):
    return self

  def __exit__(self, et, ev, tb):
    self.close()

  def _get_output_dimension(self):
    """Output columns of this model (catalog.json, else GitHub, else a stored chunk), cached."""
    if self._output_dimension is None:
      self._output_dimension = resolve_output_dimension(
        self.store, self.bucket, self.base, self.tmpdir, lambda: fetch_schema_from_github(self.model_id)
      )
    return self._output_dimension

  def _chunk_row_limit(self):
    """Return the max rows per chunk file, adjusted for output width."""
    return chunk_row_limit(self._get_output_dimension())

  def _download_if_exists(self, key, local):
    """Download key to local path. Raises IsauraError if the download fails."""
    try:
      self.store.download_file(self.bucket, key, local)
      return True
    except Exception as e:
      raise IsauraError(
        f"Could not read {self.bucket}/{key}: check the model id, version and project name ({e})"
      ) from e

  def _load_metadata(self):
    """Download and parse the access metadata file for this model.

    Returns:
        Tuple of (local_path, metadata_dict), or None on failure.
    """
    local = os.path.join(self.tmpdir, ACCESS_FILE)
    acc = get_acc_key(self.base)
    try:
      if self._download_if_exists(acc, local):
        with open(local, "r", encoding="utf-8") as f:
          return (local, json.load(f))
    except Exception as e:
      logger.error(f"{e}. Possible causes -> 1. No project 2. Incorrect model id or version")

  def _pull_batched(self, chunks, source_schema=None):
    """Write an iterable of DataFrames to the local bucket and register with the NNS service.

    Args:
        chunks: Iterable of DataFrames, each with an "input" column.
        source_schema: Arrow schema of the source chunks, so column types are kept (C8).

    Returns:
        Tuple of (molecules_added_this_run, 0).
    """
    t0 = time.time()
    wt = _SinkWriter(
      self.store,
      self.bucket,
      self.model_id,
      self.model_version,
      self.tmpdir,
      max_rows=self._chunk_row_limit(),
      output_dimension=self._get_output_dimension(),
      source_schema=source_schema,
    )
    access = bucket_access(self.store, self.bucket, self.tmpdir)  # fail before writing anything
    tp = 0
    apprx_inputs = []
    schema_cols = None
    mol_col = None
    added_inputs = []
    for chunk in chunks:
      if chunk is None or chunk.empty:
        continue
      if schema_cols is None:
        schema_cols = list(chunk.columns)
        mol_col = next((c for c in _INPUT_C if c in chunk.columns), schema_cols[0])
      added = wt.add_rows(chunk)
      tp += added
      if added:
        added_inputs.extend(wt.last_added_inputs)
        if nns_enabled():  # S9: otherwise keep no copy of every molecule
          apprx_inputs.extend(chunk[mol_col].astype(str).tolist())
    # C11: tag pulled molecules with the local bucket's access so they can be persisted later.
    records = [{"input": i, "access": access} for i in added_inputs]
    with console.status("Storing to local MinIO...", spinner="dots"):
      wt.finalize(access_records=records)
    if apprx_inputs:
      try:
        post_apprx(pd.DataFrame({"input": apprx_inputs}), self.collection)
      except Exception as e:
        logger.warning(f"[pull] post_apprx failed: {e}")
    logger.debug(
      f"[pull] done added={tp} chunk_limit={self._chunk_row_limit()} output_dim={self._get_output_dimension()} elapsed={time.time() - t0:.1f}s rss={rss_mb():.0f}MB"
    )
    return (tp, 0)

  def _copy(self, meta_list, read_rows):
    """Route rows from the source bucket to the public and/or private buckets based on access metadata.

    Reads all rows for the wanted inputs, splits them by access level ("private" →
    isaura-private, "public" → isaura-public; any other tag raises), and writes each subset via
    a _SinkWriter. Also registers all copied inputs with the NNS service.

    Args:
        meta_list: List of dicts with "input" and "access" keys defining routing.
        read_rows: Callable(wanted) yielding DataFrames of the stored rows, any order.

    Returns:
        Tuple of (rows_written_to_private, rows_written_to_public).
    """
    t0 = time.time()
    route = {}
    bad = []
    for d in meta_list:
      inp = (d.get("input") or "").strip()
      if not inp:
        continue
      acc = str(d.get("access") or "").strip().lower()
      if acc not in ("public", "private"):  # P3: fail closed, never default to public
        bad.append((inp, d.get("access")))
        continue
      route[inp] = "priv" if acc == "private" else "pub"
    if bad:
      raise ValueError(
        f"[copy] {len(bad)} molecule(s) have an access tag other than 'public'/'private' "
        f"(e.g. {bad[0][0]!r}: {bad[0][1]!r}); fix access.json before persisting"
      )
    all_wanted = list(route.keys())
    logger.info(f"[copy] inputs={len(all_wanted)} rss={rss_mb():.0f}MB")
    has_priv = any((v == "priv" for v in route.values()))
    has_pub = any((v == "pub" for v in route.values()))
    schema = stored_schema(self.store, self.bucket, self.base)
    w_priv = (
      _SinkWriter(
        self.store,
        PRI,
        self.model_id,
        self.model_version,
        self.tmpdir_sinkw,
        max_rows=self._chunk_row_limit(),
        output_dimension=self._get_output_dimension(),
        source_schema=schema,
      )
      if has_priv
      else None
    )
    w_pub = (
      _SinkWriter(
        self.store,
        PUB,
        self.model_id,
        self.model_version,
        self.tmpdir_sinkw,
        max_rows=self._chunk_row_limit(),
        output_dimension=self._get_output_dimension(),
        source_schema=schema,
      )
      if has_pub
      else None
    )
    tp, tu, n_batches = (0, 0, 0)
    for df in read_rows(all_wanted):
      if df is None or df.empty:
        continue
      n_batches += 1
      inputs = df["input"].astype(str).str.strip()
      routes = inputs.map(route.get)
      priv_mask = routes == "priv"
      pub_mask = routes == "pub"
      if w_priv and priv_mask.any():
        tp += w_priv.add_rows(df.loc[priv_mask])
      if w_pub and pub_mask.any():
        tu += w_pub.add_rows(df.loc[pub_mask])
      del df
      if n_batches % 20 == 0:
        gc.collect()
        logger.debug(
          f"[copy] batch={n_batches} priv={tp} pub={tu} elapsed={time.time() - t0:.1f}s rss={rss_mb():.0f}MB"
        )
    # Each bucket gets only the access tags of the molecules routed to it.
    tags = {"priv": [], "pub": []}
    for inp, r in route.items():
      tags[r].append({"input": inp, "access": "private" if r == "priv" else "public"})
    if w_priv:
      w_priv.finalize(access_records=tags["priv"])
    if w_pub:
      w_pub.finalize(access_records=tags["pub"])
    total = tp + tu
    if total > 0 and nns_enabled():
      try:
        apprx_df = pd.DataFrame({"input": all_wanted[:total]})
        post_apprx(apprx_df, self.collection)
        del apprx_df
      except Exception as e:
        logger.warning(f"[copy] post_apprx failed: {e}")
    del route
    gc.collect()
    elapsed = time.time() - t0
    rate = total / elapsed if elapsed > 0 else 0
    logger.debug(
      f"[copy] done priv={tp} pub={tu} total={total} elapsed={elapsed:.1f}s rate={rate:.0f}/s rss={rss_mb():.0f}MB"
    )
    return (tp, tu)


class IsauraCopy(_BaseTransfer):
  """Copies a model's data from a staging bucket to the public and/or private buckets.

  Routing is determined by the access metadata: each input is sent to
  isaura-public or isaura-private based on its "access" field.
  """

  def copy(self):
    """Run the copy operation. Loads access metadata and routes rows to the right buckets."""
    logger.debug(f"[copy] starting model={self.model_id} v={self.model_version} bucket={self.bucket}")
    _, meta = self._load_metadata()
    return self._copy(meta, self._read_rows)

  def _read_rows(self, wanted):
    """Stored rows for `wanted`, any order: the reader's engine (wide index, stream or DuckDB; S1)."""
    with IsauraReader(self.model_id, self.model_version, None, False, bucket=self.bucket) as r:
      yield from r.read_batched(df=pd.DataFrame({"input": wanted}), ordered=False)


class IsauraPull(_BaseTransfer):
  """Downloads precalculated outputs from the cloud MinIO and stores them locally.

  Uses IsauraReader pointed at the cloud endpoint to retrieve the data for
  the requested inputs, then writes them to the local MinIO via _pull_batched.
  """

  def __init__(self, model_id, model_version, bucket, input_csv):
    super().__init__(model_id, model_version, bucket)
    self.model_id = model_id
    self.model_version = model_version
    self.bucket = bucket
    self.input_csv = input_csv

  def pull(self):
    """Read outputs from cloud MinIO for the given inputs and store them locally."""
    t0 = time.time()
    input_name = os.path.basename(self.input_csv) if self.input_csv else ""
    console.print(f"Pulling [bold]{self.model_id}[/bold] ({self.model_version}) from [bold]{self.bucket}[/bold]")
    with IsauraReader(
      model_id=self.model_id,
      model_version=self.model_version,
      input_csv=self.input_csv,
      approximate=False,
      bucket=self.bucket,
      **_reader_creds(cloud_credentials(self.bucket)),
    ) as r:
      if r.output_dimension is not None:
        self._output_dimension = r.output_dimension  # C6: keep the cloud model's layout locally
      with console.status("Loading inputs...", spinner="dots"):
        wanted, _ = r._wanted()
      console.print(f"[green]✓[/green] {len(wanted):,} inputs loaded from {input_name}")
      with console.status("Checking cloud index...", spinner="dots"):
        _, _, _, unstored = r._prepare_read(missing_note="they are skipped")  # C4: skip, do not exit
      stored = set(wanted) - unstored
      console.print(f"[green]✓[/green] {len(stored):,} of {len(set(wanted)):,} found in cloud index")
      fetch_t0 = time.time()
      added, _ = self._pull_batched(r.read_batched(ordered=False), stored_schema(r.store, r.bucket, r.base))
      already = len(stored) - added  # C11: count this run's molecules, not the local total
      already_str = f", {already:,} already local" if already > 0 else ""
      console.print(f"[green]✓[/green] {added:,} molecules added locally{already_str} ({time.time() - fetch_t0:.1f}s)")
    console.print(f"[green]✓[/green] [bold]{self.model_id}/{self.model_version}[/bold] pulled [bold]{added:,}[/bold] new molecules from [bold]{self.bucket}[/bold] in {time.time() - t0:.1f}s")
    return added


class IsauraPush:
  """Uploads a model's local Parquet data to the cloud MinIO in parallel.

  Uploads all chunk files from both the public and private local buckets to
  their cloud counterparts (isaura-public and isaura-private). Bloom filter
  and index files are merged rather than blindly overwritten, so cloud entries
  already present are preserved.
  """

  def __init__(self, model_id, model_version, bucket):
    self.model_id = model_id
    self.model_version = model_version
    self.bucket = bucket

  def _bucket_exists(self, store, bucket):
    """Return True if the given bucket exists and is accessible."""
    try:
      store.client.head_bucket(Bucket=bucket)
      return True
    except Exception:
      return False

  def _relay_file(self, local_store, src_bucket, cloud_store, dst_bucket, key, tmpdir):
    """Download a file from local MinIO and upload it to cloud MinIO.

    Returns:
        Tuple of (key, None) on success, or (None, error_string) on failure.
    """
    local = os.path.join(tmpdir, uuid.uuid4().hex)
    try:
      local_store.download_file(src_bucket, key, local)
      cloud_store.upload_file(local, dst_bucket, key)
      return (key, None)
    except Exception as e:
      return (None, f"[push] failed {key}: {e}")
    finally:
      with contextlib.suppress(Exception):
        os.remove(local)

  def _merge_bloom_index(self, local_store, src_bucket, cloud_store, dst_bucket, tmpdir):
    """Load cloud bloom+index, merge local entries in, persist back to cloud. Returns (entries, chunks)."""
    base = get_base(self.model_id, self.model_version)
    # New-style wide models have index.sqlite; use its keys + load_index=False (skip the
    # legacy cloud index.json download). Keys come back as None when there is no index.sqlite.
    local_keys, rebuilt = read_complete_keys(local_store, src_bucket, base, tmpdir)
    if local_keys is not None:
      cloud_bi = BloomIndex(cloud_store, dst_bucket, base, os.path.join(tmpdir, "cloud"), load_index=False)
      for k in local_keys:
        cloud_bi.sbf.add(k)
      cloud_bi._added = 1
      cloud_bi.persist()
      merged_entries = len(cloud_bi.sbf)
      if rebuilt is not None:
        # The relayed index.sqlite covered only the last local write; replace it with the complete one.
        build_location_index(rebuilt, cloud_store, dst_bucket, base, replace=True)
        rebuilt.close()
    else:
      # Legacy/narrow: merge the JSON index + bloom.
      cloud_bi = BloomIndex(cloud_store, dst_bucket, base, os.path.join(tmpdir, "cloud"))
      local_bi = BloomIndex(local_store, src_bucket, base, os.path.join(tmpdir, "local"))
      if local_bi.index:
        for k, v in local_bi.index.items():
          if cloud_bi.index is not None and k not in cloud_bi.index:
            cloud_bi.index[k] = v
        for k in local_bi.index:
          cloud_bi.sbf.add(k)
      cloud_bi._added = 1
      cloud_bi.persist()
      merged_entries = len(cloud_bi.index or {})
    # count cloud chunks from listing
    cloud_chunks = len(list_chunks(cloud_store, dst_bucket, base))
    logger.debug(f"[push] merged bloom+index: entries={merged_entries} chunks={cloud_chunks}")
    return (merged_entries, cloud_chunks)

  def push(self):
    """Upload all local Parquet chunks to cloud MinIO and merge the Bloom filter and index."""
    local_store = MinioStore()
    prefix = get_pref(self.model_id, self.model_version) + "/"
    skip_suffixes = (BLOOM_FILENAME, INDEX_FILE, CATALOG_FILE)
    has_data = False
    for access, src_bucket in [("public", PUB), ("private", PRI)]:
      if not self._bucket_exists(local_store, src_bucket):
        logger.warning(f"[push] local bucket {src_bucket} does not exist. Skipping {access}.")
        continue
      keys = [
        obj["Key"] for obj in local_store.list_keys(src_bucket, prefix)
        if not obj["Key"].endswith(skip_suffixes)
      ]
      if not keys:
        logger.debug(f"[push] no data for {self.model_id} in {src_bucket}. Skipping {access}.")
        continue
      has_data = True
      dst_bucket = f"isaura-{access}"
      cloud_store = MinioStore(**cloud_credentials(dst_bucket))
      cloud_store.ensure_bucket(dst_bucket)
      tmpdir = make_temp("isaura_push_")
      logger.debug(
        f"[push] uploading {len(keys)} objects for {self.model_id}/{self.model_version} "
        f"({access}) to cloud"
      )
      try:
        done, errors = 0, []
        with logger.console.status(
          f"Pushing {len(keys)} objects to cloud ({access})...", spinner="dots"
        ):
          with ThreadPoolExecutor(max_workers=PUSH_WORKERS) as pool:
            futs = [
              pool.submit(self._relay_file, local_store, src_bucket, cloud_store, dst_bucket, k, tmpdir)
              for k in keys
            ]
            for fut in as_completed(futs):
              key, err = fut.result()
              if key is not None:
                done += 1
              if err is not None:
                errors.append(err)
        for err in errors:
          logger.warning(err)
        logger.debug(f"[push] {access} done: {done}/{len(keys)} objects uploaded to cloud")
        if errors:
          # Do not merge the bloom filter / catalog: the cloud would then list molecules
          # whose data never arrived. Re-running push uploads every object again.
          raise IsauraError(
            f"{len(errors)}/{len(keys)} objects failed to upload for "
            f"{self.model_id}/{self.model_version} ({access}). Push aborted."
          )
        with logger.console.status("Merging bloom filter and index...", spinner="dots"):
          merged_entries, cloud_chunks = self._merge_bloom_index(
            local_store, src_bucket, cloud_store, dst_bucket, tmpdir
          )
        base = get_base(self.model_id, self.model_version)
        dim = (read_catalog(local_store, src_bucket, base, tmpdir) or {}).get("output_dimension")
        upload_catalog_json(cloud_store, dst_bucket, base, merged_entries, cloud_chunks, tmpdir, dim)
      finally:
        with contextlib.suppress(Exception):
          shutil.rmtree(tmpdir)
    if not has_data:
      raise IsauraError(
        f"No local data for {self.model_id}/{self.model_version} in isaura-public or isaura-private: nothing to push."
      )
    console.print(f"[green]✓[/green] [bold]{self.model_id}/{self.model_version}[/bold] pushed to cloud")
