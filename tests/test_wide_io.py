import gc
import os
import pandas as pd
import pytest

pq = pytest.importorskip("pyarrow.parquet")
pa = pytest.importorskip("pyarrow")

from isaura.index import LocationSink, build_location_index
from isaura.write import ChunkState
from isaura.transfer import _BaseTransfer
from isaura.const import MAX_ROWS, MAX_ROWS_PER_FILE
from isaura.parquet import chunk_row_limit
from isaura.write import IsauraWriter
from isaura.read import IsauraReader
from isaura.stream import stream_parquet_filtered


class LocalStore:
  def __init__(self, root):
    self.root = root

  def _path(self, bucket, key):
    return os.path.join(self.root, bucket, key)

  def upload_file(self, local, bucket, key, extra_args=None):
    target = self._path(bucket, key)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    with open(local, "rb") as src, open(target, "wb") as dst:
      dst.write(src.read())

  def download_file(self, bucket, key, local):
    source = self._path(bucket, key)
    os.makedirs(os.path.dirname(local), exist_ok=True)
    with open(source, "rb") as src, open(local, "wb") as dst:
      dst.write(src.read())

  def list_keys(self, bucket, prefix):
    root = self._path(bucket, prefix)
    if not os.path.exists(root):
      return
    for current, _, files in os.walk(root):
      for name in files:
        rel = os.path.relpath(os.path.join(current, name), os.path.join(self.root, bucket))
        yield {"Key": rel}


def _chunk_files(tmp_path):
  """The model's chunk files in chunk-number order (numbers are unique, not 1, 2, ...: P8)."""
  d = os.path.join(str(tmp_path), "bucket", "model/v1/tranches/data")
  names = [n for n in os.listdir(d) if n.startswith("chunk_") and n.endswith(".parquet")]
  return [os.path.join(d, n) for n in sorted(names, key=lambda n: int(n[6:-8]))]


def test_tranche_flush_handles_wide_rows_without_full_frame(tmp_path):
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(store, "bucket", "model/v1/tranches", str(tmp_path), 4)
  rows = []
  for i in range(6):
    row: dict[str, object] = {"input": f"s{i}"}
    for j in range(128):
      row[f"f{j}"] = float(i + j)
    rows.append(row)
  cols = list(rows[0].keys())

  tranche.flush(pd.DataFrame(rows[:3]), cols)
  tranche.flush(pd.DataFrame(rows[3:]), cols)

  key, key2 = _chunk_files(tmp_path)
  out = pq.read_table(key).to_pandas()
  assert len(out) == 3
  assert list(out.columns) == cols

  out2 = pq.read_table(key2).to_pandas()
  assert len(out2) == 3
  assert list(out2.columns) == cols


def test_tranche_flush_df_handles_wide_rows_with_immutable_chunks(tmp_path):
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(store, "bucket", "model/v1/tranches", str(tmp_path), 4)
  rows = []
  for i in range(6):
    row: dict[str, object] = {"input": f"s{i}"}
    for j in range(128):
      row[f"f{j}"] = float(i + j)
    rows.append(row)
  df = pd.DataFrame(rows)
  cols = list(df.columns)

  tranche.flush(df.iloc[:3], cols)
  tranche.flush(df.iloc[3:], cols)

  key1, key2 = _chunk_files(tmp_path)
  out1 = pq.read_table(key1).to_pandas()
  out2 = pq.read_table(key2).to_pandas()

  assert len(out1) == 3
  assert len(out2) == 3
  assert list(out1.columns) == cols
  assert list(out2.columns) == cols


def test_tranche_flush_supports_heterogeneous_column_types(tmp_path):
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(store, "bucket", "model/v1/tranches", str(tmp_path), 10)
  rows = [
    {
      "input": "a",
      "mixed": 1.25,
      "payload": {"x": 1},
      "blob": b"abc",
      "flag": True,
    },
    {
      "input": "b",
      "mixed": "C1=CC=CC=C1",
      "payload": ["u", "v"],
      "blob": float("nan"),
      "flag": None,
    },
  ]
  cols = ["input", "mixed", "payload", "blob", "flag"]

  tranche.flush(pd.DataFrame(rows), cols)

  (key,) = _chunk_files(tmp_path)
  out = pq.read_table(key).to_pandas()
  assert list(out["input"]) == ["a", "b"]
  assert list(out["mixed"]) == ["1.25", "C1=CC=CC=C1"]
  assert list(out["payload"]) == ['{"x": 1}', '["u", "v"]']
  assert list(out["blob"]) == [b"abc", None]
  assert list(out["flag"]) == [True, None]


def _wide_chunk_rows(n, ncols=150, start=0):
  rows = []
  for i in range(start, start + n):
    row = {"input": f"s{i}"}
    for j in range(ncols):
      row[f"d{j}"] = float(i * 1000 + j)
    rows.append(row)
  return rows


def _read_all_chunks(tmp_path, bucket="bucket", base="model/v1/tranches"):
  import glob
  d = os.path.join(str(tmp_path), bucket, base, "data")
  paths = sorted(
    glob.glob(os.path.join(d, "chunk_*.parquet")),
    key=lambda p: int(os.path.splitext(os.path.basename(p))[0].split("_")[1]),
  )
  return [pq.read_table(p).to_pandas() for p in paths]


def test_wide_chunk_writes_full_chunks_then_one_partial(tmp_path):
  # output_dimension >= 100 => wide byte-sized accumulation path. Rows from many
  # separate flushes must ACCUMULATE into full chunks, not each be abandoned as
  # its own tiny partial (the pre-W3 ensure()-resets-open bug -> ~2x files).
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(
    store, "bucket", "model/v1/tranches", str(tmp_path), 999999, output_dimension=150
  )
  tranche._calibrated = True  # pin file_rows deterministically; skip byte calibration
  tranche.max_rows = 4
  cols = ["input"] + [f"d{j}" for j in range(150)]
  for i in range(13):
    tranche.flush(pd.DataFrame(_wide_chunk_rows(1, start=i)), cols)
  tranche.finalize_chunks()

  chunks = _read_all_chunks(tmp_path)
  # Full chunks of 4, then a single trailing partial — never alternating full/tiny.
  assert [len(c) for c in chunks] == [4, 4, 4, 1]
  out = pd.concat(chunks, ignore_index=True)
  assert list(out["input"]) == [f"s{i}" for i in range(13)]


def test_wide_chunk_calibrates_chunk_size_from_bytes(tmp_path, monkeypatch):
  # Tiny byte targets so file_rows is derived small and files roll over; assert
  # every non-final chunk is exactly the calibrated file_rows (bytes, not a fixed
  # row count) with a single trailing partial, and all rows survive in order.
  monkeypatch.setattr("isaura.write.WIDE_TARGET_FILE_BYTES", 200_000)
  monkeypatch.setattr("isaura.write.WIDE_TARGET_ROWGROUP_BYTES", 50_000)
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(
    store, "bucket", "model/v1/tranches", str(tmp_path), 999999, output_dimension=150
  )
  cols = ["input"] + [f"d{j}" for j in range(150)]
  n = 300
  for start in range(n):  # one row per flush -> exact chunk boundaries
    tranche.flush(pd.DataFrame(_wide_chunk_rows(1, start=start)), cols)
  tranche.finalize_chunks()

  assert tranche._calibrated
  file_rows = tranche.max_rows
  chunks = _read_all_chunks(tmp_path)
  sizes = [len(c) for c in chunks]
  assert len(chunks) >= 2  # calibration made file_rows small enough to roll over
  assert all(s == file_rows for s in sizes[:-1])  # full chunks, none abandoned early
  assert 0 < sizes[-1] <= file_rows  # single trailing partial
  assert sum(sizes) == n
  out = pd.concat(chunks, ignore_index=True)
  assert list(out["input"]) == [f"s{i}" for i in range(n)]


def _all_row_group_sizes(tmp_path, bucket="bucket", base="model/v1/tranches"):
  import glob
  d = os.path.join(str(tmp_path), bucket, base, "data")
  paths = sorted(
    glob.glob(os.path.join(d, "chunk_*.parquet")),
    key=lambda p: int(os.path.splitext(os.path.basename(p))[0].split("_")[1]),
  )
  sizes = []
  for p in paths:
    md = pq.ParquetFile(p).metadata
    sizes += [md.row_group(i).num_rows for i in range(md.num_row_groups)]
  return sizes


def test_wide_chunk_row_groups_coalesced_to_target(tmp_path, monkeypatch):
  # Row groups must be coalesced to the calibrated write_batch_rows regardless of how
  # small each flush is; pre-fix each tiny flush became its own row group (the 64 MB
  # WIDE_TARGET_ROWGROUP_BYTES knob was dead). Assert uniform rg-sized groups + one partial.
  monkeypatch.setattr("isaura.write.WIDE_TARGET_FILE_BYTES", 400_000)
  monkeypatch.setattr("isaura.write.WIDE_TARGET_ROWGROUP_BYTES", 100_000)
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(
    store, "bucket", "model/v1/tranches", str(tmp_path), 999999, output_dimension=150
  )
  cols = ["input"] + [f"d{j}" for j in range(150)]
  n = 500
  for start in range(n):  # one row per flush -> must NOT yield 500 one-row row groups
    tranche.flush(pd.DataFrame(_wide_chunk_rows(1, start=start)), cols)
  tranche.finalize_chunks()

  rg = tranche.write_batch_rows
  assert rg > 1  # calibration derived a real row-group size
  assert tranche.max_rows % rg == 0  # file is a whole number of row groups
  sizes = _all_row_group_sizes(tmp_path)
  assert sum(sizes) == n  # no rows lost
  assert all(s == rg for s in sizes[:-1])  # coalesced to the target, not per-flush
  assert 0 < sizes[-1] <= rg  # single trailing partial group


def test_wide_loc_capture_matches_actual_layout(tmp_path, monkeypatch):
  # W4 step 1: as wide chunks are written, the LocationSink must record each key's
  # ACTUAL (chunk, row_group). Cross-check against the real layout by reading the input
  # column back per row group from every chunk. Many one-row flushes exercise coalescing.
  monkeypatch.setattr("isaura.write.WIDE_TARGET_FILE_BYTES", 400_000)
  monkeypatch.setattr("isaura.write.WIDE_TARGET_ROWGROUP_BYTES", 100_000)
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(
    store, "bucket", "model/v1/tranches", str(tmp_path), 999999, output_dimension=150
  )
  loc_path = os.path.join(str(tmp_path), "loc.sqlite")
  tranche.loc_sink = LocationSink(loc_path)
  cols = ["input"] + [f"d{j}" for j in range(150)]
  n = 500
  for start in range(n):
    tranche.flush(pd.DataFrame(_wide_chunk_rows(1, start=start)), cols)
  tranche.finalize_chunks()
  tranche.loc_sink.close()

  import glob, sqlite3
  truth = {}  # key -> (chunk_idx, rg_ordinal), read back from the actual parquet layout
  d = os.path.join(str(tmp_path), "bucket", "model/v1/tranches", "data")
  for p in glob.glob(os.path.join(d, "chunk_*.parquet")):
    cidx = int(os.path.splitext(os.path.basename(p))[0].split("_")[1])
    pf = pq.ParquetFile(p)
    for rg in range(pf.metadata.num_row_groups):
      for k in pf.read_row_group(rg, columns=["input"]).column("input").to_pylist():
        truth[k] = (cidx, rg)

  conn = sqlite3.connect(loc_path)
  captured = {k: (c, g) for k, c, g in conn.execute("SELECT key, chunk, rg FROM loc")}
  conn.close()

  assert len(captured) == n  # every written key captured exactly once
  assert captured == truth  # captured (chunk, row_group) == the real layout


def test_wide_loc_capture_guard_rejects_unaligned_write(tmp_path):
  # A mislocated key returns a silent blank row on read (the full-scan fallback only fires
  # on keys fully ABSENT), so a non-final write off a row-group boundary must fail loud.
  store = LocalStore(str(tmp_path))
  tranche = ChunkState(
    store, "bucket", "model/v1/tranches", str(tmp_path), 999999, output_dimension=150
  )
  tranche.loc_sink = LocationSink(os.path.join(str(tmp_path), "loc.sqlite"))
  tranche.write_batch_rows = 4  # row-group size
  tbl = pa.table({"input": ["a", "b"], "d0": [1.0, 2.0]})
  with pytest.raises(RuntimeError, match="mislocate"):
    tranche._capture_locs(tbl, chunk_idx=0, start_row=1, final=False)


def test_wide_location_index_built_and_uploaded(tmp_path, monkeypatch):
  # W4 step 2: finalize the captured locations into index.sqlite (unique key index + meta
  # marker) and upload it. Its loc rows must match the actual parquet layout.
  import glob, sqlite3
  monkeypatch.setattr("isaura.write.WIDE_TARGET_FILE_BYTES", 400_000)
  monkeypatch.setattr("isaura.write.WIDE_TARGET_ROWGROUP_BYTES", 100_000)
  store = LocalStore(str(tmp_path))
  base = "model/v1/tranches"
  tranche = ChunkState(store, "bucket", base, str(tmp_path), 999999, output_dimension=150)
  tranche.loc_sink = LocationSink(os.path.join(str(tmp_path), "loc.sqlite"))
  cols = ["input"] + [f"d{j}" for j in range(150)]
  n = 400
  for start in range(n):
    tranche.flush(pd.DataFrame(_wide_chunk_rows(1, start=start)), cols)
  tranche.finalize_chunks()
  entries = build_location_index(tranche.loc_sink, store, "bucket", base)
  assert entries == n

  idx_path = os.path.join(str(tmp_path), "bucket", base, "index.sqlite")
  assert os.path.exists(idx_path)  # uploaded to {base}/index.sqlite
  conn = sqlite3.connect(idx_path)
  meta = dict(conn.execute("SELECT k, v FROM meta"))
  assert meta["format"] == "loc-v1"
  assert meta["granularity"] == "chunk_rowgroup"
  assert int(meta["entries"]) == n
  captured = {k: (c, g) for k, c, g in conn.execute("SELECT key, chunk, rg FROM loc")}
  conn.close()

  truth = {}
  for p in glob.glob(os.path.join(str(tmp_path), "bucket", base, "data", "chunk_*.parquet")):
    cidx = int(os.path.splitext(os.path.basename(p))[0].split("_")[1])
    pf = pq.ParquetFile(p)
    for rg in range(pf.metadata.num_row_groups):
      for k in pf.read_row_group(rg, columns=["input"]).column("input").to_pylist():
        truth[k] = (cidx, rg)
  assert len(captured) == n
  assert captured == truth  # index locations == real parquet layout


def test_wide_location_index_skips_upload_when_empty(tmp_path):
  # No captured rows must NOT overwrite an existing index with an empty one.
  store = LocalStore(str(tmp_path))
  base = "model/v1/tranches"
  sink = LocationSink(os.path.join(str(tmp_path), "loc.sqlite"))
  entries = build_location_index(sink, store, "bucket", base)
  assert entries == 0
  assert not os.path.exists(os.path.join(str(tmp_path), "bucket", base, "index.sqlite"))


def _build_wide_store_with_index(tmp_path, monkeypatch, n=400, ncols=150):
  # Small byte targets so the data rolls into several chunks (pruning is observable).
  monkeypatch.setattr("isaura.write.WIDE_TARGET_FILE_BYTES", 200_000)
  monkeypatch.setattr("isaura.write.WIDE_TARGET_ROWGROUP_BYTES", 50_000)
  store = LocalStore(str(tmp_path))
  base = "model/v1/tranches"
  tr = ChunkState(store, "bucket", base, str(tmp_path), 999999, output_dimension=ncols)
  tr.loc_sink = LocationSink(os.path.join(str(tmp_path), "loc.sqlite"))
  cols = ["input"] + [f"d{j}" for j in range(ncols)]
  for start in range(n):
    tr.flush(pd.DataFrame(_wide_chunk_rows(1, start=start)), cols)
  tr.finalize_chunks()
  build_location_index(tr.loc_sink, store, "bucket", base)
  return store, base


def _reader_stub(store, base, tmp_path):
  import types
  return types.SimpleNamespace(store=store, bucket="bucket", base=base, tmpdir=str(tmp_path))


def _concat_stream(store, base, wanted, locations):
  parts = list(
    stream_parquet_filtered(store, "bucket", base + "/data/", wanted, header="input", locations=locations)
  )
  df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
  return df.sort_values("input").reset_index(drop=True) if not df.empty else df


def test_wide_index_prune_matches_full_scan(tmp_path, monkeypatch):
  # A clustered read must (a) select fewer chunks than the total and (b) return output
  # byte-identical to a full scan (locations=None). Correctness first, speed second.
  from isaura.read import IsauraReader
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=400)
  import glob
  n_chunks = len(glob.glob(os.path.join(str(tmp_path), "bucket", base, "data", "chunk_*.parquet")))
  assert n_chunks >= 2  # multiple chunks so pruning is meaningful

  wanted = [f"s{i}" for i in range(8)]  # contiguous -> clustered into few chunks
  locs = IsauraReader._compute_wide_locations(_reader_stub(store, base, tmp_path), wanted)
  assert locs is not None
  assert len(locs) < n_chunks  # pruned away at least one chunk

  full = _concat_stream(store, base, wanted, None)
  pruned = _concat_stream(store, base, wanted, locs)
  assert list(pruned["input"]) == sorted(wanted)  # found them all
  assert full.equals(pruned)  # identical output despite skipping chunks


def test_wide_index_coverage_fallback_returns_none(tmp_path, monkeypatch):
  # A wanted key absent from the index (stale/partial) must force a full scan, never a
  # silent miss. _compute_wide_locations returns None so the streamer scans everything.
  from isaura.read import IsauraReader
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=200)
  stub = _reader_stub(store, base, tmp_path)
  assert IsauraReader._compute_wide_locations(stub, ["s1", "s2"]) is not None
  assert IsauraReader._compute_wide_locations(stub, ["s1", "NOT_IN_INDEX"]) is None


def test_rewrite_chunk_preserves_zstd_compression(tmp_path):
  # A delete rewrites chunks; it must re-compress with the write path's codec (zstd), not
  # ParquetWriter's snappy default — otherwise removing rows grows the model on disk.
  import types
  from isaura.admin import IsauraMolRemover
  store = LocalStore(str(tmp_path))
  base = "model/v1/tranches"
  chunk_key = f"{base}/data/chunk_1.parquet"
  df = pd.DataFrame(_wide_chunk_rows(50, ncols=150))  # wide (150 output cols)
  tbl = pa.Table.from_pandas(df, preserve_index=False)
  src = str(tmp_path / "src.parquet")
  pq.write_table(tbl, src, compression="snappy")  # simulate the wrong-codec starting point
  store.upload_file(src, "bucket", chunk_key)
  assert pq.ParquetFile(src).metadata.row_group(0).column(0).compression == "SNAPPY"

  stub = types.SimpleNamespace(store=store, bucket="bucket", tmpdir=str(tmp_path))
  before, after = IsauraMolRemover._rewrite_chunk(stub, chunk_key, {"s5", "s6", "s7"})
  assert (before, after) == (50, 47)  # 3 removed

  out = str(tmp_path / "back.parquet")
  store.download_file("bucket", chunk_key, out)
  md = pq.ParquetFile(out).metadata
  assert md.row_group(0).column(0).compression == "ZSTD"  # re-compressed with zstd, not snappy
  assert md.num_rows == 47


def test_wide_index_absent_returns_none(tmp_path):
  # No index.sqlite at all -> full scan (legacy models).
  from isaura.read import IsauraReader
  store = LocalStore(str(tmp_path))
  base = "model/v1/tranches"
  os.makedirs(os.path.join(str(tmp_path), "bucket", base, "data"), exist_ok=True)
  stub = _reader_stub(store, base, tmp_path)
  assert IsauraReader._compute_wide_locations(stub, ["s1"]) is None


def test_wide_push_merge_unions_bloom_from_sqlite(tmp_path, monkeypatch):
  # New-wide push (4d): source has index.sqlite + no index.json. The merge must union the
  # source's keys into the cloud bloom (so pushed molecules are found) and NOT create a
  # cloud index.json.
  import types
  from isaura.index import BloomIndex
  from isaura.transfer import IsauraPush
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=200)  # source bucket="bucket"
  assert not os.path.exists(os.path.join(str(tmp_path), "bucket", base, "index.json"))
  push = types.SimpleNamespace(model_id="model", model_version="v1")
  tmpd = str(tmp_path / "merge_tmp")
  os.makedirs(tmpd, exist_ok=True)
  entries, _ = IsauraPush._merge_bloom_index(push, store, "bucket", store, "cloud", tmpd)
  assert entries == 200
  assert not os.path.exists(os.path.join(str(tmp_path), "cloud", base, "index.json"))  # stays JSON-free
  cloud_bi = BloomIndex(store, "cloud", base, str(tmp_path / "cloud_reload"), load_index=False)
  assert all(cloud_bi.seen(f"s{i}") for i in range(200))  # every pushed key now in cloud bloom


def test_inspect_load_index_falls_back_to_sqlite(tmp_path, monkeypatch):
  # Inspect (4e): a wide model with no index.json must enumerate its keys via index.sqlite.
  from isaura.admin import IsauraInspect
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=150)
  insp = IsauraInspect(cloud=False)
  insp._clients = lambda b: (store,)
  insp.get_json = lambda *a, **k: None  # simulate absent JSON index
  out = insp.load_index("bucket", "model", "v1")
  assert set(out.keys()) == {f"s{i}" for i in range(150)}
  insp.get_json = lambda *a, **k: {"X": [1, 1]}  # JSON present -> use it, don't touch sqlite
  assert insp.load_index("bucket", "model", "v1") == {"X": [1, 1]}
  insp_cloud = IsauraInspect(cloud=True)  # cloud + non-force -> lightweight empty
  assert insp_cloud.load_index("bucket", "model", "v1") == {}


def test_push_and_inspect_see_every_key_when_index_is_partial(tmp_path, monkeypatch):
  # Before K8 each write session uploaded an index.sqlite with only its own keys. Push and inspect must
  # still see every stored molecule (rebuilt from the chunks), not just the last session's.
  import json, sqlite3, types
  from isaura.index import BloomIndex
  from isaura.transfer import IsauraPush
  from isaura.admin import IsauraInspect
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=200)
  s2 = tmp_path / "session2"
  s2.mkdir()
  tr = ChunkState(store, "bucket", base, str(s2), 999999, output_dimension=150)
  tr.loc_sink = LocationSink(str(s2 / "loc.sqlite"))
  tr.flush(pd.DataFrame(_wide_chunk_rows(50, start=200)), ["input"] + [f"d{j}" for j in range(150)])
  tr.finalize_chunks()
  build_location_index(tr.loc_sink, store, "bucket", base, replace=True)  # a pre-K8 session-only index
  with open(os.path.join(str(tmp_path), "bucket", base, "catalog.json"), "w") as f:
    json.dump({"entries": 250, "chunks": 0}, f)
  conn = sqlite3.connect(os.path.join(str(tmp_path), "bucket", base, "index.sqlite"))
  assert conn.execute("SELECT COUNT(*) FROM loc").fetchone()[0] == 50  # partial, as written
  conn.close()
  every = {f"s{i}" for i in range(250)}

  push = types.SimpleNamespace(model_id="model", model_version="v1")
  tmpd = str(tmp_path / "merge_tmp")
  os.makedirs(tmpd, exist_ok=True)
  entries, _ = IsauraPush._merge_bloom_index(push, store, "bucket", store, "cloud", tmpd)
  assert entries == 250
  cloud_bi = BloomIndex(store, "cloud", base, str(tmp_path / "cloud_reload"), load_index=False)
  assert all(cloud_bi.seen(k) for k in every)
  conn = sqlite3.connect(os.path.join(str(tmp_path), "cloud", base, "index.sqlite"))
  assert {r[0] for r in conn.execute("SELECT key FROM loc")} == every  # complete index on the cloud
  conn.close()

  insp = IsauraInspect(cloud=False)
  insp._clients = lambda b: (store,)
  insp.get_json = lambda *a, **k: None
  assert set(insp.load_index("bucket", "model", "v1")) == every


def test_reader_read_batched_to_csv_skips_index_load(monkeypatch, tmp_path):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr(
    "isaura.read.list_parquet_keys", lambda *args, **kwargs: ["s3://bucket/fake/chunk_1.parquet"]
  )

  called = {"query_batched": 0}

  def fake_query_batched(*args, **kwargs):
    called["query_batched"] += 1
    yield pd.DataFrame([
      {"input": "a", "x": 1.5},
      {"input": "b", "x": 2.5},
    ])

  monkeypatch.setattr("isaura.read.query_batched", fake_query_batched)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  reader._load_index = lambda: (_ for _ in ()).throw(AssertionError("index should not load"))

  out = tmp_path / "out.csv"
  df = pd.DataFrame([{"input": "a"}, {"input": "b"}])
  chunks = list(reader.read_batched(output_csv=str(out), df=df))

  assert called["query_batched"] == 1
  assert list(pd.read_csv(out)["input"]) == ["a", "b"]
  assert list(chunks[0]["input"]) == ["a", "b"]


def test_reader_read_streaming_mode_skips_duckdb(monkeypatch):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.STREAM_PARQUET_THRESHOLD", 1)
  monkeypatch.setattr(
    "isaura.read.query_batched",
    lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("duckdb path should not run")),
  )

  def fake_stream(*args, **kwargs):  # store order, not input order: S1 reorders on disk
    yield pd.DataFrame([{"input": "b", "x": 2.5}, {"input": "a", "x": 1.5}])

  monkeypatch.setattr("isaura.read.stream_parquet_filtered", fake_stream)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  df = pd.DataFrame([{"input": "a"}, {"input": "b"}])
  out = reader.read(df=df)

  assert list(out["input"]) == ["a", "b"]
  assert list(out["x"]) == [1.5, 2.5]


def test_reader_read_batched_streaming_mode_skips_duckdb(monkeypatch, tmp_path):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.STREAM_PARQUET_THRESHOLD", 1)
  monkeypatch.setattr(
    "isaura.read.query_batched",
    lambda *args, **kwargs: (_ for _ in ()).throw(AssertionError("duckdb path should not run")),
  )

  def fake_stream(*args, **kwargs):
    yield pd.DataFrame([{"input": "b", "x": 2.5}])
    yield pd.DataFrame([{"input": "a", "x": 1.5}])

  monkeypatch.setattr("isaura.read.stream_parquet_filtered", fake_stream)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  out = tmp_path / "out.csv"
  df = pd.DataFrame([{"input": "a"}, {"input": "b"}])
  chunks = list(reader.read_batched(batch_size=1, output_csv=str(out), df=df))

  assert list(pd.read_csv(out)["input"]) == ["a", "b"]
  assert [list(chunk["input"]) for chunk in chunks] == [["a"], ["b"]]


def test_streaming_csv_sink_writes_one_unquoted_header(tmp_path):
  from isaura.progress import StreamingCsvSink

  out = tmp_path / "out.csv"
  with StreamingCsvSink(str(out)) as sink:
    sink.write_df(pd.DataFrame({"input": ["CC"], "x": [1.5]}))
    sink.write_df(pd.DataFrame({"input": ["CCO"], "x": [2.0]}))
  assert out.read_text() == "input,x\nCC,1.5\nCCO,2\n"
  assert sink.rows_written == 2


def test_chunk_row_limit_uses_output_dimension_threshold():
  assert chunk_row_limit(150) == MAX_ROWS_PER_FILE
  assert chunk_row_limit(99) == MAX_ROWS
  assert chunk_row_limit(None) == MAX_ROWS


def test_resolve_column_types_maps_declared_to_arrow():
  import pyarrow as pa
  from isaura.parquet import resolve_column_types
  rc = {"d0": "float", "d1": "integer", "d2": "string"}
  t = resolve_column_types(rc, ["key", "input", "d0", "d1", "d2"])
  assert t["key"] == pa.string() and t["input"] == pa.string()
  assert t["d0"] == pa.float32() and t["d1"] == pa.int32() and t["d2"] == pa.string()
  # no run_columns -> empty (caller falls back to inference)
  assert resolve_column_types(None, ["key", "d0"]) == {}


def test_build_typed_array_casts_and_hard_fails():
  import pyarrow as pa
  from isaura.parquet import build_typed_array
  # numeric-as-text -> float32, blanks/None -> null
  a = build_typed_array(["0.5", "", None, "1.25"], pa.float32())
  assert a.type == pa.float32() and a.to_pylist()[1] is None and a.to_pylist()[0] == 0.5
  # integers
  assert build_typed_array(["3", "-7"], pa.int32()).to_pylist() == [3, -7]
  # hard-fail: non-numeric in float, float in int, int32 overflow
  for vals, t in [(["x"], pa.float32()), (["1.5"], pa.int32()), (["3000000000"], pa.int32())]:
    with pytest.raises(ValueError):
      build_typed_array(vals, t)


def test_validate_columns_contract():
  from isaura.parquet import validate_columns
  rc = {"d0": "float", "d1": "float"}
  ok, _ = validate_columns(rc, ["key", "input", "d0", "d1"])
  assert ok
  bad, msg = validate_columns(rc, ["key", "input", "d0"])  # missing d1
  assert not bad and "mismatch" in msg
  assert validate_columns(None, ["key", "d0"])[0]  # no contract -> ok


def test_build_typed_array_int_from_float_text():
  import pyarrow as pa
  from isaura.parquet import build_typed_array
  assert build_typed_array(["535.0", " 12 ", None, "-3.00"], pa.int64()).to_pylist() == [535, 12, None, -3]
  with pytest.raises(ValueError):
    build_typed_array(["1.5"], pa.int64())


def _no_run_columns(monkeypatch):
  def boom(model_id):
    raise AssertionError("run_columns must not be consulted for already-numeric columns")
  monkeypatch.setattr("isaura.metadata.fetch_run_columns", boom)


def test_resolve_copy_types_keeps_stored_numeric_types(monkeypatch):
  import numpy as np
  from isaura.parquet import resolve_copy_types
  _no_run_columns(monkeypatch)
  df = pd.DataFrame({
    "key": ["k"], "input": ["C"],
    "f32": np.array([0.1], dtype=np.float32), "f64": [0.07906478055842883], "i64": [535], "b": [True],
  })
  t = resolve_copy_types("eosTEST", df)
  assert t["key"] == pa.string() and t["input"] == pa.string()
  assert t["f32"] == pa.float32() and t["f64"] == pa.float64() and t["i64"] == pa.int64() and t["b"] == pa.bool_()


def test_resolve_copy_types_heals_text_losslessly_and_tolerates_renames(monkeypatch):
  from isaura.parquet import resolve_copy_types
  text = lambda cols: pd.DataFrame({"key": ["k"], "input": ["C"], **{c: ["1.0"] for c in cols}})  # noqa: E731
  # names match: declared types, widened to lossless targets
  monkeypatch.setattr("isaura.metadata.fetch_run_columns", lambda m: {"d0": "float", "d1": "integer"})
  t = resolve_copy_types("eosTEST", text(["d0", "d1"]))
  assert t["d0"] == pa.float64() and t["d1"] == pa.int64()
  # renamed (dim_* stored, feat_* declared), all float: applied, no error
  monkeypatch.setattr("isaura.metadata.fetch_run_columns", lambda m: {"feat_0": "float", "feat_1": "float"})
  t = resolve_copy_types("eosTEST", text(["dim_0", "dim_1"]))
  assert t["dim_0"] == pa.float64() and t["dim_1"] == pa.float64()
  # ambiguous mismatch: copied as stored (text), never a contract error
  monkeypatch.setattr("isaura.metadata.fetch_run_columns", lambda m: {"a": "float", "b": "integer"})
  t = resolve_copy_types("eosTEST", text(["x", "y"]))
  assert t["x"] == pa.string() and t["y"] == pa.string()


class _SinkStore(LocalStore):
  def ensure_bucket(self, bucket):
    return None


def _sink_roundtrip(tmp_path, df, model_id="eosTEST", output_dimension=None):
  from isaura.write import _SinkWriter
  store = _SinkStore(str(tmp_path))
  w = _SinkWriter(store, "bucket", model_id, "v1", str(tmp_path / "tmp"), max_rows=1000, output_dimension=output_dimension)
  w.add_rows(df)
  w.finalize()
  keys = sorted(k["Key"] for k in store.list_keys("bucket", f"{model_id}/v1/tranches/data/"))
  return pq.read_table(os.path.join(str(tmp_path), "bucket", keys[0]))


def test_sink_writer_copy_keeps_float64_float32_int64_exactly(tmp_path, monkeypatch):
  import numpy as np
  _no_run_columns(monkeypatch)
  f64 = [0.07906478055842883, 0.15336530280627494, 0.14560787556227472]
  f32 = np.array([1.86261, 0.06811386, -0.006400453], dtype=np.float32)
  df = pd.DataFrame({"key": ["a", "b", "c"], "input": ["CC", "CO", "CN"], "f64": f64, "f32": f32, "i64": [535, 431, 546]})
  t = _sink_roundtrip(tmp_path, df)
  assert t.schema.field("f64").type == pa.float64()  # previously downcast to float32
  assert t.schema.field("f32").type == pa.float32()
  assert t.schema.field("i64").type == pa.int64()
  assert t.column("f64").to_pylist() == f64
  assert np.array_equal(t.column("f32").to_numpy(), f32)


def test_sink_writer_copy_renamed_wide_model_no_contract_error(tmp_path, monkeypatch):
  import numpy as np
  monkeypatch.setattr("isaura.metadata.fetch_run_columns", lambda m: {f"feat_{j:03d}": "float" for j in range(120)})
  X = np.random.default_rng(0).standard_normal((4, 120))
  df = pd.DataFrame({"key": list("abcd"), "input": ["C", "CC", "CCC", "CCCC"], **{f"dim_{j:03d}": X[:, j] for j in range(120)}})
  t = _sink_roundtrip(tmp_path, df, output_dimension=120)
  assert t.column_names[2] == "dim_000"  # stored names kept
  assert t.schema.field("dim_000").type == pa.float64()
  assert np.array_equal(np.column_stack([t.column(f"dim_{j:03d}").to_numpy() for j in range(120)]), X)


def test_reader_wide_model_uses_fast_stream_then_reorders(monkeypatch):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.fetch_schema_from_github", lambda model_id: {"OutputDimension": 150})

  called = {"stream": 0}

  def fake_stream(*args, **kwargs):
    called["stream"] += 1
    yield pd.DataFrame([{"input": "b", "x": 2.5}, {"input": "a", "x": 1.5}])

  monkeypatch.setattr("isaura.read.stream_parquet_filtered", fake_stream)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  df = pd.DataFrame([{"input": "a"}, {"input": "b"}])
  chunks = list(reader.read_batched(df=df))

  # Ordered wide reads stream chunk files, then reorder to wanted order.
  assert called["stream"] == 1
  all_rows = pd.concat(chunks, ignore_index=True)
  assert list(all_rows["input"]) == ["a", "b"]


def test_reader_wide_model_unordered_streams_without_reordering(monkeypatch):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.fetch_schema_from_github", lambda model_id: {"OutputDimension": 150})

  called = {"stream": 0}

  def fake_stream(*args, **kwargs):
    called["stream"] += 1
    yield pd.DataFrame([{"input": "b", "x": 2.5}])
    yield pd.DataFrame([{"input": "a", "x": 1.5}])

  monkeypatch.setattr("isaura.read.stream_parquet_filtered", fake_stream)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  # ordered=False must never materialize the full frame or reorder it.
  reader._reorder = lambda *a, **k: (_ for _ in ()).throw(AssertionError("should not reorder"))
  reader._reorder_batched = lambda *a, **k: (_ for _ in ()).throw(AssertionError("should not reorder"))

  df = pd.DataFrame([{"input": "a"}, {"input": "b"}])
  chunks = list(reader.read_batched(df=df, ordered=False))

  assert called["stream"] == 1
  # Chunks are emitted incrementally in store order, not reordered to wanted order.
  assert [list(chunk["input"]) for chunk in chunks] == [["b"], ["a"]]


def test_reader_wide_model_read_preserves_input_descriptor_pairing(monkeypatch, tmp_path):
  """Critical: read output must be in input order with each row's descriptors
  staying matched to its own SMILES, even when the store returns rows shuffled
  and some inputs are missing."""
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.fetch_schema_from_github", lambda model_id: {"OutputDimension": 150})

  # Stored descriptors (each value encodes its own input so a mismatch is
  # visible). The wide read streams chunk files (here shuffled, with one input
  # missing) and is responsible for reordering to wanted order with blank
  # placeholders for misses; assert the reader streams that to CSV faithfully.
  stored_rows = [
    {"input": "smiC", "d0": "C-0", "d1": "C-1"},
    {"input": "smiA", "d0": "A-0", "d1": "A-1"},
    {"input": "smiE", "d0": "E-0", "d1": "E-1"},
  ]

  def fake_stream(*args, **kwargs):
    # Rows come back shuffled and missing "smiB" — reorder must fix both.
    yield pd.DataFrame(stored_rows)

  monkeypatch.setattr("isaura.read.stream_parquet_filtered", fake_stream)

  reader = IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )
  # Input order includes a missing molecule ("smiB") in the middle.
  df = pd.DataFrame([{"input": s} for s in ["smiA", "smiB", "smiC", "smiE"]])
  out = tmp_path / "out.csv"
  list(reader.read_batched(output_csv=str(out), df=df))  # default ordered=True

  result = pd.read_csv(out)
  # Rows in exact input order, one row per input, missing input kept as a row.
  assert list(result["input"]) == ["smiA", "smiB", "smiC", "smiE"]
  # Every present input keeps its OWN descriptors.
  for s, prefix in [("smiA", "A"), ("smiC", "C"), ("smiE", "E")]:
    row = result[result["input"] == s].iloc[0]
    assert row["d0"] == f"{prefix}-0"
    assert row["d1"] == f"{prefix}-1"
  # Missing input has blank descriptors, not another molecule's values.
  missing = result[result["input"] == "smiB"].iloc[0]
  assert pd.isna(missing["d0"]) and pd.isna(missing["d1"])


def _make_wide_reader(monkeypatch):
  """Build an IsauraReader with mocked store/duck/bloom for unit-testing the
  in-process _reorder_external (which only needs self.tmpdir)."""
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.fetch_schema_from_github", lambda model_id: {"OutputDimension": 150})
  return IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
  )


def test_reorder_external_worst_case_order_is_bounded(monkeypatch):
  # wanted[0]'s row arrives in the LAST chunk — the case that OOMs an in-memory
  # ordered buffer. Force a tiny bucket span so we exercise multiple buckets and
  # assert the gather never loads more than one span of rows at once.
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUCKET_ROWS", 2)
  monkeypatch.setattr("isaura.read.WIDE_REORDER_MAX_OPEN_BUCKETS", 256)
  reader = _make_wide_reader(monkeypatch)

  wanted = ["a", "b", "c", "d", "e"]
  # Store order is reversed vs wanted, split across chunks (a is last).
  chunks = [
    pd.DataFrame([{"input": "e", "x": 4.0}, {"input": "d", "x": 3.0}]),
    pd.DataFrame([{"input": "c", "x": 2.0}, {"input": "b", "x": 1.0}]),
    pd.DataFrame([{"input": "a", "x": 0.0}]),
  ]

  import isaura.read as mgr
  real_read_table = mgr.pq.read_table
  max_bucket_rows = {"n": 0}

  def spy_read_table(path, *a, **k):
    tbl = real_read_table(path, *a, **k)
    max_bucket_rows["n"] = max(max_bucket_rows["n"], tbl.num_rows)
    return tbl

  monkeypatch.setattr("isaura.read.pq.read_table", spy_read_table)

  out = pd.concat(list(reader._reorder_external(wanted, "input", iter(chunks), batch_size=10)), ignore_index=True)

  assert list(out["input"]) == wanted
  assert list(out["x"]) == [0.0, 1.0, 2.0, 3.0, 4.0]
  # No single bucket load exceeded the span (2).
  assert max_bucket_rows["n"] <= 2


def test_reorder_external_pairing_guard_raises_on_mismatch(monkeypatch):
  reader = _make_wide_reader(monkeypatch)
  wanted = ["a", "b"]

  # Corrupt the bucket on read-back so a stored row's header no longer matches
  # the input position it was filed under — the fatal mispairing the guard
  # must catch instead of silently emitting wrong descriptors.
  import pyarrow as pa
  import isaura.read as mgr
  real_read_table = mgr.pq.read_table

  def corrupt_read_table(path, *a, **k):
    tbl = real_read_table(path, *a, **k)
    df = tbl.to_pandas()
    df["input"] = "WRONG"
    return pa.Table.from_pandas(df, preserve_index=False)

  monkeypatch.setattr("isaura.read.pq.read_table", corrupt_read_table)
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUFFER_MB", 0)  # WS4.3: spill, so buckets are read back

  chunks = [pd.DataFrame([{"input": "a", "x": 1.0}, {"input": "b", "x": 2.0}])]
  with pytest.raises(ValueError, match="FATAL"):
    list(reader._reorder_external(wanted, "input", iter(chunks), batch_size=10))


def test_reorder_external_preserves_duplicates(monkeypatch):
  reader = _make_wide_reader(monkeypatch)
  wanted = ["smiA", "smiB", "smiA", "smiC", "smiA"]
  chunks = [
    pd.DataFrame([
      {"input": "smiC", "d0": "C0"},
      {"input": "smiA", "d0": "A0"},
      {"input": "smiB", "d0": "B0"},
    ]),
  ]
  out = pd.concat(list(reader._reorder_external(wanted, "input", iter(chunks), batch_size=10)), ignore_index=True)
  assert list(out["input"]) == wanted
  # All three smiA positions carry smiA's own descriptor.
  assert list(out["d0"]) == ["A0", "B0", "A0", "C0", "A0"]


def test_reorder_external_all_misses_returns_blank_rows(monkeypatch):
  reader = _make_wide_reader(monkeypatch)
  wanted = ["x", "y", "z"]
  # Source yields nothing found.
  out = pd.concat(
    list(reader._reorder_external(wanted, "input", iter([pd.DataFrame()]), batch_size=10)),
    ignore_index=True,
  )
  assert list(out["input"]) == wanted
  assert len(out) == 3


def test_reorder_external_cleans_spill_dir(monkeypatch):
  reader = _make_wide_reader(monkeypatch)
  before = set(os.listdir(reader.tmpdir)) if os.path.isdir(reader.tmpdir) else set()
  chunks = [pd.DataFrame([{"input": "a", "x": 1.0}])]
  list(reader._reorder_external(["a"], "input", iter(chunks), batch_size=10))
  after = set(os.listdir(reader.tmpdir)) if os.path.isdir(reader.tmpdir) else set()
  # No leftover reorder_* spill directories.
  assert not [d for d in after - before if d.startswith("reorder_")]


def test_writer_requires_explicit_bucket():
  # API must not silently default to the canonical isaura-public bucket (the CLI requires -pn).
  # The check fires before any store/metadata work, so no mocks are needed.
  from isaura.write import IsauraWriter
  with pytest.raises(ValueError, match="bucket"):
    IsauraWriter(input_csv="x.csv", model_id="m", model_version="v1")
  with pytest.raises(ValueError, match="bucket"):
    IsauraWriter(input_csv="x.csv", model_id="m", model_version="v1", bucket=None)


def test_writer_uses_small_chunks_for_wide_models(monkeypatch):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

    def download_file(self, *args, **kwargs):
      raise FileNotFoundError

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      self._added = 0

    def seen(self, v):
      return False

    def register(self, v, rc=None):
      self._added += 1

    def persist(self):
      return None

  class FakeChunkState:
    def __init__(self, *args, **kwargs):
      self.max_rows = args[-1]

    def flush_df(self, df, schema_cols):
      return None

  monkeypatch.setattr("isaura.write.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.write.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.write.ChunkState", FakeChunkState)
  monkeypatch.setattr("isaura.write.fetch_schema_from_github", lambda model_id: {"OutputDimension": 150})

  writer = IsauraWriter(input_csv="unused.csv", model_id="m", model_version="v1", bucket="bucket")
  assert writer.max_rows == MAX_ROWS_PER_FILE


def test_writer_buffers_rows_until_flush(monkeypatch):
  flushed = {}

  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

    def upload_file(self, *args, **kwargs):
      return None

    def download_file(self, *args, **kwargs):
      raise FileNotFoundError

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      self._added = 0
      self.index = {}
      self.sbf = set()

    def seen(self, v):
      return False

    def register(self, v, rc=None):
      self._added += 1

    def persist(self):
      return None

  class FakeChunkState:
    def __init__(self, *args, **kwargs):
      self.uploaded_rows = 0
      self.max_rows = 2

    def _list_chunks(self):
      return []

    def flush(self, df, schema_cols):  # S3: DataFrames only, never row dicts
      flushed["df"] = pd.concat(df) if isinstance(df, list) else df
      flushed["schema_cols"] = list(schema_cols)

    def finalize_chunks(self):
      return None

  monkeypatch.setattr("isaura.write.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.write.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.write.ChunkState", FakeChunkState)
  monkeypatch.setattr("isaura.write.fetch_schema_from_github", lambda model_id: {"OutputDimension": 10})
  monkeypatch.setattr("isaura.write.resolve_write_types", lambda model_id, cols: {})  # C7: no GitHub

  writer = IsauraWriter(input_csv="unused.csv", model_id="m", model_version="v1", bucket="bucket")
  writer.write(df=pd.DataFrame([{"input": "a", "x": 1}, {"input": "b", "x": 2}]), show_progress=False)

  assert writer.core.buffers == []
  assert list(flushed["df"]["input"]) == ["a", "b"]
  assert flushed["schema_cols"] == ["input", "x"]


def test_reader_tempdir_is_cleaned_when_instance_is_collected(monkeypatch, tmp_path):
  created = []

  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  def fake_make_temp(prefix):
    path = tmp_path / f"{prefix}{len(created)}"
    path.mkdir()
    created.append(path)
    return str(path)

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.read.fetch_schema_from_github", lambda model_id: {})
  monkeypatch.setattr("isaura.read.make_temp", fake_make_temp)

  def build_reader():
    reader = IsauraReader(
      model_id="m", model_version="v1", bucket="bucket", input_csv="unused.csv", approximate=False
    )
    assert os.path.isdir(reader.tmpdir)
    return reader.tmpdir

  tempdir = build_reader()
  gc.collect()

  assert not os.path.exists(tempdir)


def test_base_transfer_close_removes_owned_tempdirs(monkeypatch, tmp_path):
  created = []

  class FakeStore:
    endpoint = "http://127.0.0.1:9000"
    access = "a"
    secret = "s"

    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

  def fake_make_temp(prefix):
    path = tmp_path / f"{prefix}{len(created)}"
    path.mkdir()
    created.append(path)
    return str(path)

  monkeypatch.setattr("isaura.transfer.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.transfer.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.transfer.BloomIndex", FakeBloom)
  monkeypatch.setattr("isaura.transfer.make_temp", fake_make_temp)

  transfer = _BaseTransfer("m", "v1", "bucket")
  owned = [transfer.tmpdir, transfer.tmpdir_sinkw]

  assert all(os.path.isdir(path) for path in owned)

  transfer.close()

  assert all(not os.path.exists(path) for path in owned)


def test_stream_parquet_filtered_cleans_tmpdir_when_closed_early(monkeypatch, tmp_path):
  source = tmp_path / "chunk_1.parquet"
  pd.DataFrame([{"input": "a", "x": 1.0}]).to_parquet(source, index=False)

  created = []

  class FakeStore:
    def list_keys(self, bucket, prefix):
      yield {"Key": f"{prefix}/chunk_1.parquet"}

    def download_file(self, bucket, key, local):
      with open(source, "rb") as src, open(local, "wb") as dst:
        dst.write(src.read())

  def fake_make_temp(prefix):
    path = tmp_path / f"{prefix}{len(created)}"
    path.mkdir()
    created.append(path)
    return str(path)

  monkeypatch.setattr("isaura.stream.make_temp", fake_make_temp)

  gen = stream_parquet_filtered(FakeStore(), "bucket", "prefix", ["a"], header="input", batch_size=1)
  chunk = next(gen)
  tempdir = created[0]

  assert list(chunk["input"]) == ["a"]
  assert tempdir.exists()

  gen.close()

  assert not tempdir.exists()


class _RecordingParquetStore:
  """Serves real parquet chunk files from disk and records downloaded keys."""

  def __init__(self, files):
    # files: list of (key, path)
    self.files = list(files)
    self.downloaded = []

  def list_keys(self, bucket, prefix):
    for key, _ in self.files:
      yield {"Key": key}

  def download_file(self, bucket, key, local):
    self.downloaded.append(key)
    source = dict(self.files)[key]
    with open(source, "rb") as src, open(local, "wb") as dst:
      dst.write(src.read())


def _build_chunk_files(tmp_path, n_files, rows_per_file):
  files = []
  for ci in range(n_files):
    df = pd.DataFrame(
      [{"input": f"m{ci}_{ri}", "x": float(ci * 1000 + ri)} for ri in range(rows_per_file)]
    )
    path = tmp_path / f"chunk_{ci}.parquet"
    df.to_parquet(path, index=False)
    files.append((f"prefix/chunk_{ci}.parquet", str(path)))
  return files


@pytest.mark.parametrize("prefetch", [1, 3, 10])
def test_stream_parquet_filtered_results_invariant_to_prefetch_depth(monkeypatch, tmp_path, prefetch):
  files = _build_chunk_files(tmp_path, n_files=6, rows_per_file=4)
  wanted = [f"m{ci}_{ri}" for ci in range(6) for ri in range(4)]

  monkeypatch.setattr("isaura.stream.STREAM_PREFETCH_FILES", prefetch)
  monkeypatch.setattr("isaura.stream.STREAM_DOWNLOAD_WORKERS", 4)

  store = _RecordingParquetStore(files)
  got = []
  for chunk in stream_parquet_filtered(store, "bucket", "prefix", wanted, header="input", batch_size=2):
    got.extend(chunk["input"].tolist())

  # Unordered stream: every wanted row returned exactly once, regardless of prefetch depth.
  assert sorted(got) == sorted(wanted)


def test_stream_parquet_filtered_early_exit_bounds_downloads(monkeypatch, tmp_path):
  # All wanted inputs live in the first chunk; later files must not all be downloaded.
  files = _build_chunk_files(tmp_path, n_files=20, rows_per_file=4)
  wanted = ["m0_0", "m0_1", "m0_2", "m0_3"]

  monkeypatch.setattr("isaura.stream.STREAM_PREFETCH_FILES", 3)
  monkeypatch.setattr("isaura.stream.STREAM_DOWNLOAD_WORKERS", 2)

  store = _RecordingParquetStore(files)
  got = []
  for chunk in stream_parquet_filtered(store, "bucket", "prefix", wanted, header="input", batch_size=2):
    got.extend(chunk["input"].tolist())

  assert sorted(got) == sorted(wanted)
  # Early-exit caps wasted downloads at the prefetch window past the resolving file.
  assert len(store.downloaded) < len(files)
  assert len(store.downloaded) <= 1 + 3


def _fake_reader(monkeypatch, tmp_path):
  class FakeStore:
    def __init__(self, *args, **kwargs):
      pass

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  class FakeDuck:
    def __init__(self, *args, **kwargs):
      self.con = object()

  class FakeBloom:
    def __init__(self, *args, **kwargs):
      pass

    def seen(self, v):
      return True

  monkeypatch.setattr("isaura.read.MinioStore", FakeStore)
  monkeypatch.setattr("isaura.read.DuckDBMinio", FakeDuck)
  monkeypatch.setattr("isaura.read.BloomIndex", FakeBloom)
  csv_path = tmp_path / "inputs.csv"
  csv_path.write_text("input\nc1\nc2\n")
  return IsauraReader(
    model_id="m", model_version="v1", bucket="bucket", input_csv=str(csv_path), approximate=False
  )


def test_reader_prepare_read_uses_each_df(monkeypatch, tmp_path):
  # Issue #29: a reader reused across read(df=...) calls must resolve each df, not the first.
  reader = _fake_reader(monkeypatch, tmp_path)
  _, first, _, _ = reader._prepare_read(df=pd.DataFrame({"input": ["a", "b"]}))
  _, second, _, _ = reader._prepare_read(df=pd.DataFrame({"input": ["x", "y", "z"]}))
  assert first == ["a", "b"]
  assert second == ["x", "y", "z"]


def test_reader_prepare_read_caches_input_csv(monkeypatch, tmp_path):
  # pull calls _prepare_read() before read_batched(); the input_csv path stays cached.
  reader = _fake_reader(monkeypatch, tmp_path)
  _, a, _, _ = reader._prepare_read()
  _, b, _, _ = reader._prepare_read()
  assert a == ["c1", "c2"]
  assert a is b
  _, c, _, _ = reader._prepare_read(df=pd.DataFrame({"input": ["x"]}))
  assert c == ["x"]
  _, d, _, _ = reader._prepare_read()
  assert d is a  # a df call does not overwrite the input_csv cache


def test_wide_locations_recomputed_for_new_wanted(tmp_path, monkeypatch):
  # Issue #29 (wide models): the row-group allow-set must follow the current inputs, or
  # molecules outside the first call's row groups are silently dropped.
  import types
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=400)
  stub = _reader_stub(store, base, tmp_path)
  calls = []

  def compute(wanted):
    calls.append(list(wanted))
    return IsauraReader._compute_wide_locations(stub, wanted)

  stub._compute_wide_locations = compute
  wide_locations = types.MethodType(IsauraReader._wide_locations, stub)

  first = [f"s{i}" for i in range(8)]
  second = [f"s{i}" for i in range(392, 400)]
  locs_first = wide_locations(first)
  assert wide_locations(first) is locs_first  # same list -> cached
  locs_second = wide_locations(second)
  assert calls == [first, second]
  assert locs_second != locs_first
  got = _concat_stream(store, base, second, locs_second)
  assert list(got["input"]) == sorted(second)


def _local_wide_writer(tmp_path, monkeypatch, ncols=150):
  # Real IsauraWriter/ChunkState/BloomIndex on a local fake store (no MinIO, no GitHub).
  class FakeMinio(LocalStore):
    def __init__(self, *args, **kwargs):
      super().__init__(str(tmp_path / "store"))

    def require_bucket(self, bucket):
      return None

    def ensure_bucket(self, bucket):
      return None

  monkeypatch.setattr("isaura.write.MinioStore", FakeMinio)
  monkeypatch.setattr("isaura.write.fetch_schema_from_github", lambda model_id: {"OutputDimension": ncols})
  monkeypatch.setattr("isaura.write.resolve_write_types", lambda model_id, cols: {})
  return IsauraWriter(input_csv="unused.csv", model_id="eosxxxx", model_version="v1", bucket="bucket")


def _index_keys(writer):
  import sqlite3
  path = os.path.join(writer.store.root, "bucket", writer.base_prefix, "index.sqlite")
  conn = sqlite3.connect(path)
  try:
    return {k for (k,) in conn.execute("SELECT key FROM loc")}
  finally:
    conn.close()


def test_wide_writer_supports_repeated_write_calls(tmp_path, monkeypatch):
  # Issue #32: a second write() on one wide writer hit a closed LocationSink and crashed
  # after uploading its chunk, leaving rows the index/bloom never learned about.
  with _local_wide_writer(tmp_path, monkeypatch) as writer:
    cols = ["input"] + [f"d{j}" for j in range(150)]
    writer.write(df=pd.DataFrame(_wide_chunk_rows(20, start=0), columns=cols), show_progress=False)
    writer.write(df=pd.DataFrame(_wide_chunk_rows(20, start=20), columns=cols), show_progress=False)
    writer.write(df=pd.DataFrame(_wide_chunk_rows(20, start=40), columns=cols), show_progress=False)
    assert _index_keys(writer) == {f"s{i}" for i in range(60)}
    assert all(f"s{i}" in writer.bi.sbf for i in range(60))
  stored = pd.concat(_read_all_chunks(tmp_path / "store", base=writer.base_prefix))
  assert sorted(stored["input"]) == sorted(f"s{i}" for i in range(60))


def test_wide_writer_survives_all_duplicate_write(tmp_path, monkeypatch):
  # Issue #32: a write() that adds nothing (all already stored) closed the sink, so the
  # writer's next write() crashed.
  cols = ["input"] + [f"d{j}" for j in range(150)]
  first = pd.DataFrame(_wide_chunk_rows(10, start=0), columns=cols)
  with _local_wide_writer(tmp_path, monkeypatch) as writer:
    writer.write(df=first, show_progress=False)
  with _local_wide_writer(tmp_path, monkeypatch) as writer:
    writer.write(df=first, show_progress=False)  # all duplicates of stored rows
    writer.write(df=pd.DataFrame(_wide_chunk_rows(10, start=10), columns=cols), show_progress=False)
    assert _index_keys(writer) >= {f"s{i}" for i in range(10, 20)}
    assert all(f"s{i}" in writer.bi.sbf for i in range(20))


# --- Workstream 2 fixes -------------------------------------------------------------------------
class _ErrorStore(LocalStore):
  def download_file(self, bucket, key, local):
    from botocore.exceptions import ClientError
    raise ClientError({"Error": {"Code": "SlowDown", "Message": "busy"}}, "HeadObject")


def test_p6_bloom_index_missing_files_start_empty(tmp_path):
  from isaura.index import BloomIndex
  bi = BloomIndex(LocalStore(str(tmp_path / "s3")), "bucket", "m/v1/tranches", str(tmp_path / "tmp"))
  assert len(bi.sbf) == 0 and bi.index == {}


def test_p6_bloom_index_raises_on_server_error(tmp_path):
  from botocore.exceptions import ClientError
  from isaura.index import BloomIndex
  with pytest.raises(ClientError):
    BloomIndex(_ErrorStore(str(tmp_path)), "bucket", "m/v1/tranches", str(tmp_path / "tmp"))


@pytest.mark.parametrize("name", ["bloom.pkl", "index.json"])
def test_p6_bloom_index_raises_on_corrupt_file(tmp_path, name):
  from isaura.index import BloomIndex
  path = tmp_path / "s3" / "bucket" / "m" / "v1" / "tranches" / name
  path.parent.mkdir(parents=True)
  path.write_bytes(b"\x00 not a pickle or json")
  with pytest.raises(Exception):
    BloomIndex(LocalStore(str(tmp_path / "s3")), "bucket", "m/v1/tranches", str(tmp_path / "tmp"))


def test_p6_download_if_exists_missing_local_dir_is_an_error(tmp_path):
  from isaura.storage import download_if_exists
  store = LocalStore(str(tmp_path))
  assert download_if_exists(store, "bucket", "absent.json", str(tmp_path / "x.json")) is False
  (tmp_path / "bucket").mkdir()
  (tmp_path / "bucket" / "here.json").write_text("{}")

  class NoMkdirStore(LocalStore):  # boto3 does not create the local folder
    def download_file(self, bucket, key, local):
      open(local, "wb").close()
  with pytest.raises(FileNotFoundError):
    download_if_exists(NoMkdirStore(str(tmp_path)), "bucket", "here.json", str(tmp_path / "no" / "x.json"))


def test_p11_env_writer_is_owner_only(tmp_path):
  from isaura.const import write_private_file
  env = tmp_path / ".isaura" / ".env"
  env.parent.mkdir(mode=0o775)
  env.write_text("OLD=1\n")
  env.chmod(0o664)
  write_private_file(env, "MINIO_CLOUD_SK=secret\n")
  assert env.read_text() == "MINIO_CLOUD_SK=secret\n"
  assert env.stat().st_mode & 0o777 == 0o600
  assert env.parent.stat().st_mode & 0o777 == 0o700
  fresh = tmp_path / "new" / ".env"
  write_private_file(fresh, "A=1\n")
  assert fresh.stat().st_mode & 0o777 == 0o600


def test_p11_configure_writes_env_owner_only(tmp_path):
  pytest.importorskip("questionary")
  from isaura.configure import _write_env_file
  env = tmp_path / ".isaura" / ".env"
  _write_env_file(env, {"MINIO_CLOUD_SK": "secret"})
  lines = env.read_text().splitlines()
  assert lines[0] == "ISAURA_MINIO_CLOUD_SK=secret" and lines[-1] == "MINIO_CLOUD_SK=secret"  # R2: new + old
  assert env.stat().st_mode & 0o777 == 0o600


def test_p11_import_writes_nothing_and_the_cli_tightens_env(tmp_path):
  # R2: importing isaura creates no file or folder; P11: the CLI makes an existing .env owner-only.
  import subprocess
  import sys
  env = dict(os.environ)
  env["HOME"] = str(tmp_path)
  subprocess.run([sys.executable, "-c", "import isaura.manage"], env=env, check=True)
  assert sorted(p.name for p in tmp_path.iterdir()) == []
  cfg = tmp_path / ".isaura" / ".env"
  cfg.parent.mkdir(mode=0o775)
  cfg.write_text("ISAURA_MINIO_CLOUD_SK=secret\n")
  cfg.chmod(0o664)
  subprocess.run([sys.executable, "-m", "isaura.cli", "catalog"], env=env, capture_output=True)
  assert cfg.stat().st_mode & 0o777 == 0o600
  assert cfg.parent.stat().st_mode & 0o777 == 0o700


def test_c13_log_messages_keep_square_brackets():
  import io
  from isaura.logging import logger

  con = logger.console
  old_file, old_width = con.file, con.width
  buf = io.StringIO()
  con.file, con.width = buf, 200
  try:
    logger.info("[stream] c1cc[nH]c1")
    logger.info("closing [/ tag")
  finally:
    con.file, con.width = old_file, old_width
  out = buf.getvalue()
  assert "[stream] c1cc[nH]c1" in out
  assert "closing [/ tag" in out


def test_c1_sink_writer_stores_stripped_input(tmp_path, monkeypatch):
  _no_run_columns(monkeypatch)
  df = pd.DataFrame({"key": ["a", "b"], "input": [" CCO ", "CN"], "v": [1.0, 2.0]})
  t = _sink_roundtrip(tmp_path, df)
  assert t.column("input").to_pylist() == ["CCO", "CN"]


def test_c2_sink_writer_drops_empty_inputs(tmp_path, monkeypatch):
  _no_run_columns(monkeypatch)
  df = pd.DataFrame({"key": ["a", "b", "c"], "input": [None, "CN", float("nan")], "v": [1.0, 2.0, 3.0]})
  t = _sink_roundtrip(tmp_path, df)
  assert t.column("input").to_pylist() == ["CN"]


def test_c14_streaming_csv_sink_quotes_values_that_need_it(tmp_path):
  from isaura.progress import StreamingCsvSink

  out = tmp_path / "out.csv"
  first = pd.DataFrame({"input": ["CC", "C,C"], "a,b": ['say "hi"', "line\nbreak"], "x": [1.5, 2.0]})
  second = pd.DataFrame({"input": ["CCO"], "a,b": ["plain"], "x": [3.0]})
  with StreamingCsvSink(str(out)) as sink:
    sink.write_df(first)
    sink.write_df(second)
  back = pd.read_csv(out)
  pd.testing.assert_frame_equal(back, pd.concat([first, second], ignore_index=True))


def test_c3_reorder_takes_first_stored_copy_and_pads_misses(monkeypatch):
  reader = _make_wide_reader(monkeypatch)
  found = pd.DataFrame({"input": ["b", "a", "b"], "x": pd.array([2, 1, 9], dtype="int32")})
  out = reader._reorder(["a", "b", "zz", "b"], "input", found)
  assert list(out["input"]) == ["a", "b", "zz", "b"]
  assert list(out["x"].iloc[[0, 1, 3]]) == [1, 2, 2] and pd.isna(out["x"].iloc[2])
  assert list(reader._reorder(["a"], "input", found.iloc[[1]])["x"]) == [1]
  assert reader._reorder(["a"], "input", found.iloc[[1]])["x"].dtype == "int32"  # no miss, no upcast


@pytest.mark.parametrize("status,text", [(404, "404: Not Found"), (200, "404: Not Found"), (200, "[1, 2]")])
def test_c6_fetch_schema_from_github_rejects_error_pages(monkeypatch, status, text):
  import isaura.metadata

  class Resp:
    status_code = status

  Resp.text = text
  monkeypatch.setattr(isaura.metadata, "_github_get", lambda mid, f: Resp())
  with pytest.raises(RuntimeError, match="no usable metadata for eosx"):
    isaura.metadata.fetch_schema_from_github("eosx")


def test_c6_github_requests_have_a_timeout(monkeypatch):
  import isaura.metadata

  seen = {}
  monkeypatch.setattr(isaura.metadata.requests, "get", lambda url, **kw: seen.update(kw))
  isaura.metadata._github_get("eosx", "metadata.json")
  assert seen.get("timeout")


def test_c8_resolve_copy_types_prefers_stored_schema(monkeypatch):
  from isaura.parquet import resolve_copy_types
  _no_run_columns(monkeypatch)
  df = pd.DataFrame({"key": ["k", "j"], "input": ["C", "N"], "count": [3.0, float("nan")]})
  schema = pa.schema([("key", pa.string()), ("smiles", pa.string()), ("count", pa.int32())])
  assert resolve_copy_types("eosTEST", df)["count"] == pa.float64()
  assert resolve_copy_types("eosTEST", df, schema)["count"] == pa.int32()


class _FailChunkStore(LocalStore):
  def download_file(self, bucket, key, local):
    if key.endswith("chunk_2.parquet"):
      raise OSError("simulated download failure")
    return super().download_file(bucket, key, local)


def test_c9_scan_chunk_locations_raises_on_unreadable_chunk(tmp_path):
  from isaura.index import scan_chunk_locations
  base = "m/v1/tranches"
  for i, cols in ((1, {"input": ["a", "b"]}), (2, {"input": ["c"]}), (3, {"other": ["x"]})):
    p = tmp_path / f"c{i}.parquet"
    pq.write_table(pa.table(cols), str(p))
    LocalStore(str(tmp_path / "s3")).upload_file(str(p), "bucket", f"{base}/data/chunk_{i}.parquet")
  sink = scan_chunk_locations(LocalStore(str(tmp_path / "s3")), "bucket", base, str(tmp_path))
  sink._drain()
  assert sorted(sink.conn.execute("SELECT key, chunk FROM loc")) == [("a", 1), ("b", 1), ("c", 2)]  # no key col: skipped
  sink.close()
  with pytest.raises(OSError, match="simulated"):
    scan_chunk_locations(_FailChunkStore(str(tmp_path / "s3")), "bucket", base, str(tmp_path))


@pytest.mark.parametrize("ncols", [3, 150])  # narrow, wide
def test_s3_flushing_pieces_writes_the_same_file_as_one_frame(tmp_path, ncols):
  # S3: the writer hands its buffer over as pieces, consumed one row group at a time.
  cols = ["input"] + [f"d{j}" for j in range(ncols)]
  df = pd.DataFrame([[f"s{i}"] + [float(i + j) for j in range(ncols)] for i in range(23)], columns=cols)
  outs = []
  for name, data in [("one", df), ("pieces", [df.iloc[0:5], df.iloc[5:6], df.iloc[6:23]])]:
    root = tmp_path / name
    root.mkdir()
    cs = ChunkState(LocalStore(str(root)), "bucket", "model/v1/tranches", str(root), 10, output_dimension=ncols)
    cs.write_batch_rows = cs.pq_wt_kw["row_group_size"] = 4
    cs._calibrated = True  # fixed sizes, so both runs cut the same way
    cs.flush(data, cols)
    cs.finalize_chunks()
    outs.append((_all_row_group_sizes(root), pd.concat([pq.read_table(p).to_pandas() for p in _chunk_files(root)])))
  assert outs[0][0] == outs[1][0]
  pd.testing.assert_frame_equal(outs[0][1].reset_index(drop=True), outs[1][1].reset_index(drop=True))
  assert list(outs[1][1]["input"]) == list(df["input"])


def _old_merge(old, records):
  """access.json as the pre-WS3.3 merge wrote it: one dict per molecule, newest tag wins."""
  import json
  new = {r["input"]: r for r in records}
  return json.dumps([r for r in old if r.get("input") and r["input"] not in new] + list(new.values()))


@pytest.mark.parametrize("n_old,new_inputs", [
  (0, []),
  (0, ["a", "b", "a"]),  # repeats keep first-seen order
  (120_001, ["s7", "z", "s7"]),  # replaces an old tag; pieces straddle old and new records
  (49_999, [f"n{i}" for i in range(60_000)]),
  (100_000, [f"s{i}" for i in range(99_990, 100_010)]),
])
def test_ws3_access_file_matches_the_dict_merge(tmp_path, n_old, new_inputs):
  """Names plus one access value write the same access.json, byte for byte, as one dict per molecule."""
  import json
  from isaura.write import merge_access_records
  store, key = LocalStore(str(tmp_path / "s")), "m/v1/tranches/access.json"
  work = tmp_path / "w"
  work.mkdir()
  old = [{"input": f"s{i}", "access": "public"} for i in range(n_old)]
  if n_old:
    path = store._path("b", key)
    os.makedirs(os.path.dirname(path))
    with open(path, "w") as f:
      json.dump(old, f)
  merge_access_records(store, "b", "m/v1/tranches", str(work), new_inputs, "private")
  expected = _old_merge(old, [{"input": m, "access": "private"} for m in new_inputs])
  assert open(store._path("b", key)).read() == expected


def _old_or_error(fn):
  try:
    return fn()
  except ValueError as e:
    return ("ValueError", type(e.__cause__).__name__)


@pytest.mark.parametrize("target", [
  pa.int8(), pa.int16(), pa.int32(), pa.int64(), pa.uint8(), pa.float32(), pa.float64(), pa.bool_(), pa.string(),
])
def test_ws3_column_cast_matches_value_by_value(target):
  """Whole-column casting gives the same array, or the same error, as the per-value path."""
  import numpy as np
  from isaura.parquet import build_typed_array, build_typed_column
  cols = {
    "int64": pd.Series([0, 1, -3, 127], dtype="int64"),
    "int64_big": pd.Series([0, 3_000_000_000, -40_000, 2], dtype="int64"),
    "int8": pd.Series([0, 1, -3, 127], dtype="int8"),
    "uint16": pd.Series([0, 1, 300, 65535], dtype="uint16"),
    "float64": pd.Series([0.5, np.nan, -1.25, 1e30], dtype="float64"),
    "float64_whole": pd.Series([1.0, np.nan, -3.0, 0.0], dtype="float64"),
    "float64_inf": pd.Series([np.inf, -np.inf, -0.0, 2.0], dtype="float64"),
    "float32": pd.Series([0.1, np.nan, 3.0, -2.5], dtype="float32"),
    "bool": pd.Series([True, False, True, False]),
    "object_text": pd.Series(["1", "", None, "535.0"], dtype="object"),
  }
  for name, s in cols.items():
    s = s.set_axis([10, 11, 12, 13])  # a non-default index must not matter
    old = _old_or_error(lambda: build_typed_array(s.tolist(), target))
    new = _old_or_error(lambda: build_typed_column(s, target))
    if isinstance(old, tuple) or isinstance(new, tuple):
      assert isinstance(old, tuple) and isinstance(new, tuple), (name, target, old, new)
    else:
      assert new.type == old.type and new.equals(old), (name, target, old, new)


def test_ws3_untyped_column_matches_value_by_value(tmp_path):
  """With no declared type, int64/float64/bool columns infer the same Arrow type as before."""
  import numpy as np
  st = ChunkState(LocalStore(str(tmp_path)), "b", "m/v1", str(tmp_path), 10)
  st.column_types = {}
  for s in [pd.Series([1, 2], dtype="int64"), pd.Series([0.5, np.nan]), pd.Series([True, False]),
            pd.Series([1, 2], dtype="int8"), pd.Series([0.5, 1.0], dtype="float32")]:
    old = pa.array([None if (isinstance(v, float) and v != v) else v for v in s.tolist()], from_pandas=True)
    new = st._build_array(s, "c")
    assert new.type == old.type and new.equals(old), (s.dtype, old, new)


# --- WS4.3: ordered reads stay in Arrow until one conversion per output batch ------------------------


@pytest.mark.parametrize("dense_ratio", [0.0, 1e-9])  # row-group mode, dense mode
def test_ws4_stream_arrow_pieces_match_pandas_pieces(tmp_path, monkeypatch, dense_ratio):
  """as_arrow=True yields the same rows and columns as the DataFrame pieces."""
  store, base = _build_wide_store_with_index(tmp_path, monkeypatch, n=120)
  wanted = [f"s{i}" for i in range(0, 120, 3)] + ["not-stored"]

  def collect(as_arrow):
    parts = list(stream_parquet_filtered(
      store, "bucket", base + "/data/", wanted, header="input", dense_file_ratio=dense_ratio, as_arrow=as_arrow,
    ))
    assert all(isinstance(p, pa.Table) == as_arrow for p in parts)
    return pd.concat([p.to_pandas() if as_arrow else p for p in parts], ignore_index=True)

  got = collect(True)
  assert len(got) == 40
  pd.testing.assert_frame_equal(got, collect(False), check_exact=True)


def _ws4_pieces():
  import numpy as np
  rng = np.random.default_rng(7)
  n = 40
  t = pa.table({
    "input": [f"s{i}" + (" " if i % 7 == 0 else "") for i in range(n)],
    "a": pa.array(rng.integers(-100, 100, n), pa.int8()),
    "b": pa.array([None if i % 5 == 0 else int(i) for i in range(n)], pa.int64()),
    "c": pa.array([float("nan") if i % 9 == 0 else float(i) / 3 for i in range(n)], pa.float32()),
    "d": pa.array([None if i % 4 == 0 else f"t{i % 3}" for i in range(n)], pa.string()),
    "e": pa.array([i % 2 == 0 for i in range(n)], pa.bool_()),
  })
  order = list(rng.permutation(n)) + [3, 11]  # store order, plus two stored repeats (first copy wins)
  pieces = [t.take(pa.array(order[a : a + 9], pa.int64())) for a in range(0, len(order), 9)]
  wanted = ["s5", "miss", "s3", "s5", "s0", "s39", "s11", "miss"] + [f"s{i}" for i in range(12, 30)]
  return wanted, pieces


@pytest.mark.parametrize("buffer_mb", [256, 0])  # buckets kept in memory, or spilled after every piece
def test_ws4_reorder_arrow_pieces_match_pandas_pieces(monkeypatch, buffer_mb):
  """Arrow pieces give the same frames (values, blanks, dtypes) as DataFrame pieces, in memory or spilled."""
  reader = _make_wide_reader(monkeypatch)
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUCKET_ROWS", 5)  # several buckets
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUFFER_MB", buffer_mb)
  wanted, pieces = _ws4_pieces()
  got = list(reader._reorder_external(wanted, "input", iter(pieces), batch_size=4))
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUFFER_MB", 0)
  ref = list(reader._reorder_external(wanted, "input", iter([p.to_pandas() for p in pieces]), batch_size=4))
  assert len(got) == len(ref) > 1
  for x, y in zip(got, ref):
    pd.testing.assert_frame_equal(x, y, check_exact=True)


@pytest.mark.parametrize("buffer_mb", [256, 0])  # buckets kept in memory, or spilled after every piece
def test_ws4_reorder_first_piece_with_blank_text_column(monkeypatch, buffer_mb):
  """A text column blank in the first piece keeps its stored type, so later text can be read."""
  reader = _make_wide_reader(monkeypatch)
  monkeypatch.setattr("isaura.read.WIDE_REORDER_BUFFER_MB", buffer_mb)
  schema = pa.schema([("input", pa.string()), ("d", pa.string()), ("blank", pa.string())])
  pieces = [
    pa.table({"input": ["a"], "d": [None], "blank": [None]}, schema=schema),
    pa.table({"input": ["b"], "d": ["text"], "blank": [None]}, schema=schema),
  ]
  out = pd.concat(list(reader._reorder_external(["b", "miss", "a"], "input", iter(pieces), batch_size=10)))
  assert list(out["input"]) == ["b", "miss", "a"]
  assert out["d"].iloc[0] == "text" and out["d"].iloc[1:].isna().all()
  assert out["blank"].isna().all()


# --- WS4.4: CSV batches are formatted on threads and written in order --------------------------------


def test_ws4_threaded_csv_is_byte_identical(tmp_path):
  from isaura.progress import StreamingCsvSink

  batches = []
  for i in range(30):
    text = [f"s{i}_{j}" for j in range(50)]
    if i % 4 == 1:
      text[3] = 'needs, "quotes"'  # this batch is written with quoting
    batches.append(pa.table({
      "input": text,
      "x": pa.array([None if j % 7 == 0 else j * 0.25 for j in range(50)], pa.float32()),
      "n": pa.array([None if j % 5 == 0 else i * 100 + j for j in range(50)], pa.int64()),
    }))

  def write(workers):
    path = tmp_path / f"out_{workers}.csv"
    with StreamingCsvSink(str(path), workers=workers) as s:
      for b in batches:
        s.write_table(b)
    assert s.rows_written == 1500
    return path.read_bytes()

  one = write(1)
  assert one.count(b"\n") == 1501 and b'"needs, ""quotes"""' in one
  assert write(4) == one and write(8) == one
