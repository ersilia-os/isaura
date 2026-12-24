"""Workstream 1 safety net: end-to-end behaviour on a throwaway MinIO (see conftest.py).

These pin what isaura does today, so refactors in later workstreams cannot change it
unnoticed. Golden files live in tests/golden/; regenerate with ISAURA_UPDATE_GOLDEN=1.
"""

import json
import os
import re
import tempfile
import uuid
from pathlib import Path

import pandas as pd
import pytest

from conftest import LOCAL_PRI, LOCAL_PUB, set_project_access
from isaura.index import BloomIndex
from isaura.const import ACCESS_FILE, CATALOG_FILE, INDEX_FILE, INDEX_SQLITE_FILE
from isaura.errors import IsauraError
from isaura.write import IsauraWriter
from isaura.read import IsauraReader
from isaura.transfer import IsauraCopy, IsauraPush
from isaura.admin import IsauraMolRemover
from isaura.utils import get_base

NARROW, WIDE = "eosnarw", "eoswide"
CLOUD_PUB = "isaura-public"  # push's hardcoded destination
GOLDEN = Path(__file__).parent / "golden"


# --- Data ---------------------------------------------------------------------------------------
def mol(i):
  return f"MOL{i:04d}"


def narrow_rows(ids, shift=0.0):
  """3 outputs: float with blanks, integer with blanks (so pandas holds it as float), string."""
  return pd.DataFrame([
    {
      "key": f"key{i:04d}",
      "input": mol(i),
      "score": float("nan") if i % 7 == 3 else i / 10 + shift,
      "count": None if i % 13 == 4 else i * 3,
      "label": "" if i % 11 == 5 else f"L{i % 4}",
    }
    for i in ids
  ])


def wide_rows(ids, shift=0.0):
  """120 float outputs, one blank cell every 7th molecule."""
  rows = []
  for i in ids:
    row = {"key": f"key{i:04d}", "input": mol(i)}
    for j in range(120):
      row[f"f{j:03d}"] = (i * 1000 + j) / 10 + shift
    if i % 7 == 3:
      row["f005"] = float("nan")
    rows.append(row)
  return pd.DataFrame(rows)


KINDS = [pytest.param(NARROW, narrow_rows, id="narrow"), pytest.param(WIDE, wide_rows, id="wide")]


# --- Helpers ------------------------------------------------------------------------------------
def write(model, version, bucket, df):
  with IsauraWriter(input_csv=None, model_id=model, model_version=version, bucket=bucket) as w:
    w.write(df=df, show_progress=False)


def read(model, version, bucket, inputs):
  with IsauraReader(
    model_id=model, model_version=version, input_csv=None, approximate=False, bucket=bucket
  ) as r:
    return r.read(df=pd.DataFrame({"input": inputs}))


def seen(store, bucket, model, version, inputs):
  """Which inputs the stored Bloom filter claims."""
  with tempfile.TemporaryDirectory() as d:
    bi = BloomIndex(store, bucket, get_base(model, version), d)
    return {i for i in inputs if bi.seen(i)}


def catalog_entries(store, bucket, model, version):
  with tempfile.TemporaryDirectory() as d:
    local = os.path.join(d, CATALOG_FILE)
    store.download_file(bucket, f"{get_base(model, version)}/{CATALOG_FILE}", local)
    with open(local) as f:
      return json.load(f)["entries"]


def check_golden(name, df):
  csv_path, types_path = GOLDEN / f"{name}.csv", GOLDEN / f"{name}.dtypes.json"
  text = df.to_csv(index=False, lineterminator="\n")
  types = {c: str(t) for c, t in df.dtypes.items()}
  if os.getenv("ISAURA_UPDATE_GOLDEN"):
    GOLDEN.mkdir(exist_ok=True)
    csv_path.write_text(text)
    types_path.write_text(json.dumps(types, indent=1) + "\n")
  assert types == json.loads(types_path.read_text()), "column dtypes changed"
  assert text == csv_path.read_text(), "read output changed (values, blanks, order or formatting)"


# --- Golden round trip --------------------------------------------------------------------------
@pytest.mark.parametrize("model,rows", KINDS)
def test_golden_round_trip(project, model, rows):
  b, v = project["bucket"], project["version"]
  write(model, v, b, rows(range(0, 30)))
  # Second session (the ersilia pattern); 25-29 are already stored, so their new values are skipped.
  write(model, v, b, rows(range(25, 45), shift=1000))
  query = [mol(i) for i in (44, 3, 3, 0, 27, 12, 44, 31, 7, 5, 4, 26)]
  out = read(model, v, b, query)
  assert list(out["input"]) == query, "rows must come back in input order, repeats included"
  check_golden(f"{model}_read", out)
  assert catalog_entries(project["store"], b, model, v) == 45


# --- Read contract (C3, C4): one row per input, in input order, blanks for misses ---------------
READ_MODES = [
  pytest.param(NARROW, narrow_rows, False, id="narrow-duckdb"),
  pytest.param(NARROW, narrow_rows, True, id="narrow-stream"),
  pytest.param(WIDE, wide_rows, False, id="wide"),
]


def capture_warnings(monkeypatch):
  from isaura.logging import logger

  warns = []
  monkeypatch.setattr(logger, "warning", warns.append)
  return warns


def force_stream(monkeypatch, on):
  import isaura.read

  if on:
    monkeypatch.setattr(isaura.read, "STREAM_PARQUET_THRESHOLD", 1)


def assert_blank_rows(out, rows, query, blanks):
  assert list(out["input"]) == query
  for i, q in enumerate(query):
    row = out.iloc[i]
    if q in blanks:
      assert row.drop("input").isna().all(), f"row {i} ({q}) should be blank"
    else:
      assert row["key"] == f"key{int(q[3:]):04d}"
  assert list(out.columns) == list(rows([0]).columns)


@pytest.mark.parametrize("model,rows,stream", READ_MODES)
def test_c4_unstored_molecules_read_as_blank_rows_with_one_warning(project, monkeypatch, model, rows, stream):
  b, v = project["bucket"], project["version"]
  write(model, v, b, rows(range(5)))
  force_stream(monkeypatch, stream)
  warns = capture_warnings(monkeypatch)
  query = [mol(1), "NOT_STORED", mol(0), "NOT_STORED", mol(1), "ALSO_MISSING"]
  out = read(model, v, b, query)
  assert_blank_rows(out, rows, query, {"NOT_STORED", "ALSO_MISSING"})
  assert len(warns) == 1 and "2 of 4 molecules are not stored" in warns[0] and "NOT_STORED" in warns[0]
  # Only unstored molecules: still one blank row each, with the model's columns.
  out = read(model, v, b, ["NOT_STORED", "ALSO_MISSING"])
  assert_blank_rows(out, rows, ["NOT_STORED", "ALSO_MISSING"], {"NOT_STORED", "ALSO_MISSING"})


def test_streamed_read_when_the_first_chunk_has_only_blank_text(project, monkeypatch):
  """A text column blank in every row of the first chunk, with text in the second, reads back whole."""
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(5)).assign(label=None))
  write(NARROW, v, b, narrow_rows(range(6, 10)))
  force_stream(monkeypatch, True)
  out = read(NARROW, v, b, [mol(8), mol(1), mol(6)])
  assert list(out["input"]) == [mol(8), mol(1), mol(6)]
  assert out["label"].iloc[0] == "L0" and pd.isna(out["label"].iloc[1]) and out["label"].iloc[2] == "L2"


@pytest.mark.parametrize("model,rows,stream", READ_MODES)
def test_c3_molecule_in_bloom_without_row_is_padded_and_reported(project, monkeypatch, model, rows, stream):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(5)))
  with tempfile.TemporaryDirectory() as d:  # the filter claims GHOST, no chunk holds it
    bi = BloomIndex(store, b, get_base(model, v), d)
    bi.register("GHOST")
    bi.persist()
  force_stream(monkeypatch, stream)
  warns = capture_warnings(monkeypatch)
  query = [mol(2), "GHOST", mol(0)]
  assert_blank_rows(read(model, v, b, query), rows, query, {"GHOST"})
  assert len(warns) == 1 and "1 molecules are marked as stored" in warns[0] and "GHOST" in warns[0]
  # ordered=False (pull) yields found rows only, never a blank row.
  with IsauraReader(model_id=model, model_version=v, input_csv=None, approximate=False, bucket=b) as r:
    found = pd.concat(list(r.read_batched(df=pd.DataFrame({"input": query}), ordered=False)))
  assert sorted(found["input"]) == [mol(0), mol(2)]


def test_c3_duplicate_stored_row_returns_one_row_per_input(project):
  import pyarrow.parquet as pq

  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(5)))
  chunk = next(o["Key"] for o in store.list_keys(b, f"{get_base(NARROW, v)}/") if o["Key"].endswith(".parquet"))
  with tempfile.TemporaryDirectory() as d:  # a second chunk holding another copy of MOL0001
    local = os.path.join(d, "c.parquet")
    store.download_file(b, chunk, local)
    t = pq.read_table(local)
    pq.write_table(t.filter(pd.Series(t.column("input").to_pylist()).eq(mol(1)).to_numpy()), local)
    store.upload_file(local, b, later_chunk_key(chunk))
  query = [mol(1), mol(0), mol(1)]
  out = read(NARROW, v, b, query)
  assert list(out["input"]) == query
  assert list(out["key"]) == ["key0001", "key0000", "key0001"]


@pytest.mark.parametrize("model,rows,stream", [p for p in READ_MODES if p.id != "narrow-duckdb"])
@pytest.mark.parametrize("failures,ok", [(2, True), (99, False)], ids=["recovers", "fails"])
def test_c3_failed_chunk_download_is_retried_then_fails_the_read(
  project, monkeypatch, model, rows, stream, failures, ok
):
  import isaura.stream
  from isaura.storage import MinioStore

  b, v = project["bucket"], project["version"]
  write(model, v, b, rows(range(5)))
  query = [mol(3), mol(0)]
  force_stream(monkeypatch, stream)
  before = read(model, v, b, query)
  monkeypatch.setattr(isaura.stream, "DOWNLOAD_BACKOFF", 0)
  real, calls = MinioStore.download_file, []

  def flaky(self, bucket, key, local):
    if "/chunk_" in key and len(calls) < failures:
      calls.append(key)
      raise RuntimeError("simulated download failure")
    return real(self, bucket, key, local)

  monkeypatch.setattr(MinioStore, "download_file", flaky)
  if ok:
    pd.testing.assert_frame_equal(read(model, v, b, query), before)
    assert len(calls) == 2
  else:
    with pytest.raises(IsauraError, match="simulated download failure"):
      read(model, v, b, query)
    assert len(calls) == isaura.stream.DOWNLOAD_RETRIES + 1


@pytest.mark.parametrize("model,rows", KINDS)
def test_c4_pull_skips_unstored_molecules(project, monkeypatch, tmp_path, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(4)))
  dst = f"proj-{uuid.uuid4().hex[:10]}"
  store.ensure_bucket(dst)
  warns = capture_warnings(monkeypatch)
  added = pull_from(monkeypatch, b, model, v, dst, [mol(i) for i in range(4)] + ["NOT_STORED"], tmp_path)
  assert added == 4
  assert catalog_entries(store, dst, model, v) == 4
  assert not seen(store, dst, model, v, ["NOT_STORED"])
  assert any("NOT_STORED" in w and "skipped" in w for w in warns)


# --- Strict types -------------------------------------------------------------------------------
def test_bad_value_in_float_column_fails_and_stores_nothing(project):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(5)))
  bad = narrow_rows(range(5, 10))
  bad["score"] = bad["score"].astype(object)
  bad.loc[bad.index[2], "score"] = "not-a-number"
  with pytest.raises(ValueError, match="failed to cast"):
    write(NARROW, v, b, bad)
  assert not seen(store, b, NARROW, v, [mol(i) for i in range(5, 10)])
  assert catalog_entries(store, b, NARROW, v) == 5
  assert len(read(NARROW, v, b, [mol(i) for i in range(5)])) == 5


@pytest.mark.parametrize(
  "counts",
  [pd.Series(["535.0", "7", "12"], dtype=object), pd.Series([535.0, 7.0, 12.0])],
  ids=["text", "float"],
)
def test_integer_column_accepts_whole_numbers(project, counts):
  b, v = project["bucket"], project["version"]
  df = narrow_rows(range(3))
  df["count"] = counts
  write(NARROW, v, b, df)
  out = read(NARROW, v, b, [mol(i) for i in range(3)])
  assert list(out["count"]) == [535, 7, 12]
  assert pd.api.types.is_integer_dtype(out["count"])


def test_integer_column_rejects_fractions(project):
  b, v = project["bucket"], project["version"]
  df = narrow_rows(range(3))
  df["count"] = pd.Series(["535.5", 7, 12], dtype=object)
  with pytest.raises(ValueError, match="failed to cast"):
    write(NARROW, v, b, df)


# --- persist ------------------------------------------------------------------------------------
def stored_index_keys(store, bucket, model, version):
  """Molecules listed in the model's stored index.sqlite, as it is."""
  import sqlite3

  with tempfile.TemporaryDirectory() as d:
    local = os.path.join(d, INDEX_SQLITE_FILE)
    store.download_file(bucket, f"{get_base(model, version)}/{INDEX_SQLITE_FILE}", local)
    conn = sqlite3.connect(local)
    keys = {r[0] for r in conn.execute("SELECT key FROM loc")}
    conn.close()
  return keys


def model_files(store, bucket, model, version):
  """Names of the model's metadata files (everything but its chunks)."""
  keys = [o["Key"] for o in store.list_keys(bucket, f"{get_base(model, version)}/")]
  return {k.rsplit("/", 1)[-1] for k in keys if not k.endswith(".parquet")}


def put_json(store, bucket, key, value):
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump(value, f)
  store.upload_file(f.name, bucket, key)
  os.remove(f.name)


def put_old_tags(store, bucket, model, version, tags):
  """A model-level access.json, as isaura wrote it before WS5.2."""
  put_json(store, bucket, f"{get_base(model, version)}/{ACCESS_FILE}",
           [{"input": m, "access": a} for m, a in tags.items()])


def persist(model, version, bucket):
  with IsauraCopy(model_id=model, model_version=version, bucket=bucket) as c:
    return c.copy()


def persist_mixed_project(project, model, rows):
  """Persist a project from before WS5.2 whose old tags mix 10 public and 10 private molecules."""
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(20)))
  public, private = [mol(i) for i in range(10)], [mol(i) for i in range(10, 20)]
  put_old_tags(store, b, model, v, {**dict.fromkeys(public, "public"), **dict.fromkeys(private, "private")})
  return public, private, persist(model, v, b)


@pytest.mark.parametrize("model,rows", KINDS)
def test_persist_routes_public_and_private_molecules(project, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  public, private, (n_private, n_public) = persist_mixed_project(project, model, rows)
  assert (n_private, n_public) == (10, 10)

  assert seen(store, LOCAL_PUB, model, v, public + private) == set(public)
  assert seen(store, LOCAL_PRI, model, v, public + private) == set(private)
  pd.testing.assert_frame_equal(read(model, v, LOCAL_PUB, public), read(model, v, b, public))
  pd.testing.assert_frame_equal(read(model, v, LOCAL_PRI, private), read(model, v, b, private))


@pytest.mark.parametrize("model,rows", KINDS)
@pytest.mark.parametrize("level", ["public", "private"])
def test_ws5_persist_follows_the_project_level(project, model, rows, level):
  b, v, store = project["bucket"], project["version"], project["store"]
  set_project_access(store, b, level)
  write(model, v, b, rows(range(6)))
  assert model_files(store, b, model, v) == {"bloom.pkl", INDEX_SQLITE_FILE, CATALOG_FILE}  # no tags, no index.json
  assert persist(model, v, b) == ((6, 0) if level == "private" else (0, 6))
  everything = [mol(i) for i in range(6)]
  yes, no = (LOCAL_PRI, LOCAL_PUB) if level == "private" else (LOCAL_PUB, LOCAL_PRI)
  assert seen(store, yes, model, v, everything) == set(everything)
  assert seen(store, no, model, v, everything) == set()
  assert ACCESS_FILE not in model_files(store, yes, model, v)


@pytest.mark.parametrize("model,rows", KINDS)
def test_ws5_old_tags_win_and_unlisted_molecules_follow_the_project(project, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  set_project_access(store, b, "private")
  write(model, v, b, rows(range(6)))
  put_old_tags(store, b, model, v, {mol(0): "public", mol(1): "private"})
  assert persist(model, v, b) == (5, 1)
  everything = [mol(i) for i in range(6)]
  assert seen(store, LOCAL_PUB, model, v, everything) == {mol(0)}
  assert seen(store, LOCAL_PRI, model, v, everything) == set(everything[1:])


@pytest.mark.parametrize("problem", ["unreadable", "corrupt", "not-a-list"])
def test_ws5_persist_stops_when_old_tags_cannot_be_read(project, monkeypatch, problem):
  # Guessing the project level here could publish a molecule tagged private.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(3)))
  key = f"{get_base(NARROW, v)}/{ACCESS_FILE}"
  if problem == "corrupt":
    store.client.put_object(Bucket=b, Key=key, Body=b"[{")
  else:
    put_json(store, b, key, {} if problem == "not-a-list" else [{"input": mol(0), "access": "private"}])
  if problem == "unreadable":
    fail_downloads(monkeypatch, b, key)
  with pytest.raises(Exception):
    persist(NARROW, v, b)
  assert not seen(store, LOCAL_PUB, NARROW, v, [mol(i) for i in range(3)])


def test_ws5_removed_molecule_loses_its_old_tag(project, tmp_path):
  # Removed, then written again into what is now a private project: the old "public" tag must not count.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(4)))
  put_old_tags(store, b, NARROW, v, {mol(i): "public" for i in range(4)})
  assert remove_mols(NARROW, v, b, [2], tmp_path) == (1, 0)
  set_project_access(store, b, "private")
  write(NARROW, v, b, narrow_rows([2]))
  assert persist(NARROW, v, b) == (1, 3)
  assert seen(store, LOCAL_PUB, NARROW, v, [mol(2)]) == set()


def test_ws5_persist_of_an_absent_model_says_so(project):
  with pytest.raises(IsauraError, match="No stored data"):
    persist(NARROW, project["version"], project["bucket"])


def make_legacy_narrow(store, bucket, version, ids):
  """A narrow model as isaura 2.4.x left it: index.json, no index.sqlite."""
  base = get_base(NARROW, version)
  store.client.delete_object(Bucket=bucket, Key=f"{base}/{INDEX_SQLITE_FILE}")
  put_json(store, bucket, f"{base}/{INDEX_FILE}", {mol(i): [1, 1] for i in ids})


def test_ws5_legacy_narrow_model_works_and_its_next_write_upgrades_it(project, tmp_path):
  from isaura.admin import IsauraInspect

  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(5)))
  make_legacy_narrow(store, b, v, range(5))
  old = [mol(i) for i in range(5)]
  assert list(read(NARROW, v, b, old)["key"]) == [f"key{i:04d}" for i in range(5)]
  insp = IsauraInspect(project_name=b)
  assert set(insp.load_index(b, NARROW, v)) == set(old)  # from index.json
  assert persist(NARROW, v, b) == (0, 5)  # molecules listed from the chunk files
  write(NARROW, v, b, narrow_rows(range(5, 8)))
  assert model_files(store, b, NARROW, v) == {"bloom.pkl", INDEX_SQLITE_FILE, CATALOG_FILE}
  stored, truth = index_locations(store, b, NARROW, v)
  assert stored == truth and set(stored) == {mol(i) for i in range(8)}
  assert set(insp.load_index(b, NARROW, v)) == set(stored)
  assert catalog_entries(store, b, NARROW, v) == 8


def test_ws5_narrow_index_has_exact_row_groups(project, monkeypatch):
  # Several row groups per chunk and several chunks: every location matches the stored files.
  monkeypatch.setattr("isaura.write.chunk_write_batch_rows", lambda dim: 4)
  b, v, store = project["bucket"], project["version"], project["store"]
  with IsauraWriter(input_csv=None, model_id=NARROW, model_version=v, bucket=b) as w:
    w.max_rows = w.chunk_state.max_rows = 10
    w.write(df=narrow_rows(range(23)), show_progress=False)
  stored, truth = index_locations(store, b, NARROW, v)
  assert stored == truth and len(stored) == 23
  assert len({c for c, _ in stored.values()}) == 3 and {g for _, g in stored.values()} == {0, 1, 2}


def index_layout(store, bucket, model, version, edit=None):
  """(loc table SQL, names of extra indexes) of the stored index.sqlite; edit(conn) changes it first."""
  import sqlite3

  key = f"{get_base(model, version)}/{INDEX_SQLITE_FILE}"
  with tempfile.TemporaryDirectory() as d:
    local = os.path.join(d, INDEX_SQLITE_FILE)
    store.download_file(bucket, key, local)
    conn = sqlite3.connect(local)
    if edit is not None:
      edit(conn)
      conn.commit()
    sql = dict(conn.execute("SELECT name, sql FROM sqlite_master WHERE type='table'"))["loc"]
    extra = [r[0] for r in conn.execute("SELECT name FROM sqlite_master WHERE type='index' AND sql IS NOT NULL")]
    conn.close()
    if edit is not None:
      store.upload_file(local, bucket, key)
  return sql, extra


@pytest.mark.parametrize("model,rows", KINDS)
def test_ws5_index_stores_each_name_once_and_converts_older_ones(project, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(6)))
  sql, extra = index_layout(store, b, model, v)
  assert "WITHOUT ROWID" in sql and extra == []

  def older(conn):  # the layout before WS5.3, with a blank name as old files may hold
    conn.execute("CREATE TABLE t AS SELECT * FROM loc")
    conn.execute("DROP TABLE loc")
    conn.execute("CREATE TABLE loc (key TEXT, chunk INTEGER, rg INTEGER)")
    conn.execute("INSERT INTO loc SELECT * FROM t")
    conn.execute("INSERT INTO loc VALUES (NULL, 1, 0)")
    conn.execute("DROP TABLE t")
    conn.execute("CREATE UNIQUE INDEX idx_loc_key ON loc(key)")

  assert index_layout(store, b, model, v, edit=older)[1] == ["idx_loc_key"]
  asked = [mol(i) for i in (4, 0, 2)]
  assert list(read(model, v, b, asked)["key"]) == ["key0004", "key0000", "key0002"]  # still readable
  write(model, v, b, rows(range(6, 9)))
  sql, extra = index_layout(store, b, model, v)
  assert "WITHOUT ROWID" in sql and extra == []
  stored, _ = index_locations(store, b, model, v, complete=False)
  assert set(stored) == {mol(i) for i in range(9)}


@pytest.mark.parametrize("model,rows", KINDS)
def test_ws5_push_merges_the_remote_index(s3, fake_models, monkeypatch, model, rows):
  # Two machines push to one model: the remote index lists both, at their true locations.
  import isaura.transfer

  v, machine2 = _unique_version(), f"machine2-{uuid.uuid4().hex[:8]}"
  write(model, v, LOCAL_PUB, rows(range(8)))
  put_old_tags(s3, LOCAL_PUB, model, v, {mol(0): "public"})
  IsauraPush(model, v, LOCAL_PUB).push()
  s3.ensure_bucket(machine2)
  with monkeypatch.context() as m:
    m.setattr(isaura.transfer, "PUB", machine2)
    write(model, v, machine2, rows(range(8, 12)))
    IsauraPush(model, v, machine2).push()
  IsauraPush(model, v, LOCAL_PUB).push()  # pushing the same chunks again changes nothing
  stored, truth = index_locations(s3, CLOUD_PUB, model, v)
  assert stored == truth and set(stored) == {mol(i) for i in range(12)}
  assert model_files(s3, CLOUD_PUB, model, v) == {"bloom.pkl", INDEX_SQLITE_FILE, CATALOG_FILE}
  assert catalog_entries(s3, CLOUD_PUB, model, v) == 12


def test_ws5_push_replacing_a_remote_chunk_drops_its_old_locations(s3, fake_models):
  # Chunk numbers of 2.4.x (1, 2, ...) can repeat across machines: the pushed file replaces the remote one.
  v = _unique_version()
  base = get_base(WIDE, v)

  def renamed_push(ids):
    write(WIDE, v, LOCAL_PUB, wide_rows(ids))
    old = chunk_keys(s3, LOCAL_PUB, WIDE, v)[0]
    new = f"{old.rsplit('/', 1)[0]}/chunk_1.parquet"
    s3.client.copy_object(Bucket=LOCAL_PUB, Key=new, CopySource={"Bucket": LOCAL_PUB, "Key": old})
    for k in (old, f"{base}/{INDEX_SQLITE_FILE}"):
      s3.client.delete_object(Bucket=LOCAL_PUB, Key=k)
    IsauraPush(WIDE, v, LOCAL_PUB).push()
    for o in list(s3.list_keys(LOCAL_PUB, f"{base}/")):
      s3.client.delete_object(Bucket=LOCAL_PUB, Key=o["Key"])

  renamed_push(range(5))
  renamed_push(range(5, 9))
  stored, truth = index_locations(s3, CLOUD_PUB, WIDE, v)
  assert stored == truth and set(stored) == {mol(i) for i in range(5, 9)}


@pytest.mark.parametrize("model,rows", KINDS)
def test_persist_keeps_each_bucket_index_to_its_own_molecules(project, model, rows):
  v, store = project["version"], project["store"]
  public, private, _ = persist_mixed_project(project, model, rows)
  assert stored_index_keys(store, LOCAL_PUB, model, v) == set(public), "public index lists other molecules"
  assert stored_index_keys(store, LOCAL_PRI, model, v) == set(private), "private index lists other molecules"


# --- remove -------------------------------------------------------------------------------------
@pytest.mark.parametrize("model,rows", KINDS)
def test_remove_then_read(project, model, rows, tmp_path):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(20)))
  gone = [2, 5, 11]
  keep = [mol(i) for i in range(20) if i not in gone]
  before = read(model, v, b, keep)
  first_col = before.columns[2]  # first output column (after key, input)
  old_values = read(model, v, b, [mol(i) for i in gone])[first_col]

  csv_path = tmp_path / "remove.csv"
  pd.DataFrame({"input": [mol(i) for i in gone] + ["NOT_STORED"]}).to_csv(csv_path, index=False)
  with IsauraMolRemover(model_id=model, model_version=v, bucket=b, input_csv=str(csv_path)) as r:
    assert r.remove(show_progress=False) == (3, 1)

  pd.testing.assert_frame_equal(read(model, v, b, keep), before)
  assert not seen(store, b, model, v, [mol(i) for i in gone]), "Bloom filter still claims removed molecules"
  assert catalog_entries(store, b, model, v) == 17
  # Removed molecules can be written again (not skipped as duplicates).
  write(model, v, b, rows(gone, shift=500))
  again = read(model, v, b, [mol(i) for i in gone])
  assert list(again["input"]) == [mol(i) for i in gone]
  assert (again[first_col] - old_values).round(3).tolist() == [500.0] * len(gone), "new values must be stored"
  assert catalog_entries(store, b, model, v) == 20


# --- push ---------------------------------------------------------------------------------------
def _unique_version():
  return f"v{os.urandom(4).hex()}"


@pytest.mark.parametrize("model,rows", KINDS)
def test_two_pushes_of_different_molecules_keep_both(s3, fake_models, model, rows):
  v = _unique_version()
  write(model, v, LOCAL_PUB, rows(range(0, 15)))
  IsauraPush(model, v, LOCAL_PUB).push()
  write(model, v, LOCAL_PUB, rows(range(15, 30)))
  IsauraPush(model, v, LOCAL_PUB).push()

  everything = [mol(i) for i in range(30)]
  pd.testing.assert_frame_equal(read(model, v, CLOUD_PUB, everything), read(model, v, LOCAL_PUB, everything))
  assert catalog_entries(s3, CLOUD_PUB, model, v) == 30


@pytest.mark.parametrize("model,rows", KINDS)
def test_pushes_from_two_machines_keep_both(s3, fake_models, monkeypatch, model, rows):
  """P8: each machine names its chunks uniquely, so the second push cannot overwrite the first."""
  import isaura.transfer

  v = _unique_version()
  write(model, v, LOCAL_PUB, rows(range(0, 15)))
  IsauraPush(model, v, LOCAL_PUB).push()

  machine2 = "test-machine2-public"
  s3.ensure_bucket(machine2)
  monkeypatch.setattr(isaura.transfer, "PUB", machine2)
  write(model, v, machine2, rows(range(15, 30)))
  IsauraPush(model, v, machine2).push()

  first, second = [mol(i) for i in range(15)], [mol(i) for i in range(15, 30)]
  pd.testing.assert_frame_equal(read(model, v, CLOUD_PUB, first), read(model, v, LOCAL_PUB, first))
  pd.testing.assert_frame_equal(read(model, v, CLOUD_PUB, second), read(model, v, machine2, second))
  cloud_chunks = [o["Key"] for o in s3.list_keys(CLOUD_PUB, f"{get_base(model, v)}/") if o["Key"].endswith(".parquet")]
  assert len(cloud_chunks) == len(set(cloud_chunks)) >= 2


# --- Workstream 2 fixes -------------------------------------------------------------------------
def stored_bytes(store, bucket, key):
  return store.client.get_object(Bucket=bucket, Key=key)["Body"].read()


def fail_downloads(monkeypatch, bucket, suffix):
  """Make MinioStore downloads of `bucket/*suffix` fail with a server error (not a 404)."""
  from botocore.exceptions import ClientError

  from isaura.storage import MinioStore

  real = MinioStore.download_file

  def broken(self, b, key, local):
    if b == bucket and key.endswith(suffix):
      raise ClientError({"Error": {"Code": "500", "Message": "Internal Server Error"}}, "HeadObject")
    return real(self, b, key, local)

  monkeypatch.setattr(MinioStore, "download_file", broken)


def fail_uploads(monkeypatch, suffix):
  from isaura.storage import MinioStore

  real = MinioStore.upload_file

  def broken(self, local, b, key, extra_args=None):
    if key.endswith(suffix):
      raise RuntimeError(f"simulated upload failure for {key}")
    return real(self, local, b, key, extra_args)

  monkeypatch.setattr(MinioStore, "upload_file", broken)
  return lambda: monkeypatch.setattr(MinioStore, "upload_file", real)


def fail_chunk_uploads_from(monkeypatch, n):
  """Fail the n-th chunk file upload of this test and every later one (chunk names are unique, P8)."""
  from isaura.storage import MinioStore

  real, count = MinioStore.upload_file, {"chunks": 0}

  def broken(self, local, b, key, extra_args=None):
    if "/chunk_" in key and key.endswith(".parquet"):
      count["chunks"] += 1
      if count["chunks"] >= n:
        raise RuntimeError(f"simulated upload failure for {key}")
    return real(self, local, b, key, extra_args)

  monkeypatch.setattr(MinioStore, "upload_file", broken)
  return lambda: monkeypatch.setattr(MinioStore, "upload_file", real)


def later_chunk_key(key):
  """A chunk key that sorts after `key` (reads take the first stored copy in chunk order)."""
  head, idx = key.rsplit("/chunk_", 1)
  return f"{head}/chunk_{int(idx.split('.')[0]) + 1}.parquet"


@pytest.mark.parametrize("model,rows,stored", [
  pytest.param(NARROW, narrow_rows, "bloom.pkl", id="narrow-bloom"),
  pytest.param(NARROW, narrow_rows, "index.sqlite", id="narrow-index"),
  pytest.param(WIDE, wide_rows, "index.sqlite", id="wide-index"),
  pytest.param(WIDE, wide_rows, "bloom.pkl", id="wide-bloom"),
])
def test_p6_write_aborts_when_stored_file_is_unreadable(project, monkeypatch, model, rows, stored):
  # P6: a non-404 download error must abort, never start from empty and overwrite the real file.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(5)))
  key = f"{get_base(model, v)}/{stored}"
  before = stored_bytes(store, b, key)
  fail_downloads(monkeypatch, b, key)
  with pytest.raises(Exception, match="500|Internal"):
    write(model, v, b, rows(range(5, 10)))
  assert stored_bytes(store, b, key) == before


@pytest.mark.parametrize("model,rows", KINDS)
def test_p6_push_aborts_when_cloud_bloom_is_unreadable(s3, fake_models, monkeypatch, model, rows):
  v = _unique_version()
  write(model, v, LOCAL_PUB, rows(range(0, 5)))
  IsauraPush(model, v, LOCAL_PUB).push()
  key = f"{get_base(model, v)}/bloom.pkl"
  before = stored_bytes(s3, CLOUD_PUB, key)
  write(model, v, LOCAL_PUB, rows(range(5, 10)))
  fail_downloads(monkeypatch, CLOUD_PUB, key)
  with pytest.raises(Exception, match="500|Internal"):
    IsauraPush(model, v, LOCAL_PUB).push()
  assert stored_bytes(s3, CLOUD_PUB, key) == before, "cloud bloom was overwritten"


@pytest.mark.parametrize("model,rows", KINDS)
def test_p9_bloom_never_claims_rows_whose_chunk_failed_to_upload(project, monkeypatch, model, rows):
  # P9: the first chunk uploads, the second fails; the stored filter may claim the first's molecules only.
  import isaura.index
  import isaura.write

  b, v, store = project["bucket"], project["version"], project["store"]
  monkeypatch.setattr(isaura.index, "CHECKPOINT_EVERY", 3, raising=False)  # old per-register checkpoint
  monkeypatch.setattr(isaura.write, "WRITE_INPUT_CHUNK_ROWS", 4)  # one flush per 4 input rows

  def calibrate(self, table):  # wide: 4-row chunks of 2-row row groups
    self._calibrated, self.max_rows, self.write_batch_rows = True, 4, 2
    self.pq_wt_kw["row_group_size"] = 2

  monkeypatch.setattr(isaura.write.ChunkState, "_calibrate", calibrate)
  everything = [mol(i) for i in range(12)]
  with IsauraWriter(input_csv=None, model_id=model, model_version=v, bucket=b) as w:
    w.max_rows = w.chunk_state.max_rows = 4
    heal = fail_chunk_uploads_from(monkeypatch, 2)
    with pytest.raises(RuntimeError, match="simulated"):
      w.write(df=rows(range(12)), show_progress=False)
  assert seen(store, b, model, v, everything) == set(everything[:4])

  # A retry stores the rest once, without duplicating the first chunk's molecules.
  heal()
  write(model, v, b, rows(range(12)))
  assert catalog_entries(store, b, model, v) == 12
  assert list(read(model, v, b, everything)["input"]) == everything


def test_p3_copy_refuses_unknown_access_tag(project):
  # P3: an unknown tag must stop persist, not send the molecule to the public bucket.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(4)))
  tags = [{"input": mol(0), "access": "public"}, {"input": mol(1), "access": "pubic"},
          {"input": mol(2), "access": None}, {"input": mol(3), "access": "private"}]
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump(tags, f)
  store.upload_file(f.name, b, f"{get_base(NARROW, v)}/{ACCESS_FILE}")
  os.remove(f.name)
  with IsauraCopy(model_id=NARROW, model_version=v, bucket=b) as c:
    with pytest.raises(ValueError, match="2 molecule"):
      c.copy()
  everything = [mol(i) for i in range(4)]
  assert not seen(store, LOCAL_PUB, NARROW, v, everything)
  assert not seen(store, LOCAL_PRI, NARROW, v, everything)


def test_p3_copy_accepts_padded_private_tag(project):
  b, v, store = project["bucket"], project["version"], project["store"]
  set_project_access(store, b, " Private ")
  write(NARROW, v, b, narrow_rows(range(3)))
  with IsauraCopy(model_id=NARROW, model_version=v, bucket=b) as c:
    assert c.copy() == (3, 0)
  assert seen(store, LOCAL_PRI, NARROW, v, [mol(i) for i in range(3)]) == {mol(i) for i in range(3)}


@pytest.mark.parametrize("content", ['{"access": "secret"}', "{}", "not json"], ids=["unknown", "missing", "corrupt"])
def test_p3_writer_refuses_bad_project_access_file(project, content):
  b, v, store = project["bucket"], project["version"], project["store"]
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    f.write(content)
  store.upload_file(f.name, b, ACCESS_FILE)
  os.remove(f.name)
  with pytest.raises(ValueError):
    write(NARROW, v, b, narrow_rows(range(3)))


def test_p3_writer_project_access_file_unreadable_or_absent(project, monkeypatch):
  b, v, store = project["bucket"], project["version"], project["store"]
  store.client.delete_object(Bucket=b, Key=ACCESS_FILE)
  with IsauraWriter(input_csv=None, model_id=NARROW, model_version=v, bucket=b) as w:
    assert w.access == "public", "a project without access.json stays public"
  set_project_access(store, b, "private")
  fail_downloads(monkeypatch, b, ACCESS_FILE)
  with pytest.raises(Exception, match="500|Internal"):
    IsauraWriter(input_csv=None, model_id=NARROW, model_version=v, bucket=b)


# --- Input handling (C1, C2) --------------------------------------------------------------------
@pytest.mark.parametrize("model,rows", KINDS)
def test_c1_padded_input_is_stored_stripped_and_readable(project, model, rows):
  b, v = project["bucket"], project["version"]
  df = rows(range(3))
  df.loc[0, "input"] = f"  {mol(0)} "
  write(model, v, b, df)
  out = read(model, v, b, [mol(0)])
  assert list(out["input"]) == [mol(0)]
  assert out.iloc[0]["key"] == "key0000"  # the stored row, not a blank one


def test_c2_frame_without_molecule_column_raises_and_stores_nothing(project):
  b, v, store = project["bucket"], project["version"], project["store"]
  bad = narrow_rows(range(5)).rename(columns={"input": "molecule"})
  with pytest.raises(ValueError, match="no 'input' or 'smiles' column.*molecule"):
    write(NARROW, v, b, bad)
  assert list(store.list_keys(b, f"{get_base(NARROW, v)}/")) == []


@pytest.mark.parametrize("model,rows", KINDS)
def test_c2_empty_inputs_are_dropped_not_stored_as_text(project, model, rows, capsys):
  b, v, store = project["bucket"], project["version"], project["store"]
  df = rows(range(4)).astype({"input": object})
  df.loc[1, "input"] = float("nan")
  df.loc[2, "input"] = None
  write(model, v, b, df)
  assert seen(store, b, model, v, ["nan", "None"]) == set()
  assert catalog_entries(store, b, model, v) == 2
  assert set(stored_index_keys(store, b, model, v)) == {mol(0), mol(3)}
  out = " ".join(re.sub(r"\x1b\[[0-9;]*m", "", capsys.readouterr().out).split())
  assert "2 blank inputs skipped" in out and "duplicates" not in out


# --- Inspect and stats (C16, C12) ---------------------------------------------------------------
def test_c16_inspect_and_stats_keep_v1_and_v10_apart(project):
  from isaura.admin import IsauraInspect, IsauraStat
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  write(NARROW, v + "0", b, narrow_rows(range(3, 9)))  # "v…0" starts with "v…"
  insp = IsauraInspect(model_id=NARROW, model_version=v, project_name=b)
  own = chunk_keys(project["store"], b, NARROW, v)
  assert own and not set(own) & set(chunk_keys(project["store"], b, NARROW, v + "0"))
  assert [m["chunks"] for m in insp.inspect_models(b)] == [len(own)]
  chunks = IsauraStat(project_name=b).insp.model_listing(b)[(NARROW, v)]["chunks"]
  assert sorted(k for k, _ in chunks) == sorted(own)


def _inspect_inputs(bucket, model, version, tmp_path, header, inputs):
  from isaura.admin import IsauraInspect
  csv_in = tmp_path / "in.csv"
  pd.DataFrame({header: inputs}).to_csv(csv_in, index=False)
  insp = IsauraInspect(model_id=model, model_version=version, project_name=bucket)
  return list(insp.inspect_inputs(str(csv_in))["input"])


@pytest.mark.parametrize("header", ["input", "smiles"])
def test_c12_inspect_accepts_input_or_smiles_header(project, tmp_path, header):
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  assert _inspect_inputs(b, NARROW, v, tmp_path, header, [mol(2), "NOT_STORED", mol(0)]) == [mol(2), mol(0)]


def test_c12_inspect_without_molecule_column_raises(project, tmp_path):
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  with pytest.raises(ValueError, match="No molecule column.*molecule"):
    _inspect_inputs(b, NARROW, v, tmp_path, "molecule", [mol(0)])


def test_c12_inspect_uses_bloom_filter_like_read(project, tmp_path):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(3)))
  store.client.delete_object(Bucket=b, Key=f"{get_base(NARROW, v)}/index.sqlite")  # read never needs it
  assert len(read(NARROW, v, b, [mol(1)])) == 1
  assert _inspect_inputs(b, NARROW, v, tmp_path, "input", [mol(1)]) == [mol(1)]


# --- Pull (C11) ---------------------------------------------------------------------------------
def pull_from(monkeypatch, src, model, version, dst, inputs, tmp_path):
  """Pull from 'cloud' bucket src into local bucket dst (one MinIO plays both stores)."""
  import isaura.transfer as transfer
  real = transfer.IsauraReader
  csv_in = tmp_path / "pull.csv"
  pd.DataFrame({"input": inputs}).to_csv(csv_in, index=False)
  with monkeypatch.context() as m:
    m.setattr(transfer, "IsauraReader", lambda **kw: real(**{**kw, "bucket": src}))
    with transfer.IsauraPull(model, version, dst, str(csv_in)) as p:
      return p.pull()


@pytest.mark.parametrize("model,rows", KINDS)
def test_c11_pull_counts_only_molecules_added_this_run(project, monkeypatch, tmp_path, capsys, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(10)))
  dst = f"proj-{uuid.uuid4().hex[:10]}"
  store.ensure_bucket(dst)
  set_project_access(store, dst, "private")
  write(model, v, dst, rows(range(3)))  # already local
  added = pull_from(monkeypatch, b, model, v, dst, [mol(i) for i in range(6)], tmp_path)
  assert added == 3
  out = " ".join(re.sub(r"\x1b\[[0-9;]*m", "", capsys.readouterr().out).split())
  assert "3 molecules added locally, 3 already local" in out
  assert catalog_entries(store, dst, model, v) == 6


@pytest.mark.parametrize("access", ["public", "private"])
def test_c11_pulled_model_can_be_persisted(project, monkeypatch, tmp_path, access):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(4)))
  dst = f"proj-{uuid.uuid4().hex[:10]}"
  store.ensure_bucket(dst)
  set_project_access(store, dst, access)
  pull_from(monkeypatch, b, NARROW, v, dst, [mol(i) for i in range(4)], tmp_path)
  assert persist(NARROW, v, dst) == ((4, 0) if access == "private" else (0, 4))


# --- Layout from the stored catalog (C6) --------------------------------------------------------
def github_down(monkeypatch):
  import isaura.metadata
  from conftest import _Resp

  monkeypatch.setattr(isaura.metadata, "_github_get", lambda mid, f: _Resp("404: Not Found", 404))


def reader_for(model, v, b):
  return IsauraReader(model_id=model, model_version=v, input_csv=None, approximate=False, bucket=b)


def put_catalog(store, bucket, model, version, cat):
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump(cat, f)
  store.upload_file(f.name, bucket, f"{get_base(model, version)}/{CATALOG_FILE}")
  os.remove(f.name)


def full_catalog(store, bucket, model, version):
  with tempfile.TemporaryDirectory() as d:
    local = os.path.join(d, CATALOG_FILE)
    store.download_file(bucket, f"{get_base(model, version)}/{CATALOG_FILE}", local)
    with open(local) as f:
      return json.load(f)


@pytest.mark.parametrize("model,rows,dim", [(NARROW, narrow_rows, 3), (WIDE, wide_rows, 120)], ids=["narrow", "wide"])
def test_c6_catalog_records_output_dimension(project, model, rows, dim):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(5)))
  assert full_catalog(store, b, model, v) == {"entries": 5, "chunks": 1, "output_dimension": dim}
  with IsauraCopy(model_id=model, model_version=v, bucket=b) as c:
    c.copy()
  assert full_catalog(store, LOCAL_PUB, model, v)["output_dimension"] == dim


def test_c6_wide_layout_comes_from_catalog_when_github_fails(project, monkeypatch):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(WIDE, v, b, wide_rows(range(5)))
  query = [mol(4), mol(1)]
  before = read(WIDE, v, b, query)
  github_down(monkeypatch)
  with reader_for(WIDE, v, b) as r:
    assert (r.output_dimension, r.wide_model) == (120, True)
  pd.testing.assert_frame_equal(read(WIDE, v, b, query), before)
  with IsauraCopy(model_id=WIDE, model_version=v, bucket=b) as c:
    assert c._get_output_dimension() == 120
  monkeypatch.setenv("ISAURA_ALLOW_INFERRED_TYPES", "1")  # C7: types need run_columns.csv, also down
  write(WIDE, v, b, wide_rows(range(5, 8)))  # a stored model is still writable
  assert full_catalog(store, b, WIDE, v)["output_dimension"] == 120


def test_c6_layout_counted_from_stored_chunk_without_catalog_or_github(project, monkeypatch):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(WIDE, v, b, wide_rows(range(5)))
  put_catalog(store, b, WIDE, v, {"entries": 5, "chunks": 1})  # a catalog written before C6
  github_down(monkeypatch)
  with reader_for(WIDE, v, b) as r:
    assert (r.output_dimension, r.wide_model) == (120, True)


def test_c6_new_model_write_fails_without_github_metadata(project, monkeypatch):
  b, v, store = project["bucket"], project["version"], project["store"]
  github_down(monkeypatch)
  with pytest.raises(RuntimeError, match="no usable metadata.*HTTP 404"):
    write(WIDE, v, b, wide_rows(range(3)))
  assert list(store.list_keys(b, f"{get_base(WIDE, v)}/")) == []


# --- Copy keeps stored types (C8) ---------------------------------------------------------------
def chunk_type(store, bucket, model, version, col):
  from isaura.index import stored_schema

  return str(stored_schema(store, bucket, get_base(model, version)).field(col).type)


def test_c8_persist_and_pull_keep_integer_column_with_blanks_as_int32(project, monkeypatch, tmp_path):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(20)))  # count is blank for MOL0004 and MOL0017
  assert chunk_type(store, b, NARROW, v, "count") == "int32"
  with IsauraCopy(model_id=NARROW, model_version=v, bucket=b) as c:
    c.copy()
  assert chunk_type(store, LOCAL_PUB, NARROW, v, "count") == "int32"
  dst = f"proj-{uuid.uuid4().hex[:10]}"
  store.ensure_bucket(dst)
  pull_from(monkeypatch, b, NARROW, v, dst, [mol(i) for i in range(20)], tmp_path)
  assert chunk_type(store, dst, NARROW, v, "count") == "int32"
  pd.testing.assert_frame_equal(read(NARROW, v, dst, [mol(4), mol(5)]), read(NARROW, v, b, [mol(4), mol(5)]))


# --- persist/pull errors abort (C10) ------------------------------------------------------------
def fail_once(monkeypatch, bucket, suffix):
  """The first upload of `bucket/*suffix` fails with a server error; later uploads succeed."""
  from botocore.exceptions import ClientError

  from isaura.storage import MinioStore

  real, hit = MinioStore.upload_file, []

  def flaky(self, local, b, key, extra_args=None):
    if b == bucket and key.endswith(suffix) and not hit:
      hit.append(key)
      raise ClientError({"Error": {"Code": "500", "Message": "simulated upload failure"}}, "PutObject")
    return real(self, local, b, key, extra_args)

  monkeypatch.setattr(MinioStore, "upload_file", flaky)


def small_chunks(monkeypatch):
  """4-row chunks (2-row row groups for wide) so persist flushes while still adding rows."""
  import isaura.transfer
  import isaura.write

  def calibrate(self, table):
    self._calibrated, self.max_rows, self.write_batch_rows = True, 4, 2
    self.pq_wt_kw["row_group_size"] = 2

  monkeypatch.setattr(isaura.write.ChunkState, "_calibrate", calibrate)
  monkeypatch.setattr(isaura.transfer._BaseTransfer, "_chunk_row_limit", lambda self: 4)


@pytest.mark.parametrize("model,rows", KINDS)
def test_c10_persist_chunk_upload_failure_aborts(project, monkeypatch, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(10)))
  small_chunks(monkeypatch)
  fail_once(monkeypatch, LOCAL_PUB, ".parquet")
  with pytest.raises(Exception, match="simulated upload failure"):
    with IsauraCopy(model_id=model, model_version=v, bucket=b) as c:
      c.copy()
  assert not seen(store, LOCAL_PUB, model, v, [mol(i) for i in range(10)])


# --- Types need run_columns.csv (C7) -------------------------------------------------------------
def serve_run_columns(monkeypatch, run_columns_text):
  """GitHub serves metadata as usual but this run_columns.csv text (None: fetch fails with a 503)."""
  import isaura.metadata
  from conftest import _fake_github_get, _Resp
  from isaura.const import RUN_COLUMNS_FILE

  def get(mid, file):
    if file == RUN_COLUMNS_FILE:
      return _Resp("busy", 503) if run_columns_text is None else _Resp(run_columns_text)
    return _fake_github_get(mid, file)

  monkeypatch.setattr(isaura.metadata, "_github_get", get)


ODD_TYPES = "name,type,direction,description\nscore,float,,x\ncount,decimal,,x\nlabel,string,,x\n"


@pytest.mark.parametrize("model,rows", KINDS)
def test_c7_write_fails_and_stores_nothing_when_run_columns_unavailable(project, monkeypatch, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  serve_run_columns(monkeypatch, None)
  with pytest.raises(RuntimeError, match="run_columns.csv could not be fetched.*ISAURA_ALLOW_INFERRED_TYPES"):
    write(model, v, b, rows(range(5)))
  assert list(store.list_keys(b, f"{get_base(model, v)}/")) == []


def test_c7_unknown_declared_type_fails(project, monkeypatch):
  b, v, store = project["bucket"], project["version"], project["store"]
  serve_run_columns(monkeypatch, ODD_TYPES)
  with pytest.raises(RuntimeError, match="count='decimal'"):
    write(NARROW, v, b, narrow_rows(range(5)))
  assert list(store.list_keys(b, f"{get_base(NARROW, v)}/")) == []


@pytest.mark.parametrize("run_columns", [None, ODD_TYPES], ids=["unavailable", "unknown-type"])
def test_c7_allow_inferred_types_restores_old_fallback(project, monkeypatch, run_columns):
  b, v = project["bucket"], project["version"]
  serve_run_columns(monkeypatch, run_columns)
  warns = capture_warnings(monkeypatch)
  monkeypatch.setenv("ISAURA_ALLOW_INFERRED_TYPES", "1")
  write(NARROW, v, b, narrow_rows(range(5)))
  assert list(read(NARROW, v, b, [mol(i) for i in range(5)])["input"]) == [mol(i) for i in range(5)]
  assert any("ISAURA_ALLOW_INFERRED_TYPES set" in w for w in warns)


# --- index.sqlite lists every molecule (K8) ----------------------------------------------------
def index_locations(store, bucket, model, version, complete=True):
  """{key: (chunk, rg)} in the stored index.sqlite, and the same read back from the chunk files."""
  import sqlite3

  from isaura.index import scan_chunk_locations

  base = get_base(model, version)
  with tempfile.TemporaryDirectory() as d:
    local = os.path.join(d, "index.sqlite")
    store.download_file(bucket, f"{base}/index.sqlite", local)
    conn = sqlite3.connect(local)
    stored = {k: (c, g) for k, c, g in conn.execute("SELECT key, chunk, rg FROM loc")}
    meta = dict(conn.execute("SELECT k, v FROM meta"))
    conn.close()
    sink = scan_chunk_locations(store, bucket, base, d)
    sink._drain()
    truth = {k: (c, g) for k, c, g in sink.conn.execute("SELECT key, chunk, rg FROM loc")}
    sink.close()
  assert int(meta["entries"]) == len(stored)
  if complete:
    assert sorted(json.loads(meta["indexed_chunks"])) == sorted({c for c, _ in truth.values()})
  return stored, truth


def test_k8_index_lists_every_write_session(project):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(WIDE, v, b, wide_rows(range(0, 10)))
  write(WIDE, v, b, wide_rows(range(10, 20)))
  everything = [mol(i) for i in range(20)]
  stored, truth = index_locations(store, b, WIDE, v)
  assert stored == truth and set(stored) == set(everything)
  assert stored_index_keys(store, b, WIDE, v) == set(everything)
  with reader_for(WIDE, v, b) as r:
    assert r._compute_wide_locations(everything) is not None, "reader fell back to a full scan"


@pytest.mark.parametrize("legacy", ["no-index", "partial-index"])
def test_k8_write_completes_a_legacy_index(project, monkeypatch, legacy):
  import functools

  import isaura.index
  import isaura.write

  b, v, store = project["bucket"], project["version"], project["store"]
  write(WIDE, v, b, wide_rows(range(0, 10)))
  store.client.delete_object(Bucket=b, Key=f"{get_base(WIDE, v)}/index.sqlite")
  if legacy == "partial-index":  # a pre-K8 writer uploads only its own session's keys
    with monkeypatch.context() as m:
      m.setattr(isaura.write, "build_location_index",  # WriteCore calls it from isaura.write (S8)
                functools.partial(isaura.index.build_location_index, replace=True))
      write(WIDE, v, b, wide_rows(range(10, 20)))
    assert set(index_locations(store, b, WIDE, v, complete=False)[0]) == {mol(i) for i in range(10, 20)}
  write(WIDE, v, b, wide_rows(range(20, 25)))
  stored, truth = index_locations(store, b, WIDE, v)
  assert stored == truth
  assert set(stored) == {mol(i) for i in range(25 if legacy == "partial-index" else 10)} | {
    mol(i) for i in range(20, 25)
  }


def test_k8_persist_merges_into_the_canonical_index(project):
  v, store = project["version"], project["store"]
  for ids in (range(0, 10), range(10, 15)):
    proj = f"proj-{uuid.uuid4().hex[:10]}"
    store.ensure_bucket(proj)
    set_project_access(store, proj, "public")
    write(WIDE, v, proj, wide_rows(ids))
    with IsauraCopy(model_id=WIDE, model_version=v, bucket=proj) as c:
      c.copy()
  stored, truth = index_locations(store, LOCAL_PUB, WIDE, v)
  assert stored == truth and set(stored) == {mol(i) for i in range(15)}


# --- remove rebuilds from the chunk files (C9) ---------------------------------------------------
def remove_mols(model, v, b, ids, tmp_path):
  csv_path = tmp_path / f"remove_{uuid.uuid4().hex[:6]}.csv"
  pd.DataFrame({"input": [mol(i) for i in ids]}).to_csv(csv_path, index=False)
  with IsauraMolRemover(model_id=model, model_version=v, bucket=b, input_csv=str(csv_path)) as r:
    return r.remove(show_progress=False)


def chunk_keys(store, bucket, model, version):
  return sorted(o["Key"] for o in store.list_keys(bucket, f"{get_base(model, version)}/") if o["Key"].endswith(".parquet"))


def test_c9_remove_keeps_molecules_missing_from_a_stale_index_json(project, tmp_path):
  # A wide model with a pre-W4 index.json: molecules written since are not in it.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(WIDE, v, b, wide_rows(range(10)))
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump({mol(i): [1, 1] for i in range(10)}, f)
  store.upload_file(f.name, b, f"{get_base(WIDE, v)}/index.json")
  os.remove(f.name)
  write(WIDE, v, b, wide_rows(range(10, 20)))
  assert remove_mols(WIDE, v, b, [2, 12], tmp_path) == (2, 0)
  survivors = [mol(i) for i in range(20) if i not in (2, 12)]
  assert seen(store, b, WIDE, v, [mol(i) for i in range(20)]) == set(survivors)
  assert INDEX_FILE not in model_files(store, b, WIDE, v)  # one index per model (WS5.1)
  assert stored_index_keys(store, b, WIDE, v) == set(survivors)
  assert catalog_entries(store, b, WIDE, v) == 18
  assert list(read(WIDE, v, b, survivors)["input"]) == survivors


@pytest.mark.parametrize("model,rows", KINDS)
def test_c9_failed_chunk_rewrite_aborts_before_touching_indexes(project, monkeypatch, tmp_path, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(10)))
  write(model, v, b, rows(range(10, 20)))
  chunks = chunk_keys(store, b, model, v)
  assert len(chunks) == 2
  base = get_base(model, v)
  meta = [f"{base}/{n}" for n in ("bloom.pkl", CATALOG_FILE, ACCESS_FILE, "index.json", "index.sqlite")]
  meta = [k for k in meta if any(o["Key"] == k for o in store.list_keys(b, f"{base}/"))]
  before = {k: stored_bytes(store, b, k) for k in meta}
  heal = fail_uploads(monkeypatch, os.path.basename(chunks[1]))
  with pytest.raises(RuntimeError, match="could not be rewritten"):
    remove_mols(model, v, b, [2, 12], tmp_path)
  assert {k: stored_bytes(store, b, k) for k in meta} == before
  heal()
  assert remove_mols(model, v, b, [2, 12], tmp_path) == (1, 0)  # MOL0002 was already gone
  survivors = [mol(i) for i in range(20) if i not in (2, 12)]
  assert seen(store, b, model, v, [mol(i) for i in range(20)]) == set(survivors)
  assert catalog_entries(store, b, model, v) == 18
  assert list(read(model, v, b, survivors)["input"]) == survivors


@pytest.mark.parametrize("model,rows", KINDS)
def test_c9_remove_rebuilds_index_with_repeated_rows(project, tmp_path, model, rows):
  import pyarrow.parquet as pq

  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(5)))
  chunk = chunk_keys(store, b, model, v)[0]
  with tempfile.TemporaryDirectory() as d:  # a second chunk holding another copy of MOL0001
    local = os.path.join(d, "c.parquet")
    store.download_file(b, chunk, local)
    t = pq.read_table(local)
    pq.write_table(t.filter(pd.Series(t.column("input").to_pylist()).eq(mol(1)).to_numpy()), local)
    store.upload_file(local, b, later_chunk_key(chunk))
  assert remove_mols(model, v, b, [3], tmp_path) == (1, 0)
  survivors = [mol(i) for i in (0, 1, 2, 4)]
  assert stored_index_keys(store, b, model, v) == set(survivors)
  assert catalog_entries(store, b, model, v) == 4
  assert list(read(model, v, b, survivors)["input"]) == survivors


# --- destroy asks before deleting a whole project (P5) --------------------------------------------


def _bucket_exists(store, bucket):
  return bucket in {b["Name"] for b in store.client.list_buckets()["Buckets"]}


@pytest.mark.parametrize(
  "extra", [[], ["-v", "v1"], ["--yes"], ["-v", "v1", "-y"]],
  ids=["no-version", "version-without-model", "yes", "version-and-yes"],
)
def test_p5_destroy_project_always_asks_and_no_keeps_it(project, extra):
  from click.testing import CliRunner
  from isaura.cli import cli

  store, b = project["store"], project["bucket"]
  r = CliRunner().invoke(cli, ["destroy", "-pn", b, *extra], input="n\n")
  assert r.exit_code == 0, r.output
  assert "destroy the entire project" in r.output and "Proceed?" in r.output
  assert _bucket_exists(store, b)
  r = CliRunner().invoke(cli, ["destroy", "-pn", b, *extra], input="\n")  # default answer is No
  assert _bucket_exists(store, b)
  r = CliRunner().invoke(cli, ["destroy", "-pn", b, *extra], input="y\n")
  assert r.exit_code == 0, r.output
  assert not _bucket_exists(store, b)


def test_p5_canonical_buckets_cannot_be_destroyed_whole(s3):
  from click.testing import CliRunner
  from isaura.cli import cli

  for b in (LOCAL_PUB, LOCAL_PRI):
    r = CliRunner().invoke(cli, ["destroy", "-pn", b, "--yes"])
    assert r.exit_code != 0 and "reserved" in r.output
    assert _bucket_exists(s3, b)


def test_p5_destroy_project_without_an_answer_aborts(project):
  """A script with --yes and no one to answer cannot destroy a whole project."""
  from click.testing import CliRunner
  from isaura.cli import cli

  r = CliRunner().invoke(cli, ["destroy", "-pn", project["bucket"], "--yes"], input="")
  assert r.exit_code != 0
  assert _bucket_exists(project["store"], project["bucket"])


# --- missing canonical local bucket points to `isaura engine --start` (R5) -------------------------


def test_r5_missing_canonical_local_bucket_says_start_the_engine(s3, monkeypatch):
  import isaura.storage

  monkeypatch.setattr(isaura.storage, "pub_bucket", "fresh-machine-public")  # never created
  with pytest.raises(IsauraError) as e:
    s3.require_bucket("fresh-machine-public")
  assert "isaura engine --start" in str(e.value) and "isaura create" not in str(e.value)


def test_r5_missing_project_still_suggests_create(s3):
  with pytest.raises(IsauraError, match="isaura create"):
    s3.require_bucket("no-such-project-r5")


# --- persist has no -o dump option (C15) ------------------------------------------------------------


def test_c15_persist_has_no_output_dir_option():
  from click.testing import CliRunner
  from isaura.cli import cli

  r = CliRunner().invoke(cli, ["persist", "-m", "eosnarw", "-pn", "x", "-o", "/tmp/x"])
  assert r.exit_code != 0 and "No such option" in r.output
  assert "--output-dir" not in CliRunner().invoke(cli, ["persist", "--help"]).output


# --- create never changes an existing project's access level (P4) -----------------------------------


def _create(name, access):
  from click.testing import CliRunner
  from isaura.cli import cli

  r = CliRunner().invoke(cli, ["create", "-pn", name, "--access", access])
  r.text = " ".join(re.sub(r"\x1b\[[0-9;]*m", "", r.output).split())  # no colours or line wraps
  return r


def _stored_access(store, bucket, tmp_path):
  local = tmp_path / f"{uuid.uuid4().hex}.json"
  store.download_file(bucket, ACCESS_FILE, str(local))
  return json.loads(local.read_text())["access"]


def test_p4_create_keeps_the_access_of_a_project_with_data(s3, tmp_path):
  name = f"p4-{uuid.uuid4().hex[:8]}"
  assert _create(name, "private").exit_code == 0
  s3.client.put_object(Bucket=name, Key="eosnarw/v1/catalog.json", Body=b"{}")
  r = _create(name, "public")
  assert r.exit_code != 0 and "cannot be changed" in r.text
  assert _stored_access(s3, name, tmp_path) == "private"
  r = _create(name, "private")  # same access: harmless
  assert r.exit_code == 0 and "already exists" in r.text
  assert _stored_access(s3, name, tmp_path) == "private"


def test_p4_project_with_data_and_no_access_file_counts_as_public(s3):
  name = f"p4-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(name)
  s3.client.put_object(Bucket=name, Key="eosnarw/v1/catalog.json", Body=b"{}")
  r = _create(name, "private")
  assert r.exit_code != 0 and "access=public" in r.text


def test_p4_create_on_an_empty_existing_bucket_sets_its_access(s3, tmp_path):
  name = f"p4-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(name)
  assert _create(name, "private").exit_code == 0
  assert _stored_access(s3, name, tmp_path) == "private"


@pytest.mark.parametrize("name", ["My-Project", "my_project", "ab", "-abc", "abc-", "a" * 64, "a.b.c"])
def test_p4_create_rejects_names_s3_does_not_allow(s3, name):
  r = _create(name, "public")
  assert r.exit_code != 0 and "Invalid project name" in r.text
  assert name not in {b["Name"] for b in s3.client.list_buckets()["Buckets"]}


# --- delete_prefix reports objects S3 refused to delete (R6) -----------------------------------------


def _refuse_one_delete(store, monkeypatch, refused_key):
  real = store.client.delete_objects

  def fake(Bucket, Delete):
    keep = [o for o in Delete["Objects"] if o["Key"] != refused_key]
    resp = real(Bucket=Bucket, Delete={"Objects": keep}) if keep else {"Deleted": []}
    if len(keep) < len(Delete["Objects"]):
      resp.setdefault("Errors", []).append({"Key": refused_key, "Code": "AccessDenied", "Message": "nope"})
    return resp

  monkeypatch.setattr(store.client, "delete_objects", fake)


def test_r6_delete_prefix_counts_only_confirmed_and_raises_on_refused(s3, monkeypatch):
  b = f"r6-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(b)
  for i in range(3):
    s3.client.put_object(Bucket=b, Key=f"m/v1/f{i}", Body=b"x")
  _refuse_one_delete(s3, monkeypatch, "m/v1/f1")
  with pytest.raises(RuntimeError, match=r"1 object\(s\).*2 were.*m/v1/f1.*AccessDenied"):
    s3.delete_prefix(b, "m/v1/")
  assert [o["Key"] for o in s3.list_keys(b, "")] == ["m/v1/f1"]


def test_r6_delete_prefix_returns_the_confirmed_count(s3):
  b = f"r6-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(b)
  for i in range(3):
    s3.client.put_object(Bucket=b, Key=f"m/v1/f{i}", Body=b"x")
  assert s3.delete_prefix(b, "m/v1/") == 3


def test_r6_destroy_reports_an_incomplete_delete(s3, monkeypatch):
  from click.testing import CliRunner
  from isaura.cli import cli
  import isaura.storage

  b = f"r6-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(b)
  s3.client.put_object(Bucket=b, Key="m/v1/f0", Body=b"x")
  s3.client.put_object(Bucket=b, Key="m/v1/f1", Body=b"x")
  real_init = isaura.storage.MinioStore.__init__

  def init(self, *a, **kw):
    real_init(self, *a, **kw)
    _refuse_one_delete(self, monkeypatch, "m/v1/f1")

  monkeypatch.setattr(isaura.storage.MinioStore, "__init__", init)
  r = CliRunner().invoke(cli, ["destroy", "-pn", b, "-m", "m", "-v", "v1", "--yes"])
  assert r.exit_code != 0 and "Destroy incomplete" in r.output and "✓" not in r.output


# --- catalog and info exit non-zero on errors (R9) ---------------------------------------------------


def _run_cli(*args):
  from click.testing import CliRunner
  from isaura.cli import cli

  return CliRunner().invoke(cli, list(args))


def test_r9_catalog_errors_exit_non_zero(s3, monkeypatch):
  assert _run_cli("catalog").exit_code == 1
  assert _run_cli("catalog", "-pn", "no-such-project-r9").exit_code == 1
  monkeypatch.setattr("isaura.const.MINIO_CLOUD_AK", "")
  assert _run_cli("catalog", "-pn", "isaura-public", "--remote").exit_code == 1


def test_r9_catalog_of_an_empty_project_is_not_an_error(s3):
  b = f"r9-{uuid.uuid4().hex[:8]}"
  s3.ensure_bucket(b)
  r = _run_cli("catalog", "-pn", b)
  assert r.exit_code == 0 and "No models found" in r.output


def test_r9_info_errors_exit_non_zero(s3, monkeypatch):
  assert _run_cli("info").exit_code == 0
  monkeypatch.setattr("isaura.const.MINIO_CLOUD_AK", "")
  assert _run_cli("info", "--remote").exit_code == 1


# --- leftover temp folders from crashed runs are removed (R10) ---------------------------------------


def _dead_pid():
  import psutil

  pid = 999_999
  while psutil.pid_exists(pid):
    pid += 1
  return pid


def test_r10_sweep_removes_only_leftovers(tmp_path):
  import time as _time
  from isaura.utils import sweep_stale_temp_dirs

  def folder(name, age_s=0):
    d = tmp_path / name
    d.mkdir()
    (d / "chunk.parquet").write_bytes(b"x" * 1000)
    old = _time.time() - age_s
    for p in (d / "chunk.parquet", d):
      os.utime(p, (old, old))
    return d

  crashed = folder(f"isaura_reader_p{_dead_pid()}_abc")
  running = folder(f"isaura_reader_p{os.getpid()}_def")
  alive_other = folder("isaura_sinkw_p1_ghi")  # pid 1 always runs
  legacy_old = folder("isaura_xfer_oldversion", age_s=25 * 3600)
  legacy_recent = folder("isaura_xfer_stillbusy", age_s=3600)
  unrelated = folder("not_isaura_stuff", age_s=99 * 3600)

  n, freed = sweep_stale_temp_dirs(str(tmp_path))
  assert (n, freed) == (2, 2000)
  assert not crashed.exists() and not legacy_old.exists()
  assert running.exists() and alive_other.exists() and legacy_recent.exists() and unrelated.exists()


def test_r10_new_temp_folders_carry_the_process_id():
  from isaura.utils import cleanup_temp_dir, make_temp

  path = make_temp("isaura_reader_")
  try:
    assert os.path.basename(path).startswith(f"isaura_reader_p{os.getpid()}_")
  finally:
    cleanup_temp_dir(path)


# --- local MinIO listens on this computer only, container isaura-minio (P12) -----------------------


def test_p12_compose_binds_minio_to_localhost_as_isaura_minio():
  import yaml

  compose = Path(__file__).resolve().parents[1] / "isaura" / "configs" / "docker-compose.yml"
  svc = yaml.safe_load(compose.read_text())["services"]["minio"]
  assert svc["container_name"] == "isaura-minio"
  assert svc["ports"] and all(str(p).startswith("127.0.0.1:") for p in svc["ports"])


@pytest.mark.parametrize("present,expected", [
  ({"isaura-minio": "Up 2 hours"}, ["isaura-minio"]),
  ({"minio": "Up 12 days"}, ["isaura-minio", "minio (old name)"]),
  ({}, ["isaura-minio"]),
])
def test_p12_engine_status_names_the_container_and_spots_the_old_one(monkeypatch, present, expected):
  import subprocess as sp
  import isaura.metadata as md

  monkeypatch.setattr(md, "docker_is_installed", lambda: True)
  monkeypatch.setattr(md, "docker_is_running", lambda: True)

  def fake_run(cmd, **kw):
    name = cmd[cmd.index("--filter") + 1].removeprefix("name=^").removesuffix("$")
    return sp.CompletedProcess(cmd, 0, stdout=present.get(name, ""), stderr="")

  monkeypatch.setattr(md.subprocess, "run", fake_run)
  rows = md.get_engine_status()["containers"]
  assert [r["name"] for r in rows] == expected
  if not present:
    assert rows[0]["status"] == "not created"
  if "minio" in present:
    assert "isaura engine --start" in rows[1]["status"]


def test_p8_chunk_numbers_are_unique_increasing_and_fit_64_bits():
  from isaura.write import new_chunk_idx

  prev, seen = 0, set()
  for _ in range(5000):
    prev = new_chunk_idx(prev)
    seen.add(prev)
  assert len(seen) == 5000 and prev < 2**63
  assert new_chunk_idx(after=2**62) == 2**62 + 1 or new_chunk_idx(after=2**62) > 2**62
  assert new_chunk_idx(after=7) > 10**18  # an existing chunk_7 is followed by a time-based number


# --- library code raises IsauraError instead of exiting the host program (R1) ----------------------


def test_r1_library_never_calls_sys_exit():
  """Only the CLI (and the interactive configure screens) may exit the process."""
  root = Path(__file__).resolve().parents[1] / "isaura"
  offenders = [
    f"{p.name}:{i}" for p in root.glob("*.py") if p.name not in ("cli.py", "configure.py")
    for i, line in enumerate(p.read_text().splitlines(), 1) if "sys.exit(" in line
  ]
  assert offenders == []


def test_r1_unreachable_store_raises_isaura_error():
  from isaura.storage import MinioStore

  with pytest.raises(IsauraError, match="Cannot reach the store"):
    MinioStore(endpoint="http://127.0.0.1:9", access="x", secret="y")


def test_r1_cli_prints_isaura_errors_and_exits_1(s3):
  r = _run_cli("read", "-m", "eosnarw", "-v", "v1", "-pn", "no-such-project-r1", "-i", __file__)
  assert r.exit_code == 1 and "does not exist" in r.output
  assert r.exception is None or isinstance(r.exception, SystemExit)


# --- cloud keys come from one helper, never from the local keys (R3) ----------------------------------


@pytest.fixture
def distinct_cloud_keys(monkeypatch):
  import isaura.const as c

  keys = {"MINIO_CLOUD_AK": "pubak", "MINIO_CLOUD_SK": "pubsk", "MINIO_PRIV_CLOUD_AK": "privak", "MINIO_PRIV_CLOUD_SK": "privsk"}
  for k, v in keys.items():
    monkeypatch.setattr(c, k, v)
  return keys


def test_r3_private_bucket_uses_the_private_pair(distinct_cloud_keys):
  from isaura.storage import cloud_credentials
  from isaura.admin import IsauraInspect

  assert cloud_credentials("isaura-private")["access"] == "privak"
  assert cloud_credentials("isaura-public")["access"] == "pubak"
  assert cloud_credentials("some-project")["access"] == "pubak"
  insp = IsauraInspect(cloud=True)
  assert insp._creds("isaura-private")["access"] == "privak"  # was the public pair (pull/inspect/stats)


@pytest.mark.parametrize("missing,bucket", [
  ("MINIO_CLOUD_AK", "isaura-public"), ("MINIO_CLOUD_SK", "isaura-public"), ("MINIO_PRIV_CLOUD_AK", "isaura-private"),
])
def test_r3_missing_cloud_keys_fail_instead_of_using_local_keys(distinct_cloud_keys, monkeypatch, missing, bucket):
  import isaura.const as c
  from isaura.storage import cloud_credentials

  monkeypatch.setattr(c, missing, None)
  with pytest.raises(IsauraError, match="isaura configure --remote"):
    cloud_credentials(bucket)


def test_r3_pull_without_cloud_keys_fails_before_contacting_the_cloud(project, monkeypatch, tmp_path):
  import isaura.const as c
  from isaura.transfer import IsauraPull

  monkeypatch.setattr(c, "MINIO_CLOUD_AK", None)
  inp = tmp_path / "in.csv"
  inp.write_text("input\nCCO\n")
  with IsauraPull(model_id=NARROW, model_version="v1", bucket=project["bucket"], input_csv=str(inp)) as pl:
    with pytest.raises(IsauraError, match="isaura configure --remote"):
      pl.pull()


# --- the logger leaves the host's logging alone (R8) ------------------------------------------------


def _python(code):
  import subprocess
  import sys

  r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
  assert r.returncode == 0, r.stderr
  return r.stdout + r.stderr


def test_r8_importing_isaura_keeps_the_hosts_loguru_handlers():
  out = _python(
    "from loguru import logger\n"
    "seen = []\n"
    "logger.add(seen.append, format='{message}')\n"
    "import isaura.manage\n"
    "logger.info('host message')\n"
    "assert any('host message' in m for m in seen), seen\n"
  )
  assert "host message" not in out  # isaura's console does not print the host's records


def test_r8_isaura_messages_print_once_and_without_colour_codes_when_piped():
  out = _python("from isaura.logging import logger\nlogger.info('hello from isaura')\n")
  assert out.count("hello from isaura") == 1
  assert "\x1b[" not in out


def test_r8_exception_logs_the_traceback():
  out = _python(
    "from isaura.logging import logger\n"
    "try:\n"
    "  raise ValueError('the real cause')\n"
    "except ValueError:\n"
    "  logger.exception('outer message')\n"
  )
  assert "outer message" in out and "ValueError" in out and "the real cause" in out


# --- settings: ISAURA_ names, shell wins, nothing written at import, layout fixed (R2) --------------


def _settings(tmp_path, shell=None, env_file=None, expr="None"):
  """Import isaura.const in a fresh process with this shell environment and ~/.isaura/.env."""
  import subprocess
  import sys

  home = tmp_path / f"home-{uuid.uuid4().hex[:6]}"
  home.mkdir()
  if env_file is not None:
    (home / ".isaura").mkdir()
    (home / ".isaura" / ".env").write_text(env_file)
  env = {k: v for k, v in os.environ.items() if not k.startswith(("ISAURA_", "MINIO_", "DEFAULT_", "NNS_"))}
  env.update({"HOME": str(home), **(shell or {})})
  code = f"import json, isaura.const as c\nprint('RESULT=' + json.dumps({expr}))"
  r = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
  out = r.stdout + r.stderr
  result = next((json.loads(line[7:]) for line in r.stdout.splitlines() if line.startswith("RESULT=")), None)
  return r.returncode, result, " ".join(re.sub(r"\x1b\[[0-9;]*m", "", out).split())


def test_r2_new_names_and_shell_wins_over_the_file(tmp_path):
  rc, v, _ = _settings(
    tmp_path, shell={"ISAURA_MINIO_ENDPOINT": "http://shell:1"},
    env_file="ISAURA_MINIO_ENDPOINT=http://file:2\nISAURA_PUSH_WORKERS=7\n", expr="[c.MINIO_ENDPOINT, c.PUSH_WORKERS]",
  )
  assert rc == 0 and v == ["http://shell:1", 7]


def test_r2_old_names_in_the_file_still_work_silently(tmp_path):
  rc, v, out = _settings(tmp_path, env_file="MINIO_ENDPOINT=http://old:3\nSTORE_DIRECTORY=/tmp/x\n",
                         expr="[c.MINIO_ENDPOINT, c.TEMP_DIR]")
  assert rc == 0 and v == ["http://old:3", "/tmp/x"] and "Old isaura setting names" not in out


def test_r2_old_names_in_the_shell_work_with_a_warning(tmp_path):
  rc, v, out = _settings(tmp_path, shell={"MINIO_ENDPOINT": "http://old:4"}, expr="c.MINIO_ENDPOINT")
  assert rc == 0 and v == "http://old:4"
  assert "Old isaura setting names" in out and "ISAURA_MINIO_ENDPOINT" in out


def test_r2_new_name_wins_over_old_name(tmp_path):
  rc, v, out = _settings(tmp_path, shell={"MINIO_ENDPOINT": "http://old:5", "ISAURA_MINIO_ENDPOINT": "http://new:6"},
                         expr="c.MINIO_ENDPOINT")
  assert rc == 0 and v == "http://new:6" and "Old isaura setting names" not in out


def test_r2_unrelated_generic_variables_are_ignored(tmp_path):
  rc, v, out = _settings(tmp_path, shell={"BATCH": "small", "TIMEOUT": "soon", "STORE_DIRECTORY": "/elsewhere"},
                         expr="[c.BATCH, c.TIMEOUT, c.TEMP_DIR.endswith('isaura-temp')]")
  assert rc == 0 and v == [10000, 3600, True] and "Old isaura setting names" not in out


def test_r2_old_shell_name_with_a_bad_value_is_ignored_with_a_warning(tmp_path):
  rc, v, out = _settings(tmp_path, shell={"PUSH_WORKERS": "lots"}, expr="c.PUSH_WORKERS")
  assert rc == 0 and v == 4 and "ignored" in out


def test_r2_bad_value_under_the_new_name_fails_clearly(tmp_path):
  rc, _, out = _settings(tmp_path, shell={"ISAURA_PUSH_WORKERS": "lots"})
  assert rc != 0 and "ISAURA_PUSH_WORKERS='lots': expected a whole number" in out


def test_r2_layout_values_cannot_be_overridden(tmp_path):
  shell = {"ISAURA_BLOOM_FILENAME": "x.pkl", "BLOOM_FILENAME": "y.pkl", "ISAURA_WIDE_OUTPUT_DIM_THRESHOLD": "5",
           "ISAURA_RUN_COLUMNS_FILE": "z.csv"}
  rc, v, _ = _settings(tmp_path, shell=shell, expr="[c.BLOOM_FILENAME, c.WIDE_OUTPUT_DIM_THRESHOLD, c.RUN_COLUMNS_FILE]")
  assert rc == 0 and v == ["bloom.pkl", 100, "model/framework/columns/run_columns.csv"]


def test_r2_import_does_not_change_the_environment(tmp_path):
  rc, v, _ = _settings(tmp_path, env_file="ISAURA_MINIO_CLOUD_AK=k\nMINIO_ENDPOINT=http://f:1\n",
                       expr="[k for k in __import__('os').environ if 'MINIO' in k]")
  assert rc == 0 and v == []


def test_r2_no_built_in_remote_address(monkeypatch):
  import isaura.const as c
  from isaura.storage import cloud_credentials

  monkeypatch.setattr(c, "MINIO_ENDPOINT_CLOUD", None)
  with pytest.raises(IsauraError, match="No remote store address"):
    cloud_credentials("isaura-public")


def test_r2_configure_writes_new_names_and_old_ones_for_older_installs(tmp_path, monkeypatch):
  import sys
  import types

  monkeypatch.setitem(sys.modules, "questionary", types.ModuleType("questionary"))  # optional UI dependency
  from isaura.configure import _read_env_file, _write_env_file

  env = tmp_path / ".env"
  _write_env_file(env, {"MINIO_CLOUD_AK": "old", "ISAURA_MINIO_CLOUD_AK": "new", "ISAURA_PUSH_WORKERS": "3"})
  text = env.read_text()
  assert "ISAURA_MINIO_CLOUD_AK=new" in text and "\nMINIO_CLOUD_AK=new" in text
  assert "\nPUSH_WORKERS" not in text  # only settings isaura 2.4 reads get an old-name copy
  assert _read_env_file(env) == {"ISAURA_MINIO_CLOUD_AK": "new", "ISAURA_PUSH_WORKERS": "3"}


# --- one DuckDB connection per store, created on first query (R7) ------------------------------------


def _duck_endpoint(d):
  return d.con.execute("SELECT current_setting('s3_endpoint')").fetchone()[0]


def test_r7_a_second_store_does_not_repoint_the_first():
  """Local reader, then a remote one, then the local one again: it must still query the local store."""
  from isaura.storage import DuckDBMinio

  local = DuckDBMinio(endpoint="http://127.0.0.1:1111", access="ka", secret="sa")
  assert _duck_endpoint(local) == "127.0.0.1:1111"
  remote = DuckDBMinio(endpoint="http://127.0.0.1:2222", access="kb", secret="sb")
  assert _duck_endpoint(remote) == "127.0.0.1:2222"
  assert _duck_endpoint(local) == "127.0.0.1:1111"


def test_r7_same_store_shares_one_connection_and_nothing_opens_until_a_query(monkeypatch):
  import duckdb
  from isaura.storage import DuckDBMinio

  monkeypatch.setattr(DuckDBMinio, "_connections", {})
  opened = []
  real = duckdb.connect
  monkeypatch.setattr(duckdb, "connect", lambda *a, **k: opened.append(1) or real(*a, **k))
  a = DuckDBMinio(endpoint="http://127.0.0.1:3333", access="k", secret="s")
  b = DuckDBMinio(endpoint="http://127.0.0.1:3333", access="k", secret="s")
  assert opened == []
  assert a.con is b.con and len(opened) == 1


@pytest.mark.parametrize("model,rows", [pytest.param(WIDE, wide_rows, id="wide")])
def test_r7_wide_write_and_read_never_open_a_duckdb_connection(project, monkeypatch, model, rows):
  import duckdb
  from isaura.storage import DuckDBMinio

  monkeypatch.setattr(DuckDBMinio, "_connections", {})
  opened = []
  real = duckdb.connect
  monkeypatch.setattr(duckdb, "connect", lambda *a, **k: opened.append(1) or real(*a, **k))
  b, v = project["bucket"], project["version"]
  write(model, v, b, rows(range(5)))
  assert list(read(model, v, b, [mol(i) for i in range(5)])["input"]) == [mol(i) for i in range(5)]
  assert opened == []


# --- S10: names ersilia imports keep working -----------------------------------------------------
def test_s10_ersilia_imports_still_work():
  # Mirrors ersilia/store/isaura.py; isaura's own modules no longer go through isaura.helpers.
  from isaura.helpers import logger
  from isaura.manage import IsauraChecker, IsauraCopy, IsauraInspect, IsauraReader, IsauraWriter  # noqa: F401
  from isaura.logging import logger as real_logger
  assert logger is real_logger
  # S8: the old path hands out the same classes as their new modules
  import isaura.manage, isaura.read, isaura.write, isaura.transfer, isaura.admin
  for mod, names in [(isaura.read, ["IsauraReader", "IsauraChecker"]), (isaura.write, ["IsauraWriter"]),
                     (isaura.transfer, ["IsauraCopy", "IsauraPull", "IsauraPush"]),
                     (isaura.admin, ["IsauraInspect", "IsauraStat", "IsauraMolRemover"])]:
    for n in names:
      assert getattr(isaura.manage, n) is getattr(mod, n)


# --- S6: IsauraChecker only reads ------------------------------------------------------------------
def test_s6_checker_answers_seen_and_cannot_register(project):
  from isaura.read import IsauraChecker
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  with IsauraChecker(bucket=b, model_id=NARROW, model_version=v) as ck:
    out = ck.seen_many([mol(0), mol(2), "NOT_STORED"])
    assert {k: x[0] for k, x in out.items()} == {mol(0): True, mol(2): True, "NOT_STORED": False}
    assert ck.seen(mol(1)) and not hasattr(ck, "register")


# --- S9: approximate search is off unless ISAURA_NNS_ENDPOINT is set -------------------------------
def _no_http(monkeypatch):
  """Record every use of the NNS client's requests module (pull swallows its errors, so record)."""
  import isaura.nns
  calls = []

  class NoRequests:
    RequestException = Exception

    def __getattr__(self, name):
      calls.append(name)
      raise RuntimeError(f"requests.{name} called")

  monkeypatch.setattr(isaura.nns, "requests", NoRequests())
  return calls


@pytest.mark.parametrize("shell,env_file,on", [
  (None, "NNS_ENDPOINT=http://127.0.0.1:8080\n", False),  # written by old configure as a default
  ({"NNS_ENDPOINT": "http://x:1"}, None, False),
  (None, "ISAURA_NNS_ENDPOINT=http://x:1\n", True),
  ({"ISAURA_NNS_ENDPOINT": "http://x:1"}, None, True),
])
def test_s9_only_the_new_name_switches_approximate_search_on(tmp_path, shell, env_file, on):
  rc, value, out = _settings(tmp_path, shell=shell, env_file=env_file, expr="c.NNS_ENDPOINT_BASE")
  assert rc == 0, out
  assert (value == "http://x:1") if on else value is None


def test_s9_configure_does_not_turn_an_old_nns_endpoint_into_the_new_name():
  configure = pytest.importorskip("isaura.configure")
  out = configure._normalized({"NNS_ENDPOINT": "http://127.0.0.1:8080", "MINIO_ENDPOINT": "http://m:9"})
  assert "ISAURA_NNS_ENDPOINT" not in out and out["ISAURA_MINIO_ENDPOINT"] == "http://m:9"


@pytest.mark.parametrize("model,rows", KINDS)
def test_s9_pull_and_copy_send_nothing_when_off(project, monkeypatch, tmp_path, model, rows):
  b, v, store = project["bucket"], project["version"], project["store"]
  calls = _no_http(monkeypatch)
  persist_mixed_project(project, model, rows)
  dst = f"proj-{uuid.uuid4().hex[:10]}"
  store.ensure_bucket(dst)
  assert pull_from(monkeypatch, b, model, v, dst, [mol(i) for i in range(4)], tmp_path) == 4
  assert calls == []


def test_s9_approximate_read_when_off_raises_a_clear_error(project):
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  with IsauraReader(model_id=NARROW, model_version=v, bucket=b, input_csv=None, approximate=True) as r:
    with pytest.raises(IsauraError, match="ISAURA_NNS_ENDPOINT"):
      r.read(df=pd.DataFrame({"input": [mol(0)]}))


def test_s9_insert_post_has_a_timeout_when_on(monkeypatch):
  import isaura.nns as nns
  seen = {}

  class Resp:
    text = "ok"

  def post(self, url, **kw):
    seen.update(kw)
    return Resp()

  monkeypatch.setattr(nns, "NNS_ENDPOINT_BASE", "http://nns.invalid")
  monkeypatch.setattr("requests.sessions.Session.post", post)
  monkeypatch.setattr(nns, "start_build_index", lambda *a, **k: {})
  monkeypatch.setattr(nns, "build_index_status", lambda *a, **k: {})
  nns.post_apprx(pd.DataFrame({"input": ["C"]}), "coll")
  assert seen["timeout"] is not None and all(t for t in seen["timeout"])


# --- S5: one retry policy (boto's) -----------------------------------------------------------------
def test_s5_failed_upload_is_tried_once_and_named(project, monkeypatch, tmp_path):
  from isaura.storage import MinioStore
  b, store = project["bucket"], project["store"]
  calls = []

  def refuse(self, local, bucket, key, *a, **k):
    calls.append(key)
    raise OSError("simulated outage")

  bi = BloomIndex(store, b, "m/v1/tranches", str(tmp_path))
  bi.register("C")
  monkeypatch.setattr(MinioStore, "upload_file", refuse)
  with pytest.raises(RuntimeError, match="bloom filter upload to .*bloom.pkl failed: simulated outage"):
    bi.persist()
  assert calls == ["m/v1/tranches/bloom.pkl"]  # boto retries each request; isaura adds no loop


# --- S4: catalog and stats count and size the same way ---------------------------------------------
def test_s4_catalog_and_stats_agree_and_fall_back_to_footers(project):
  from isaura.admin import IsauraInspect, IsauraStat
  b, v, store = project["bucket"], project["version"], project["store"]
  write(NARROW, v, b, narrow_rows(range(5)))
  write(NARROW, v, b, narrow_rows(range(5, 8)))  # a second write session: a second chunk
  row = IsauraInspect(project_name=b).inspect_models(b)[0]
  stat = IsauraStat(project_name=b, include_columns=False).compute()["models"][0]
  assert row["entries"] == stat["molecules"] == catalog_entries(store, b, NARROW, v) == 8
  listed = sum(o["Size"] for o in store.list_keys(b, f"{NARROW}/{v}/"))
  assert stat["total_bytes"] == listed  # every file of the model, as catalog's size
  store.client.delete_object(Bucket=b, Key=f"{get_base(NARROW, v)}/{CATALOG_FILE}")
  assert IsauraInspect(project_name=b).inspect_models(b)[0]["entries"] == 8  # from the chunk footers


def test_s4_a_model_id_limits_the_listing(project):
  from isaura.admin import IsauraInspect
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(3)))
  assert IsauraInspect(model_id="_", model_version="_").inspect_models(b) == []  # ersilia's call
  assert [r["model"] for r in IsauraInspect(model_id=NARROW).inspect_models(b)] == [f"{NARROW}/{v}"]


# --- S2/S3: one writer core ------------------------------------------------------------------------
@pytest.mark.parametrize("model,rows", KINDS)
def test_s1_streamed_ordered_read_matches_the_small_read(project, model, rows, monkeypatch):
  # S1: large reads (streamed, reordered on disk) return exactly what small reads return.
  b, v = project["bucket"], project["version"]
  write(model, v, b, rows(range(0, 20)))
  write(model, v, b, rows(range(20, 40)))  # two chunks, so store order differs from input order
  ask = [mol(i) for i in range(39, -1, -3)] + [mol(999), mol(5), mol(5)]
  small = read(model, v, b, ask)
  monkeypatch.setattr("isaura.read.STREAM_PARQUET_THRESHOLD", 1)
  big = read(model, v, b, ask)
  pd.testing.assert_frame_equal(big, small)
  assert list(big["input"]) == ask


@pytest.mark.parametrize("model,rows", KINDS)
def test_s1_copy_reads_through_the_reader(project, model, rows):
  # S1: copy uses the reader's engine; a tagged molecule with no stored row is skipped.
  b, v, store = project["bucket"], project["version"], project["store"]
  write(model, v, b, rows(range(6)))
  tags = [{"input": mol(i), "access": "public"} for i in [*range(6), 99]]
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump(tags, f)
  store.upload_file(f.name, b, f"{get_base(model, v)}/{ACCESS_FILE}")
  os.remove(f.name)
  with IsauraCopy(model_id=model, model_version=v, bucket=b) as c:
    assert c.copy() == (0, 6)
  ids = [mol(i) for i in range(6)]
  pd.testing.assert_frame_equal(read(model, v, LOCAL_PUB, ids), read(model, v, b, ids))


# --- WS4.1: reads reuse local copies of unchanged small files ----------------------------------------


def _record_downloads(monkeypatch):
  from isaura.storage import MinioStore

  keys, orig = [], MinioStore.download_file

  def recording(self, bucket, key, local):
    keys.append(key)
    return orig(self, bucket, key, local)

  monkeypatch.setattr(MinioStore, "download_file", recording)
  return keys


SMALL = ("bloom.pkl", "index.sqlite")


def test_ws4_read_reuses_unchanged_small_files(project, monkeypatch, tmp_path):
  monkeypatch.setattr("isaura.cache.CACHE_DIR", str(tmp_path / "cache"))
  b, v = project["bucket"], project["version"]
  write(WIDE, v, b, wide_rows(range(0, 30)))
  keys = _record_downloads(monkeypatch)
  query = [mol(i) for i in (3, 0, 12, 3)]
  first = read(WIDE, v, b, query)
  assert sorted(k.rsplit("/", 1)[-1] for k in keys if k.endswith(SMALL)) == sorted(SMALL)
  keys.clear()
  second = read(WIDE, v, b, query)
  assert not [k for k in keys if k.endswith(SMALL)], keys  # unchanged: served locally
  pd.testing.assert_frame_equal(first, second)
  assert (os.stat(tmp_path / "cache").st_mode & 0o777) == 0o700  # lists molecules: owner only

  write(WIDE, v, b, wide_rows(range(30, 40)))  # new versions of both files
  keys.clear()
  third = read(WIDE, v, b, [mol(35), mol(3)])
  assert sorted(k.rsplit("/", 1)[-1] for k in keys if k.endswith(SMALL)) == sorted(SMALL)
  assert list(third["key"]) == ["key0035", "key0003"]


def test_ws4_cache_off_downloads_every_time(project, monkeypatch, tmp_path):
  monkeypatch.setattr("isaura.cache.CACHE_DIR", str(tmp_path / "cache"))
  monkeypatch.setattr("isaura.cache.CACHE_MAX_GB", 0)
  b, v = project["bucket"], project["version"]
  write(WIDE, v, b, wide_rows(range(0, 10)))
  keys = _record_downloads(monkeypatch)
  read(WIDE, v, b, [mol(1)])
  read(WIDE, v, b, [mol(1)])
  assert sum(k.endswith("index.sqlite") for k in keys) == 2
  assert not os.path.exists(tmp_path / "cache")


def test_ws4_cache_keeps_one_version_per_file_and_evicts_oldest(tmp_path, monkeypatch):
  from isaura import cache

  monkeypatch.setattr("isaura.cache.CACHE_DIR", str(tmp_path / "cache"))
  monkeypatch.setattr("isaura.cache.CACHE_MAX_GB", 2.5 / 1024)  # 2.5 MB

  class S:
    def cache_id(self):
      return "fake"

  src = tmp_path / "f"
  src.write_bytes(b"x" * 1024**2)  # 1 MB
  d = tmp_path / "cache" / "fake" / "b" / "m"
  cache._keep(str(src), S(), "b", "m/a", "e1")
  cache._keep(str(src), S(), "b", "m/a", "e2")  # a new version replaces the old one
  assert os.listdir(d) == [os.path.basename(cache._entry(S(), "b", "m/a", "e2"))]
  os.utime(cache._entry(S(), "b", "m/a", "e2"), (1, 1))  # least recently used
  cache._keep(str(src), S(), "b", "m/b", "e1")
  cache._keep(str(src), S(), "b", "m/c", "e1")  # 3 MB > 2.5 MB: the oldest goes
  assert sorted(n.split(".")[0] for n in os.listdir(d)) == ["b", "c"]


def test_ws4_narrow_read_reads_footer_not_chunk(project, monkeypatch):
  """WS4.2: finding the molecule column reads a chunk footer; no chunk file is downloaded."""
  b, v = project["bucket"], project["version"]
  write(NARROW, v, b, narrow_rows(range(0, 20)))
  keys = _record_downloads(monkeypatch)
  out = read(NARROW, v, b, [mol(4), mol(1), "not-stored"])
  assert not [k for k in keys if "chunk_" in k], keys
  assert list(out["key"].iloc[:2]) == ["key0004", "key0001"] and out["key"].isna().iloc[2]
