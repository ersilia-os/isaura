import csv
import json
import subprocess
import tempfile
import pandas as pd
import pytest
from click.testing import CliRunner
from isaura.const import DEFAULT_BUCKET_NAME as PUB
from pandas.testing import assert_frame_equal


def cli(*args):
  r = subprocess.run(["isaura", *args], capture_output=True, text=True)
  assert r.returncode == 0, f"isaura {' '.join(args)}\n--- stderr ---\n{r.stderr.strip()}"
  return r


def cli_fails(*args):
  """Run a CLI command and assert it exits with a non-zero code."""
  r = subprocess.run(["isaura", *args], capture_output=True, text=True)
  assert r.returncode != 0, f"Expected failure but command succeeded: isaura {' '.join(args)}"
  return r


def load_inputs(path):
  with open(path, newline="") as f:
    return {(row.get("input") or row.get("smiles", "")).strip() for row in csv.DictReader(f)} - {""}


def input_col(df):
  return "input" if "input" in df.columns else "smiles"


def normalized(df):
  ic = input_col(df)
  return df.sort_values(ic).reset_index(drop=True)


def test_0_create_project(cfg, state):
  cli("create", "-pn", cfg["src"], "--access", "public")
  state["created"] = True


def test_1_write(cfg, state):
  if not state.get("created"):
    pytest.skip("project creation did not pass")
  cli(
    "write",
    "-m",
    cfg["model"],
    "-v",
    cfg["version"],
    "-pn",
    cfg["src"],
    "-i",
    cfg["input"],
  )
  state["wrote"] = True


def test_2_read(cfg, state):
  if not state.get("wrote"):
    pytest.skip("write did not pass")
  out = tempfile.mktemp(suffix=".csv")
  state["read_out"] = out
  cli("read", "-m", cfg["model"], "-v", cfg["version"], "-pn", cfg["src"], "-i", cfg["input"], "-o", out)
  df = pd.read_csv(out)
  original = pd.read_csv(cfg["input"])
  assert len(df) > 0, "read returned 0 rows"
  wanted = load_inputs(cfg["input"])
  got = set(df[input_col(df)].astype(str))
  assert wanted.issubset(got), f"inputs missing from output: {wanted - got}"
  cols = [c for c in original.columns if c in df.columns]
  assert cols, "read output does not share columns with input"
  assert_frame_equal(normalized(df[cols]), normalized(original[cols]), check_dtype=False, check_like=False)
  state["read_rows"] = len(df)


def test_3_read_batched(cfg, state):
  if not state.get("wrote"):
    pytest.skip("write did not pass")
  from isaura.manage import IsauraReader

  reader = IsauraReader(
    model_id=cfg["model"],
    model_version=cfg["version"],
    bucket=cfg["src"],
    input_csv=cfg["input"],
    approximate=False,
  )
  chunks = list(reader.read_batched(batch_size=3))
  assert chunks, "read_batched yielded no chunks"
  total = sum(len(c) for c in chunks)
  assert total == state.get("read_rows", total), f"batched total {total} != read total {state['read_rows']}"


def test_4_inspect(cfg, state):
  if not state.get("wrote"):
    pytest.skip("write did not pass")
  out = tempfile.mktemp(suffix=".csv")
  cli(
    "inspect",
    "--model-id", cfg["model"],
    "-v", cfg["version"],
    "-pn", cfg["src"],
    "-i", cfg["input"],
    "-o", out,
  )
  df = pd.read_csv(out)
  assert len(df) > 0, "inspect returned empty result"


def test_5_persist(cfg, state):
  if not state.get("wrote"):
    pytest.skip("write did not pass")
  cli("persist", "-m", cfg["model"], "-v", cfg["version"], "-pn", cfg["src"])
  state["persisted"] = True


def test_6_destroy_model(cfg, state):
  if not state.get("persisted"):
    pytest.skip("persist did not pass")
  cli("destroy", "-m", cfg["model"], "-v", cfg["version"], "-pn", PUB, "--yes")


def test_7_destroy_project(cfg, state):
  # --yes does not skip the question for a whole project, so answer it
  r = subprocess.run(["isaura", "destroy", "-pn", cfg["src"], "--yes"], input="y\n", capture_output=True, text=True)
  assert r.returncode == 0, r.stderr.strip()


def test_8_stats_writes_model_sizes(monkeypatch, tmp_path):
  from isaura.cli import cli as isaura_cli

  from isaura.manage import IsauraInspect

  class FakeInspect(IsauraInspect):  # real listing and counting (S4), fake storage
    def __init__(self, *args, **kwargs):
      super().__init__(cloud=kwargs.get("cloud", False))

    def buckets(self):
      return ["isaura-test"]

    def load_index(self, bucket, model_id, model_version):
      return {"A": [1, 1], "B": [1, 1]}

    def iter_object_meta(self, bucket, prefix=""):
      return iter([
        {"Key": "eos3b5e/v1/tranches/data/chunk_1.parquet", "Size": 1073741824},
        {"Key": "eos3b5e/v1/tranches/index.json", "Size": 512},
      ])

    def parquet_num_rows(self, bucket, key, size=None):
      return 2  # no catalog.json: counted from the chunk footer

    def parquet_columns(self, bucket, parquet_key):
      return ["input", "mol_weight"]

  from isaura.base import MinioStore
  monkeypatch.setattr("isaura.manage.IsauraInspect", FakeInspect)
  monkeypatch.setattr("isaura.manage.fetch_schema_from_github", lambda mid: {"id": mid})
  monkeypatch.setattr(MinioStore, "require_bucket", lambda self, b: None)

  out_dir = tmp_path / "stats"
  runner = CliRunner()
  result = runner.invoke(
    isaura_cli,
    ["stats", "-pn", "isaura-test", "-o", str(out_dir)],
  )

  assert result.exit_code == 0, result.output
  files = list(out_dir.glob("isaura_stats_*.json"))
  assert len(files) == 1
  data = json.loads(files[0].read_text(encoding="utf-8"))
  assert data["models_total"] == 1
  assert data["models"][0]["total_bytes"] == 1073742336
  assert data["models"][0]["total_gb"] == 1.000000
  assert data["models"][0]["molecules"] == 2 and data["models"][0]["n_columns"] == 2


# ---------------------------------------------------------------------------
# Negative tests
# ---------------------------------------------------------------------------

class TestWriteNegative:
  def test_write_missing_model_id(self, cfg):
    """write without --model-id must fail."""
    cli_fails("write", "-pn", cfg["src"], "-v", cfg["version"], "-i", cfg["input"])

  def test_write_missing_project_name(self, cfg):
    """write without --project-name must fail."""
    cli_fails("write", "-m", cfg["model"], "-v", cfg["version"], "-i", cfg["input"])

  def test_write_missing_input(self, cfg):
    """write without --input must fail."""
    cli_fails("write", "-m", cfg["model"], "-v", cfg["version"], "-pn", cfg["src"])

  def test_write_model_filename_mismatch(self, cfg, tmp_path):
    """write where filename contains a different model ID must fail."""
    wrong = tmp_path / "eos9999_output.csv"
    wrong.write_text("input,value\nCCO,1.0\n")
    cli_fails("write", "-m", cfg["model"], "-v", cfg["version"], "-pn", cfg["src"], "-i", str(wrong))


class TestReadNegative:
  def test_read_missing_model_id(self, cfg):
    """read without --model-id must fail."""
    cli_fails("read", "-pn", cfg["src"], "-i", cfg["input"])

  def test_read_missing_project_name(self, cfg):
    """read without --project-name must fail."""
    cli_fails("read", "-m", cfg["model"], "-i", cfg["input"])

  def test_read_missing_input(self, cfg):
    """read without --input must fail."""
    cli_fails("read", "-m", cfg["model"], "-pn", cfg["src"])

  def test_read_model_filename_mismatch(self, cfg, tmp_path):
    """read where output filename contains a different model ID must fail."""
    out = tmp_path / "eos9999_output.csv"
    cli_fails("read", "-m", cfg["model"], "-pn", cfg["src"], "-i", cfg["input"], "-o", str(out))


class TestInspectNegative:
  def test_inspect_missing_model_id(self, cfg):
    """inspect without --model_id must fail."""
    cli_fails("inspect", "-v", cfg["version"], "--access", "public", "-i", cfg["input"], "-o", "out.csv")

  def test_inspect_missing_input(self, cfg):
    """inspect without --input must fail."""
    cli_fails("inspect", "--model_id", cfg["model"], "-v", cfg["version"], "--access", "public", "-o", "out.csv")

  def test_inspect_missing_output(self, cfg):
    """inspect without --output must fail."""
    cli_fails("inspect", "--model_id", cfg["model"], "-v", cfg["version"], "--access", "public", "-i", cfg["input"])

  def test_inspect_missing_access(self, cfg):
    """inspect without --access (and no --project-name) must fail."""
    cli_fails("inspect", "--model_id", cfg["model"], "-v", cfg["version"], "-i", cfg["input"], "-o", "out.csv")


class TestDestroyNegative:
  def test_destroy_model_without_version(self, cfg):
    """destroy with --model-id but without --version must fail."""
    cli_fails("destroy", "-pn", cfg["src"], "-m", cfg["model"], "--yes")

  def test_destroy_reserved_bucket_without_model(self, cfg):
    """destroy of a canonical bucket without specifying a model must fail."""
    r = cli_fails("destroy", "-pn", PUB, "--yes")
    assert "reserved" in r.stdout

  def test_destroy_missing_project_name(self, cfg):
    """destroy without --project-name must fail."""
    cli_fails("destroy", "-m", cfg["model"], "-v", cfg["version"], "--yes")


class TestCatalogNegative:
  def test_catalog_missing_project_name(self):
    """catalog without --project-name must print an error and exit non-zero (R9)."""
    r = subprocess.run(["isaura", "catalog"], capture_output=True, text=True)
    assert r.returncode != 0
    combined = r.stdout + r.stderr
    assert "project" in combined.lower(), "Expected a helpful message about missing project name"


class TestStatsNegative:
  def test_stats_missing_project_name(self, tmp_path):
    """stats without --project-name must fail."""
    cli_fails("stats", "-o", str(tmp_path))

  def test_stats_missing_output_dir(self, cfg):
    """stats without --output-dir must fail."""
    cli_fails("stats", "-pn", cfg["src"])
