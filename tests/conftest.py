import json
import os
import shutil
import socket
import subprocess
import tempfile
import time
import urllib.request
import uuid

import pytest

# --- Isolation: runs before any test module imports isaura -------------------------------
# const.py loads ~/.isaura/.env with override=True. On a dev machine that file points at the
# real cloud store, so every test session gets an empty home and a throwaway MinIO instead.
_REAL_ENV = dict(os.environ)
_TEST_HOME = tempfile.mkdtemp(prefix="isaura_test_home_")
os.makedirs(os.path.join(_TEST_HOME, ".isaura"))
with open(os.path.join(_TEST_HOME, ".isaura", ".env"), "w") as f:
  f.write("# isolated test config: every setting comes from the environment\n")


def _free_port():
  with socket.socket() as s:
    s.bind(("127.0.0.1", 0))
    return s.getsockname()[1]


# Same image as `isaura engine`: MinIO no longer publishes images, so it is built from source.
S3_RELEASE = "RELEASE.2025-09-07T16-13-09Z"
S3_IMAGE = f"isaura-minio:{S3_RELEASE}"
_CONFIGS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "isaura", "configs")
S3_PORT = _free_port()
S3_ENDPOINT = f"http://127.0.0.1:{S3_PORT}"
S3_KEY, S3_SECRET = "isauratest", "isauratest123"
LOCAL_PUB, LOCAL_PRI = "test-local-public", "test-local-private"

# Drop every isaura setting from the real shell (new and old names), then set the test ones.
_SETTING = ("ISAURA_", "MINIO_", "DEFAULT_BUCKET", "DEFAULT_PRIVATE", "NNS_")
for _k in [k for k in os.environ if k.startswith(_SETTING) and not k.startswith("ISAURA_TEST_")]:
  os.environ.pop(_k)
os.environ.update({
  "HOME": _TEST_HOME,
  "ISAURA_MINIO_ENDPOINT": S3_ENDPOINT,
  "ISAURA_MINIO_ENDPOINT_CLOUD": S3_ENDPOINT,
  "ISAURA_MINIO_LOCAL_AK": S3_KEY,
  "ISAURA_MINIO_LOCAL_SK": S3_SECRET,
  "ISAURA_MINIO_CLOUD_AK": S3_KEY,
  "ISAURA_MINIO_CLOUD_SK": S3_SECRET,
  "ISAURA_MINIO_PRIV_CLOUD_AK": S3_KEY,
  "ISAURA_MINIO_PRIV_CLOUD_SK": S3_SECRET,
  # Local canonical buckets differ from push's hardcoded cloud names (isaura-public/private),
  # so one MinIO can play both the local and the cloud store.
  "ISAURA_DEFAULT_BUCKET_NAME": LOCAL_PUB,
  "ISAURA_DEFAULT_PRIVATE_BUCKET_NAME": LOCAL_PRI,
  "ISAURA_NNS_ENDPOINT": "http://127.0.0.1:9",  # nothing listens: NNS calls fail fast and are logged
})

import isaura.const as _const  # noqa: E402

if {_const.MINIO_ENDPOINT, _const.MINIO_ENDPOINT_CLOUD} != {S3_ENDPOINT}:
  pytest.exit("isaura config is not isolated: refusing to run tests against a real store", returncode=3)

def pytest_sessionfinish(session, exitstatus):
  shutil.rmtree(_TEST_HOME, ignore_errors=True)


# --- Existing CLI workflow tests ---------------------------------------------------------------
MODEL = os.getenv("ISAURA_TEST_MODEL", "eos3b5e")
VERSION = os.getenv("ISAURA_TEST_VERSION", "v1")
SRC = os.getenv("ISAURA_TEST_BUCKET", "isaura-test")
INPUT = os.getenv("ISAURA_TEST_INPUT", "tests/data.csv")


@pytest.fixture(scope="session")
def cfg(s3):
  return {"model": MODEL, "version": VERSION, "src": SRC, "input": INPUT}


@pytest.fixture(scope="session")
def state():
  return {}


# --- Throwaway MinIO ---------------------------------------------------------------------------
def _ready(timeout=60):
  deadline = time.time() + timeout
  while time.time() < deadline:
    try:
      with urllib.request.urlopen(f"{S3_ENDPOINT}/minio/health/ready", timeout=2) as r:
        if r.status == 200:
          return True
    except Exception:
      time.sleep(0.5)
  return False


@pytest.fixture(scope="session")
def s3():
  """A fresh MinIO in docker for the whole session, removed afterwards."""
  if shutil.which("docker") is None:
    pytest.skip("docker is needed for the MinIO-backed tests")
  have = subprocess.run(["docker", "image", "inspect", S3_IMAGE], env=_REAL_ENV, capture_output=True)
  if have.returncode != 0:
    build = [
      "docker", "build", "-t", S3_IMAGE, "--build-arg", f"MINIO_RELEASE={S3_RELEASE}",
      "-f", os.path.join(_CONFIGS, "minio.Dockerfile"), _CONFIGS,
    ]
    r = subprocess.run(build, env=_REAL_ENV, capture_output=True, text=True)
    if r.returncode != 0:
      pytest.skip(f"could not build {S3_IMAGE}: {r.stderr.strip()[-500:]}")
  name = f"isaura-test-{uuid.uuid4().hex[:8]}"
  cmd = [
    "docker", "run", "-d", "--rm", "--name", name, "-p", f"127.0.0.1:{S3_PORT}:9000",
    "-e", f"MINIO_ROOT_USER={S3_KEY}", "-e", f"MINIO_ROOT_PASSWORD={S3_SECRET}",
    S3_IMAGE, "server", "/data",
  ]
  r = subprocess.run(cmd, env=_REAL_ENV, capture_output=True, text=True)
  if r.returncode != 0:
    pytest.skip(f"could not start MinIO: {r.stderr.strip()}")
  try:
    if not _ready():
      pytest.fail("MinIO did not become ready")
    from isaura.base import MinioStore

    store = MinioStore()
    for b in (LOCAL_PUB, LOCAL_PRI):
      store.ensure_bucket(b)
    yield store
  finally:
    subprocess.run(["docker", "rm", "-f", name], env=_REAL_ENV, capture_output=True)


# --- Fake models (no GitHub) -------------------------------------------------------------------
FAKE_MODELS = {
  "eosnarw": [("score", "float"), ("count", "integer"), ("label", "string")],
  "eoswide": [(f"f{i:03d}", "float") for i in range(120)],
}


class _Resp:
  def __init__(self, text, status_code=200):
    self.text, self.status_code = text, status_code


def _fake_github_get(mid, file):
  cols = FAKE_MODELS.get(mid)
  if cols is None:
    return _Resp("", 404)
  if file == _const.METADATA_JSON:
    return _Resp(json.dumps({"Identifier": mid, "Output Dimension": len(cols)}))
  if file == _const.RUN_COLUMNS_FILE:
    lines = ["name,type,direction,description"] + [f"{n},{t},,x" for n, t in cols]
    return _Resp("\n".join(lines) + "\n")
  return _Resp("", 404)


@pytest.fixture
def fake_models(monkeypatch):
  import isaura.metadata

  monkeypatch.setattr(isaura.metadata, "_github_get", _fake_github_get)
  return FAKE_MODELS


@pytest.fixture
def project(s3, fake_models):
  """A fresh project bucket (public access) plus a unique model version for this test."""
  bucket = f"proj-{uuid.uuid4().hex[:10]}"
  s3.ensure_bucket(bucket)
  set_project_access(s3, bucket, "public")
  return {"store": s3, "bucket": bucket, "version": f"v{uuid.uuid4().hex[:8]}"}


def set_project_access(store, bucket, access):
  with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
    json.dump({"access": access}, f)
  store.upload_file(f.name, bucket, _const.ACCESS_FILE)
  os.remove(f.name)
