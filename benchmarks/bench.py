"""isaura benchmark harness (optimisation plan, workstream 0). Usage: see benchmarks/README.md."""

import argparse
import datetime
import fnmatch
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
import threading
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from urllib.request import urlopen

REPO = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO / "benchmarks" / "results"
BENCH_DIR = Path(os.getenv("ISAURA_BENCH_DIR", Path.home() / "isaura-bench"))
USER_ENV = Path.home() / ".isaura" / ".env"

MINIO_IMAGE = "quay.io/minio/minio:RELEASE.2025-09-07T16-13-09Z"
BENCH_AK, BENCH_SK = "benchadmin", "benchadmin123"
SERVERS = {"local": ("isaura-bench-local", 9100), "cloud": ("isaura-bench-cloud", 9200)}

MODELS = {"narrow": ("eos8a4x", "v1"), "wide": ("eos5axz", "v1")}
REMOTE_BUCKET = "isaura-public"  # read-only source on the real remote
MIRROR = "bench-mirror"  # bench-cloud copy of the remote models (pull / cloud-read source)
WRITE = "bench-write"  # bench-local target of write cases, source of local reads and push
SNAPSHOT = "bench-snapshot"  # pristine copy of WRITE taken after write_full
SAMPLES = (1_000, 10_000, 100_000)
SMALL_BATCHES, SMALL_BATCH_ROWS = 20, 1_000
SEED = 42
HARNESS_VERSION = "1"  # bump when a change makes new numbers incomparable with old ones


@dataclass
class Case:
  name: str
  op: str
  input: str
  bucket: str
  prepare: str = "none"  # fresh | restore | present | wipe_cloud_push | fresh_pull
  target: str = "local"  # local | cloud | remote
  repeat: int = 1
  env: dict = field(default_factory=dict)
  opt_in: bool = False
  warm: bool = False  # one untimed run first, so the read cache (WS4.1) holds the model's small files


CASES = [
  Case("write_full", "write_csv", "full.csv", WRITE, prepare="fresh"),
  Case("write_20x1k", "write_batches", "new_20k.csv", WRITE, prepare="restore"),
  Case("read_1k", "read_api", "sample_1000.csv", WRITE, prepare="present", repeat=3),
  Case("read_10k", "read_api", "sample_10000.csv", WRITE, prepare="present", repeat=3),
  Case("read_100k", "read_api", "sample_100000.csv", WRITE, prepare="present"),
  Case("read_full", "read_stream", "all.csv", WRITE, prepare="present"),
  Case("read_full_csv", "read_csv", "all.csv", WRITE, prepare="present"),
  Case("read_1k_warm", "read_api", "sample_1000.csv", WRITE, prepare="present", repeat=3, warm=True),
  Case("read_cloud_1k", "read_api", "sample_1000.csv", MIRROR, target="cloud", repeat=3),
  Case("read_cloud_1k_warm", "read_api", "sample_1000.csv", MIRROR, target="cloud", repeat=3, warm=True),
  Case("read_cloud_10k", "read_api", "sample_10000.csv", MIRROR, target="cloud"),
  # push reads the local "public" bucket (DEFAULT_BUCKET_NAME) but always writes cloud isaura-public.
  Case("push", "push", "", WRITE, prepare="wipe_cloud_push", env={"DEFAULT_BUCKET_NAME": WRITE, "DEFAULT_PRIVATE_BUCKET_NAME": "bench-none"}),
  Case("pull_full", "pull", "all.csv", MIRROR, prepare="fresh_pull", target="cloud"),
  Case("pull_remote_full", "pull", "all.csv", REMOTE_BUCKET, prepare="fresh_pull", target="remote", opt_in=True),
]
PRESETS = {"quick": ["write_20x1k", "read_1k", "read_10k", "read_100k", "read_cloud_1k", "read_cloud_10k"]}

RESULT_COLS = [
  "label", "harness_version", "date", "isaura_version", "git_commit", "case", "model", "kind", "repeat", "n_inputs", "status", "error",
  "wall_s", "total_s", "import_s", "peak_rss_mb", "rows_out", "rows_found", "entries_after", "chunks_after",
  "local_requests", "local_get", "local_put", "local_list", "local_head", "local_down_mb", "local_up_mb",
  "cloud_requests", "cloud_get", "cloud_put", "cloud_list", "cloud_head", "cloud_down_mb", "cloud_up_mb",
  "net_rx_mb", "net_tx_mb",
]


# ---------- helpers ----------

def read_user_env():
  if not USER_ENV.exists():
    return {}
  out = {}
  for line in USER_ENV.read_text().splitlines():
    line = line.strip()
    if line and not line.startswith("#") and "=" in line:
      k, v = line.split("=", 1)
      out[k.strip()] = v.strip().strip('"').strip("'")
  # isaura >= 2.5 writes ISAURA_<NAME>; return every setting under its old name too.
  for k, v in list(out.items()):
    if k.startswith("ISAURA_"):
      out.setdefault(k[len("ISAURA_"):], v)
  return out


def with_new_names(settings):
  """Old isaura setting names plus their ISAURA_ names, so any isaura version under test reads them."""
  return {**settings, **{f"ISAURA_{k}": v for k, v in settings.items()}}


def s3(server=None, endpoint=None, ak=BENCH_AK, sk=BENCH_SK):
  import boto3
  from botocore.config import Config

  endpoint = endpoint or f"http://127.0.0.1:{SERVERS[server][1]}"
  return boto3.client(
    "s3", endpoint_url=endpoint, aws_access_key_id=ak, aws_secret_access_key=sk, region_name="us-east-1",
    config=Config(max_pool_connections=32, retries={"mode": "adaptive", "max_attempts": 5}),
  )


def list_keys(client, bucket, prefix):
  pages = client.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix)
  return [o for p in pages for o in p.get("Contents", [])]


def ensure_bucket(client, bucket, access=None):
  try:
    client.head_bucket(Bucket=bucket)
  except Exception:
    client.create_bucket(Bucket=bucket)
  if access:  # project bucket marker, as `isaura create` writes it
    client.put_object(Bucket=bucket, Key="access.json", Body=json.dumps({"access": access}).encode())


def delete_prefix(client, bucket, prefix):
  try:
    keys = [{"Key": o["Key"]} for o in list_keys(client, bucket, prefix)]
  except client.exceptions.NoSuchBucket:
    return
  for i in range(0, len(keys), 1000):
    client.delete_objects(Bucket=bucket, Delete={"Objects": keys[i : i + 1000], "Quiet": True})


def copy_prefix(client, src_bucket, dst_bucket, prefix):
  from concurrent.futures import ThreadPoolExecutor

  keys = [o["Key"] for o in list_keys(client, src_bucket, prefix)]
  with ThreadPoolExecutor(16) as pool:
    list(pool.map(lambda k: client.copy({"Bucket": src_bucket, "Key": k}, dst_bucket, k), keys))
  return len(keys)


def scrape(server):
  """Cumulative S3 request counts and traffic (v3 metrics are live; v2 is cached for ~10 s)."""
  port = SERVERS[server][1]
  text = urlopen(f"http://127.0.0.1:{port}/minio/metrics/v3/api/requests", timeout=30).read().decode()
  c = Counter()
  for line in text.splitlines():
    if line.startswith("#") or 'type="s3"' not in line:
      continue
    val = float(line.rsplit(" ", 1)[1])
    if line.startswith("minio_api_requests_total{"):
      c["req:" + re.search(r'name="([^"]+)"', line).group(1).lower()] += val
    elif line.startswith("minio_api_requests_traffic_sent_bytes"):
      c["sent"] += val
    elif line.startswith("minio_api_requests_traffic_received_bytes"):
      c["recv"] += val
  return c


def summarize_traffic(delta, prefix):
  req = {k[4:]: v for k, v in delta.items() if k.startswith("req:")}

  def pick(*names):
    return int(sum(req.get(n, 0) for n in names))

  return {
    f"{prefix}_requests": int(sum(req.values())),
    f"{prefix}_get": pick("getobject"),
    f"{prefix}_put": pick("putobject", "putobjectpart", "newmultipartupload", "completemultipartupload", "copyobject"),
    f"{prefix}_list": pick("listobjectsv2", "listobjectsv1"),
    f"{prefix}_head": pick("headobject", "headbucket"),
    f"{prefix}_down_mb": round(delta.get("sent", 0) / 1e6, 2),
    f"{prefix}_up_mb": round(delta.get("recv", 0) / 1e6, 2),
  }


def netdev(iface="tailscale0"):
  for line in Path("/proc/net/dev").read_text().splitlines():
    if line.strip().startswith(iface + ":"):
      f = line.split(":", 1)[1].split()
      return int(f[0]), int(f[8])
  return None


def git_commit():
  try:
    sha = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], text=True).strip()
    dirty = subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain", "--", "isaura"], text=True).strip()
    return sha + ("-dirty" if dirty else "")
  except Exception:
    return "unknown"


def isaura_version():
  """Version of the checked-out code (installed metadata can be stale for editable installs)."""
  import tomllib

  return tomllib.loads((REPO / "pyproject.toml").read_text())["project"]["version"]


def bench_home():
  """HOME for case subprocesses: an empty isaura .env so all config comes from the process env."""
  home = BENCH_DIR / "home"
  (home / ".isaura").mkdir(parents=True, exist_ok=True)
  (home / ".isaura" / ".env").write_text("# isaura benchmark: config comes from the process environment\n")
  duck = home / ".duckdb"
  if not duck.exists() and (Path.home() / ".duckdb").exists():
    duck.symlink_to(Path.home() / ".duckdb")  # reuse installed httpfs
  return home


def case_env(case):
  env = dict(os.environ)
  env["HOME"] = str(bench_home())
  env["PYTHONUNBUFFERED"] = "1"
  env.update(with_new_names({
    "MINIO_ENDPOINT": f"http://127.0.0.1:{SERVERS['local'][1]}",
    "MINIO_LOCAL_AK": BENCH_AK, "MINIO_LOCAL_SK": BENCH_SK,
    "MINIO_ENDPOINT_CLOUD": f"http://127.0.0.1:{SERVERS['cloud'][1]}",
    "MINIO_CLOUD_AK": BENCH_AK, "MINIO_CLOUD_SK": BENCH_SK,
    "MINIO_PRIV_CLOUD_AK": BENCH_AK, "MINIO_PRIV_CLOUD_SK": BENCH_SK,
    "DEFAULT_BUCKET_NAME": "isaura-public", "DEFAULT_PRIVATE_BUCKET_NAME": "isaura-private",
  }))
  if case.target == "remote":
    if case.op not in ("pull", "read_api", "read_stream", "read_csv"):
      raise RuntimeError(f"{case.name}: only read-only ops may target the real remote store")
    user = read_user_env()
    for k in ("MINIO_ENDPOINT_CLOUD", "MINIO_CLOUD_AK", "MINIO_CLOUD_SK", "MINIO_PRIV_CLOUD_AK", "MINIO_PRIV_CLOUD_SK"):
      if k in user:
        env.update(with_new_names({k: user[k]}))
  env.update(with_new_names(case.env))
  return env


# ---------- setup ----------

def start_servers():
  for name, port in SERVERS.values():
    running = subprocess.run(["docker", "ps", "-q", "-f", f"name=^{name}$"], capture_output=True, text=True).stdout.strip()
    if running:
      continue
    subprocess.run(["docker", "rm", "-f", name], capture_output=True)
    data = BENCH_DIR / "minio" / name
    data.mkdir(parents=True, exist_ok=True)
    subprocess.run([
      "docker", "run", "-d", "--name", name, "-p", f"{port}:9000", "-v", f"{data}:/data",
      "-e", f"MINIO_ROOT_USER={BENCH_AK}", "-e", f"MINIO_ROOT_PASSWORD={BENCH_SK}",
      "-e", "MINIO_PROMETHEUS_AUTH_TYPE=public", MINIO_IMAGE, "server", "/data",
    ], check=True, capture_output=True)
  for name, port in SERVERS.values():
    for _ in range(60):
      try:
        urlopen(f"http://127.0.0.1:{port}/minio/health/live", timeout=2)
        break
      except Exception:
        time.sleep(1)
    else:
      sys.exit(f"{name} did not become healthy on port {port}")
  print(f"servers up: {', '.join(f'{n}:{p}' for n, p in SERVERS.values())}")


def fetch_source(mid, ver):
  """Copy the model's objects from the real remote (read-only) to BENCH_DIR/source, skipping complete files."""
  user = read_user_env()
  for k in ("MINIO_ENDPOINT_CLOUD", "MINIO_CLOUD_AK", "MINIO_CLOUD_SK"):
    if k not in user:
      sys.exit(f"{k} missing in {USER_ENV}: needed to copy {mid} from the remote store")
  remote = s3(endpoint=user["MINIO_ENDPOINT_CLOUD"], ak=user["MINIO_CLOUD_AK"], sk=user["MINIO_CLOUD_SK"])
  objs = list_keys(remote, REMOTE_BUCKET, f"{mid}/{ver}/")
  if not objs:
    sys.exit(f"{mid}/{ver} not found in remote {REMOTE_BUCKET}")
  root = BENCH_DIR / "source"
  todo = [o for o in objs if not ((root / o["Key"]).exists() and (root / o["Key"]).stat().st_size == o["Size"])]
  total = sum(o["Size"] for o in todo)
  print(f"{mid}/{ver}: {len(objs)} objects, downloading {len(todo)} ({total / 1e6:.0f} MB) from the remote")
  for i, o in enumerate(todo, 1):
    dst = root / o["Key"]
    dst.parent.mkdir(parents=True, exist_ok=True)
    remote.download_file(REMOTE_BUCKET, o["Key"], str(dst) + ".part")
    os.replace(str(dst) + ".part", dst)
    if i % 20 == 0 or i == len(todo):
      print(f"  {i}/{len(todo)}")
  return [o["Key"] for o in objs]


def seed_mirror(keys):
  cloud = s3("cloud")
  ensure_bucket(cloud, MIRROR, access="public")
  have = {o["Key"]: o["Size"] for o in list_keys(cloud, MIRROR, keys[0].split("/")[0] + "/")}
  for k in keys:
    p = BENCH_DIR / "source" / k
    if have.get(k) != p.stat().st_size:
      cloud.upload_file(str(p), MIRROR, k)


def build_inputs(kind, mid, ver):
  """Write the input CSVs for one model from its stored chunks (the stored data is the ground truth)."""
  import numpy as np
  import pyarrow as pa
  import pyarrow.csv as pacsv
  import pyarrow.parquet as pq

  out = BENCH_DIR / "inputs" / kind
  out.mkdir(parents=True, exist_ok=True)
  chunks = sorted((BENCH_DIR / "source" / mid / ver).rglob("chunk_*.parquet"), key=lambda p: int(re.findall(r"\d+", p.stem)[0]))
  if (out / "full.csv").exists() and (out / "new_20k.csv").exists():
    print(f"{kind}: inputs already built in {out}")
    return
  inputs = []
  first = []
  schema = pq.read_schema(chunks[0])
  with pacsv.CSVWriter(str(out / "full.csv.part"), schema) as w:
    for p in chunks:
      t = pq.read_table(p).cast(schema)
      w.write_table(t)
      inputs.extend(t.column("input").to_pylist())
      if sum(x.num_rows for x in first) < SMALL_BATCHES * SMALL_BATCH_ROWS:
        first.append(t)
  os.replace(out / "full.csv.part", out / "full.csv")
  uniq = sorted(set(inputs))
  print(f"{kind}: {len(inputs):,} stored rows, {len(uniq):,} unique inputs, {len(chunks)} chunks")
  pacsv.write_csv(pa.table({"input": uniq}), out / "all.csv")
  rng = np.random.default_rng(SEED)
  for n in SAMPLES:
    pick = rng.choice(len(uniq), size=n, replace=False)
    pacsv.write_csv(pa.table({"input": [uniq[i] for i in pick]}), out / f"sample_{n}.csv")
  # New molecules for the small-batch case: real output rows under keys not in the store.
  t = pa.concat_tables(first).slice(0, SMALL_BATCHES * SMALL_BATCH_ROWS)
  n = t.num_rows
  t = t.set_column(t.schema.get_field_index("key"), "key", pa.array([f"BENCHKEY{i:010d}" for i in range(n)]))
  t = t.set_column(t.schema.get_field_index("input"), "input", pa.array([f"BENCH{i:06d}_{s}" for i, s in enumerate(t.column("input").to_pylist())]))
  pacsv.write_csv(t, out / "new_20k.csv")


def cmd_setup(args):
  BENCH_DIR.mkdir(parents=True, exist_ok=True)
  start_servers()
  local = s3("local")
  for b, acc in ((WRITE, "public"), (SNAPSHOT, None), (MIRROR, "public"), ("isaura-public", None)):
    ensure_bucket(local, b, access=acc)
  ensure_bucket(s3("cloud"), "isaura-public")
  for kind in args.models:
    mid, ver = MODELS[kind]
    keys = fetch_source(mid, ver)
    seed_mirror(keys)
    build_inputs(kind, mid, ver)
  bench_home()
  print(f"setup done in {BENCH_DIR}")


# ---------- run ----------

def model_present(client, bucket, mid, ver):
  return bool(list_keys(client, bucket, f"{mid}/{ver}/tranches/catalog.json"))


def prepare(case, mid, ver):
  local, cloud = s3("local"), s3("cloud")
  pref = f"{mid}/{ver}/"
  if case.prepare == "fresh":
    delete_prefix(local, WRITE, pref)
  elif case.prepare == "restore" or (case.prepare in ("present", "wipe_cloud_push") and not model_present(local, WRITE, mid, ver)):
    if not model_present(local, SNAPSHOT, mid, ver):
      raise RuntimeError(f"no snapshot of {mid}/{ver}: run write_full first")
    delete_prefix(local, WRITE, pref)
    copy_prefix(local, SNAPSHOT, WRITE, pref)
  if case.prepare == "wipe_cloud_push":
    delete_prefix(cloud, "isaura-public", pref)
  if case.prepare == "fresh_pull":
    ensure_bucket(local, case.bucket, access="public" if case.bucket != "isaura-public" else None)
    delete_prefix(local, case.bucket, pref)


def after(case, mid, ver):
  """Snapshot after write_full; return entries/chunks of the model the case produced."""
  local = s3("local")
  pref = f"{mid}/{ver}/"
  if case.name == "write_full":
    delete_prefix(local, SNAPSHOT, pref)
    copy_prefix(local, WRITE, SNAPSHOT, pref)
  where = {"push": (s3("cloud"), "isaura-public"), "pull": (local, case.bucket)}.get(case.op, (local, WRITE))
  if case.op.startswith("read"):
    return {}
  try:
    cat = json.loads(where[0].get_object(Bucket=where[1], Key=f"{pref}tranches/catalog.json")["Body"].read())
    return {"entries_after": cat.get("entries", cat.get("entry_count")), "chunks_after": cat.get("chunks", cat.get("chunk_count"))}
  except Exception:
    return {}


def run_one(case, kind, rep, log_dir, rss_cap):
  import psutil

  mid, ver = MODELS[kind]
  inputs_dir = BENCH_DIR / "inputs" / kind
  spec = {"op": case.op, "model": mid, "version": ver, "bucket": case.bucket, "target": case.target,
          "input": str(inputs_dir / case.input) if case.input else "", "tmp": str(BENCH_DIR / "tmp")}
  n_inputs = None
  if case.input:
    with open(spec["input"], "rb") as f:
      n_inputs = sum(1 for _ in f) - 1
  row = {"case": case.name, "model": mid, "kind": kind, "repeat": rep, "n_inputs": n_inputs}
  try:
    prepare(case, mid, ver)
  except Exception as e:
    return {**row, "status": "skipped", "error": str(e)[:300]}
  result_path = BENCH_DIR / "tmp" / f"result_{os.getpid()}.json"
  result_path.parent.mkdir(parents=True, exist_ok=True)
  result_path.unlink(missing_ok=True)
  # Cold by default: the read cache (WS4.1) starts empty, so numbers stay comparable with older stages.
  env = case_env(case)
  shutil.rmtree(env.get("ISAURA_CACHE_DIR", Path(env["HOME"]) / "isaura" / "isaura-cache"), ignore_errors=True)
  if case.warm:
    subprocess.run([sys.executable, __file__, "_child", json.dumps(spec), str(result_path)],
                   env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, cwd=str(BENCH_DIR), check=True)
    result_path.unlink(missing_ok=True)
  before = {s: scrape(s) for s in SERVERS}
  net0 = netdev() if case.target == "remote" else None
  log = open(log_dir / f"{kind}_{case.name}_{rep}.log", "w")
  t0 = time.perf_counter()
  p = subprocess.Popen([sys.executable, __file__, "_child", json.dumps(spec), str(result_path)],
                       env=env, stdout=log, stderr=subprocess.STDOUT, cwd=str(BENCH_DIR))
  killed = []
  done = threading.Event()

  def watchdog():
    proc = psutil.Process(p.pid)
    while not done.wait(0.5):
      try:
        if proc.memory_info().rss > rss_cap:
          killed.append(True)
          proc.kill()
          return
      except psutil.NoSuchProcess:
        return

  threading.Thread(target=watchdog, daemon=True).start()
  _, wstatus, ru = os.wait4(p.pid, 0)
  done.set()
  p.returncode = os.waitstatus_to_exitcode(wstatus)
  total_s = time.perf_counter() - t0
  log.close()
  traffic = {}
  for s in SERVERS:
    delta = scrape(s)
    delta.subtract(before[s])
    traffic.update(summarize_traffic(delta, s))
  if net0:
    net1 = netdev()
    traffic.update({"net_rx_mb": round((net1[0] - net0[0]) / 1e6, 2), "net_tx_mb": round((net1[1] - net0[1]) / 1e6, 2)})
  res = json.loads(result_path.read_text()) if result_path.exists() else {}
  status = "rss-cap" if killed else res.get("status", f"crash({p.returncode})")
  row.update({"status": status, "error": res.get("error", ""), "wall_s": res.get("wall_s"), "import_s": res.get("import_s"),
              "rows_out": res.get("rows_out"), "rows_found": res.get("rows_found"),
              "total_s": round(total_s, 2), "peak_rss_mb": round(ru.ru_maxrss / 1024, 1), **traffic})
  if status == "ok":
    row.update(after(case, mid, ver))
  return row


def select_cases(args):
  names = PRESETS.get(args.preset) if args.preset else None
  out = []
  for c in CASES:
    if names is not None and c.name not in names:
      continue
    if args.cases and not any(fnmatch.fnmatch(c.name, pat) for pat in args.cases):
      continue
    if c.opt_in and not (args.remote or (args.cases and any(fnmatch.fnmatch(c.name, pat) and "*" not in pat for pat in args.cases))):
      continue
    out.append(c)
  return out


def write_run_info(path, cases, models):
  import duckdb, pandas, pyarrow, psutil

  info = {
    "date": datetime.datetime.now().isoformat(timespec="seconds"), "isaura_version": isaura_version(), "git_commit": git_commit(),
    "python": platform.python_version(), "pyarrow": pyarrow.__version__, "duckdb": duckdb.__version__, "pandas": pandas.__version__,
    "cpus": os.cpu_count(), "ram_gb": round(psutil.virtual_memory().total / 2**30, 1), "os": platform.platform(),
    "harness_version": HARNESS_VERSION, "minio_image": MINIO_IMAGE, "models": {k: MODELS[k] for k in models}, "cases": [c.name for c in cases],
  }
  path.write_text(json.dumps(info, indent=2) + "\n")


def cmd_run(args):
  import csv

  start_servers()
  cases = select_cases(args)
  if not cases:
    sys.exit("no cases selected")
  version, commit = isaura_version(), git_commit()
  date = datetime.date.today().isoformat()
  RESULTS_DIR.mkdir(parents=True, exist_ok=True)
  out = Path(args.output) if args.output else RESULTS_DIR / f"{date}_{version}_{args.label}.csv"
  stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
  log_dir = BENCH_DIR / "logs" / stamp
  log_dir.mkdir(parents=True, exist_ok=True)
  write_run_info(log_dir / "run_info.json", cases, args.models)
  import psutil

  rss_cap = int(args.rss_cap_gb * 2**30) if args.rss_cap_gb else int(psutil.virtual_memory().total * 0.8)
  new_file = not out.exists()
  with open(out, "a", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=RESULT_COLS, extrasaction="ignore")
    if new_file:
      w.writeheader()
    for kind in args.models:
      for case in cases:
        reps = args.repeat or case.repeat
        for rep in range(1, reps + 1):
          print(f"[{datetime.datetime.now():%H:%M:%S}] {kind}/{case.name} #{rep} ...", flush=True)
          row = run_one(case, kind, rep, log_dir, rss_cap)
          row.update({"label": args.label, "harness_version": HARNESS_VERSION, "date": date, "isaura_version": version, "git_commit": commit})
          w.writerow(row)
          fh.flush()
          mb = sum((row.get(f"{s}_down_mb") or 0) for s in SERVERS)
          print(f"    {row['status']}  wall={row.get('wall_s')}s  rss={row.get('peak_rss_mb')}MB  down={mb:.1f}MB  {row.get('error') or ''}"[:200], flush=True)
  print(f"results -> {out}\nlogs    -> {log_dir}")


# ---------- summary ----------

def cmd_summary(args):
  import pandas as pd

  files = [Path(f) for f in args.files] or sorted(RESULTS_DIR.glob("*.csv"))[-1:]
  if not files:
    sys.exit("no results found")
  df = pd.concat([pd.read_csv(f) for f in files])
  if "label" not in df:
    df["label"] = df["isaura_version"]
  order = {c.name: i for i, c in enumerate(CASES)}
  rows = []
  for (ver, kind, case), g in df.groupby(["label", "kind", "case"], sort=False):
    ok = g[g.status == "ok"]

    def med(col, ok=ok):
      return statistics.median(ok[col].dropna()) if len(ok) and ok[col].notna().any() else None

    down = sum(med(f"{s}_down_mb") or 0 for s in SERVERS)
    reqs = sum(med(f"{s}_requests") or 0 for s in SERVERS)
    rows.append({"stage": ver, "model": f"{g.model.iloc[0]} ({kind})", "case": case, "_o": order.get(case, 99),
                 "status": "ok" if len(ok) == len(g) else ",".join(sorted(set(g.status))), "runs": len(g),
                 "wall s": med("wall_s"), "peak RSS GB": (med("peak_rss_mb") or 0) / 1024 or None,
                 "downloaded MB": down if len(ok) else None, "S3 requests": int(reqs) if len(ok) else None})
  t = pd.DataFrame(rows).sort_values(["stage", "model", "_o"]).drop(columns="_o")

  def fmt(v):
    if v is None or (isinstance(v, float) and pd.isna(v)):
      return ""
    return f"{v:,.1f}" if isinstance(v, float) else str(v)

  cols = list(t.columns)
  print("| " + " | ".join(cols) + " |\n|" + "|".join("---" for _ in cols) + "|")
  for _, r in t.iterrows():
    print("| " + " | ".join(fmt(r[c]) for c in cols) + " |")


def cmd_teardown(args):
  for name, _ in SERVERS.values():
    subprocess.run(["docker", "rm", "-f", name], capture_output=True)
  print("bench containers removed" + (f"; data kept in {BENCH_DIR}" if not args.purge else ""))
  if args.purge:
    shutil.rmtree(BENCH_DIR, ignore_errors=True)
    print(f"removed {BENCH_DIR}")


# ---------- case subprocess ----------

def _child(spec, result_path):
  res = {"status": "error"}
  try:
    t = time.perf_counter()
    import pandas as pd
    from isaura.manage import IsauraPull, IsauraPush, IsauraReader, IsauraWriter

    res["import_s"] = round(time.perf_counter() - t, 2)
    op, mid, ver, bucket = spec["op"], spec["model"], spec["version"], spec["bucket"]
    remote_kw = {}
    if spec["target"] in ("cloud", "remote"):
      import inspect  # the keyword was "secrete" before S11; keep both so older code still benches
      sk = "secret" if "secret" in inspect.signature(IsauraReader).parameters else "secrete"
      remote_kw = {"endpoint": os.environ["MINIO_ENDPOINT_CLOUD"], "access_key": os.environ["MINIO_CLOUD_AK"], sk: os.environ["MINIO_CLOUD_SK"]}
    # Inputs that a caller would already hold in memory are loaded before the clock starts.
    df = pd.read_csv(spec["input"]) if op in ("read_api", "write_batches") else None
    out = None
    t0 = time.perf_counter()
    if op == "write_csv":
      with IsauraWriter(input_csv=spec["input"], model_id=mid, model_version=ver, bucket=bucket) as w:
        w.write(show_progress=False)
    elif op == "write_batches":  # ersilia pattern: a new writer per small batch
      for i in range(0, len(df), SMALL_BATCH_ROWS):
        with IsauraWriter(input_csv=None, model_id=mid, model_version=ver, bucket=bucket) as w:
          w.write(df=df.iloc[i : i + SMALL_BATCH_ROWS], show_progress=False)
    elif op == "read_api":  # ersilia pattern: reader.read(df=...)
      with IsauraReader(model_id=mid, model_version=ver, input_csv=None, approximate=False, bucket=bucket, **remote_kw) as r:
        out = r.read(df=df[["input"]])
      res["rows_out"] = len(out)
    elif op in ("read_stream", "read_csv"):  # CLI pattern: isaura read [-o]
      csv_out = os.path.join(spec["tmp"], "read_out.csv") if op == "read_csv" else None
      with IsauraReader(model_id=mid, model_version=ver, input_csv=spec["input"], approximate=False, bucket=bucket, **remote_kw) as r:
        res["rows_out"] = sum(len(c) for c in r.read_batched(output_csv=csv_out))
      if csv_out and os.path.exists(csv_out):
        res["csv_mb"] = round(os.path.getsize(csv_out) / 1e6, 1)
        os.remove(csv_out)
    elif op == "pull":
      with IsauraPull(model_id=mid, model_version=ver, bucket=bucket, input_csv=spec["input"]) as pl:
        pl.pull()
    elif op == "push":
      IsauraPush(mid, ver, bucket).push()
    else:
      raise ValueError(f"unknown op {op}")
    res["wall_s"] = round(time.perf_counter() - t0, 2)
    if out is not None and len(out):
      feats = [c for c in out.columns if c not in ("key", "input", "smiles")]
      res["rows_found"] = int(out[feats[:5]].notna().any(axis=1).sum()) if feats else None
    res["status"] = "ok"
  except BaseException as e:  # SystemExit from isaura's sys.exit counts as a failure
    res["error"] = f"{type(e).__name__}: {e}"[:500]
    import traceback

    traceback.print_exc()
  Path(result_path).write_text(json.dumps(res))


def main():
  if len(sys.argv) > 1 and sys.argv[1] == "_child":
    return _child(json.loads(sys.argv[2]), sys.argv[3])
  ap = argparse.ArgumentParser(description="isaura benchmark harness")
  sub = ap.add_subparsers(dest="cmd", required=True)
  models = dict(nargs="+", choices=list(MODELS), default=list(MODELS), help="model kinds (default: both)")
  s = sub.add_parser("setup", help="start bench MinIO servers, copy models from the remote, build inputs")
  s.add_argument("--models", **models)
  r = sub.add_parser("run", help="run benchmark cases and append results")
  r.add_argument("--label", required=True, help="stage this run measures, e.g. baseline, ws2-cleanup, ws3-write")
  r.add_argument("--models", **models)
  r.add_argument("--cases", nargs="+", help="case names or globs (default: all non opt-in)")
  r.add_argument("--preset", choices=list(PRESETS), help="named case set")
  r.add_argument("--remote", action="store_true", help="include cases that read the real remote store")
  r.add_argument("--repeat", type=int, help="override repeats per case")
  r.add_argument("--rss-cap-gb", type=float, help="kill a case above this RSS (default: 80%% of RAM)")
  r.add_argument("--output", help="results CSV (default: benchmarks/results/<date>_<version>_<label>.csv)")
  m = sub.add_parser("summary", help="print a markdown table of results")
  m.add_argument("files", nargs="*", help="results CSVs (default: latest)")
  td = sub.add_parser("teardown", help="remove bench containers")
  td.add_argument("--purge", action="store_true", help=f"also delete {BENCH_DIR}")
  a = ap.parse_args()
  {"setup": cmd_setup, "run": cmd_run, "summary": cmd_summary, "teardown": cmd_teardown}[a.cmd](a)


if __name__ == "__main__":
  main()
