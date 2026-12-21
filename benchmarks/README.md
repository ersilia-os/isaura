# isaura benchmarks

A harness that measures isaura's write, read, push and pull speed, memory use and S3 traffic. Workstream 0 of [ISAURA_OPTIMIZATION_PLAN.md](../ISAURA_OPTIMIZATION_PLAN.md) uses it to record the baseline. Re-run it after every performance change and put the numbers in the commit message.

## What it measures

Each case runs in a fresh Python process and records:

| Column | Meaning |
|---|---|
| `wall_s` | time of the isaura operation, from constructor to return (excludes Python start-up and imports) |
| `peak_rss_mb` | peak memory of the process, from the kernel (`wait4`), so short spikes are included |
| `*_down_mb` / `*_up_mb` | bytes the MinIO server sent / received during the case |
| `*_requests`, `*_get`, `*_put`, `*_list`, `*_head` | S3 requests the server handled, by type |
| `rows_out`, `rows_found` | rows returned by a read, and how many had values (sanity check) |
| `entries_after`, `chunks_after` | `catalog.json` of the model after a write, push or pull |

Traffic comes from the MinIO server's own counters, so it includes both boto3 and DuckDB requests. isaura is not instrumented, so the same harness measures any version.

## How it is isolated

`setup` starts two throwaway MinIO containers, separate from your normal `minio` container:

- `isaura-bench-local` (port 9100) plays your local store.
- `isaura-bench-cloud` (port 9200) plays the remote store. Its `bench-mirror` bucket holds a byte-for-byte copy of the benchmark models, taken read-only from the real remote `isaura-public`.

Cases run with `HOME` set to `~/isaura-bench/home`, whose isaura `.env` is empty, so all settings come from the harness. Nothing is written to your `~/.isaura/.env`, your local MinIO or the real remote. The only case that touches the real remote is `pull_remote_full`, and it only reads from it. It is opt-in: pass `--remote` or name it in `--cases`.

## Models

| Kind | Model | Shape on the remote store |
|---|---|---|
| narrow | `eos8a4x/v1` | 200 columns, stored as float64, legacy layout of 136 chunks of 10k rows |
| wide | `eos5axz/v1` | 2,048 int32 columns, 42 chunks, has `index.sqlite` |

## Cases

| Case | What it does | Mirrors |
|---|---|---|
| `write_full` | write all 1,355,109 rows from CSV into an empty model | `isaura write` |
| `write_20x1k` | 20 new writers, each writing 1k new molecules into the full model | ersilia `IsauraStore.write` |
| `read_1k`, `read_10k`, `read_100k` | `IsauraReader.read(df=...)` with random stored molecules | ersilia `IsauraStore.read` |
| `read_full` | `read_batched()` over all molecules, results discarded | `isaura read` without `-o` |
| `read_full_csv` | the same, writing the CSV | `isaura read -o` |
| `read_cloud_1k`, `read_cloud_10k` | read from the remote-shaped store (production layout) | cold reads from the cloud |
| `push` | push the full model to an empty cloud model | `isaura push` |
| `pull_full` | pull all molecules from bench-cloud into an empty local model | `isaura pull` |
| `pull_remote_full` | the same, from the real remote over the network (opt-in) | `isaura pull` |

Reads use the model as `write_full` stored it. After `write_full`, the harness snapshots the model, so `write_20x1k` and `push` always start from the same state. Read cases with 3 repeats report the median in `summary`.

## Usage

Every run needs a `--label` that names the stage it measures: `baseline`, `ws2-cleanup`, `ws3-write`, and so on. The report compares stages by this label.

```bash
# once (about 1.4 GB from the remote, plus ~6 GB of input CSVs in ~/isaura-bench)
python benchmarks/bench.py setup

# full run at the end of a workstream (about 2 hours, mostly the wide model)
python benchmarks/bench.py run --label ws3-write --remote

# a few minutes, after a change; needs a previous write_full (snapshot)
python benchmarks/bench.py run --label ws3-bloom-check --preset quick

# pick cases and models
python benchmarks/bench.py run --label test --models wide --cases 'read_*'

# quick markdown table of the latest results file (or pass files)
python benchmarks/bench.py summary

# stop containers (keeps data); --purge also deletes ~/isaura-bench
python benchmarks/bench.py teardown
```

Results go to `benchmarks/results/<date>_<version>_<label>.csv`. Re-running the same label on the same day appends to that file. Each run's logs and machine details (`run_info.json`) are in `~/isaura-bench/logs/<timestamp>/`. Set `ISAURA_BENCH_DIR` to use another working directory.

## Report across stages

`report.py` reads every results file and compares the stages. Narrow and wide models are always shown separately. The first stage (by date, or the first one given with `--stages`) is the reference.

```bash
# needs stylia, e.g. in the clpp-stylia conda env
/path/to/env/bin/python benchmarks/report.py                      # all stages
/path/to/env/bin/python benchmarks/report.py --stages baseline ws2-cleanup ws3-write
```

Output in `benchmarks/report/`:

| File | Shows |
|---|---|
| `speedup.png` | for each case, how many times faster than the reference stage (log scale, so 2× and 0.5× are equally far from 1×) |
| `wall_time_<kind>.png` | time per case across stages; light dots are individual repeats |
| `peak_memory_<kind>.png` | peak memory per case; the bar is the min–max over repeats |
| `downloaded_<kind>.png`, `requests_<kind>.png` | data downloaded and S3 requests per case |
| `aws_cost.png` | estimated AWS cost of one operation, for the cases that talk to the remote store |
| `report.md` | all numbers in tables, with the change against the reference stage |

`benchmarks/report/` is not committed: it is regenerated from the results CSVs, which are. The final report at the end of the plan is copied into `docs/`.

The cost estimate uses the prices in [aws_prices.json](aws_prices.json): S3 Standard, per GET/HEAD and PUT/LIST request, plus data transfer out to the internet. Check them against the AWS pricing page and the region we actually use before quoting a number. Transfer to a machine in the same AWS region is free, so the egress part is the worst case.

## Reading the numbers

- Compare runs on the same machine only. The local servers are on loopback, so `wall_s` reflects CPU and disk, not network. `pull_remote_full` is the only case with real network time.
- The OS page cache is warm after the first run. Small reads vary by a few percent, so look at the median of the repeats.
- A case that goes above 80% of RAM is killed and reported as `rss-cap` (change this with `--rss-cap-gb`).
- Any status other than `ok` is a result too: the `error` column and the case log explain it.
