# isaura benchmarks

How fast isaura is, how much memory it uses, and how much data it moves. The harness lives in [benchmarks/](../benchmarks/README.md); this page keeps the summary of each measured stage of the [optimisation plan](../ISAURA_OPTIMIZATION_PLAN.md).

## Workstream 5: metadata (24 December 2026)

Measured at the end of workstream 5 (tag `ws5-done`, code of commit `1879593`). Same machine and setup as before; `pull_remote_full` was not run. Arrows read workstream 4 → workstream 5. Full numbers: [benchmarks/results/2026-12-24_2.4.4_ws5-metadata.csv](../benchmarks/results/2026-12-24_2.4.4_ws5-metadata.csv).

| Case | Narrow: time | Narrow: downloaded | Narrow: uploaded | Wide: time | Wide: downloaded | Wide: uploaded |
|---|---|---|---|---|---|---|
| `write_full` | 61 → 56 s | 0 MB | 718 → 528 MB | 181 → 174 s | 0 MB | 727 → 537 MB |
| `write_20x1k` | 225 → 74 s (−67%) | 6,045 → 2,214 MB | 6,057 → 2,222 MB | 224 → 79 s (−65%) | 6,047 → 2,216 MB | 6,064 → 2,229 MB |
| `read_1k` | 1.8 → 1.6 s | 586 → 504 MB | – | 12.4 → 12.3 s | 435 → 353 MB | – |
| `read_10k` | 2.0 → 1.8 s | 586 → 504 MB | – | 14.1 → 14.0 s | 435 → 353 MB | – |
| `read_100k` | 4.4 → 4.0 s | 586 → 504 MB | – | 28.8 → 28.4 s | 435 → 353 MB | – |
| `read_full` | 45 → 43 s | 586 → 504 MB | – | 175 → 174 s | 435 → 353 MB | – |
| `read_full_csv` | 48 → 45 s | 586 → 504 MB | – | 204 → 199 s | 435 → 353 MB | – |
| `read_1k_warm` | 1.6 → 1.5 s | 393 MB | – | 12.3 → 12.3 s | 242 MB | – |
| `read_cloud_1k` | 3.5 → 3.3 s | 652 MB | – | 12.5 → 12.8 s | 422 MB | – |
| `read_cloud_1k_warm` | 3.4 → 3.3 s | 627 MB | – | 12.3 → 12.2 s | 242 MB | – |
| `read_cloud_10k` | 3.8 → 3.8 s | 652 MB | – | 14.1 → 13.9 s | 422 MB | – |
| `push` | 32.5 → 27.7 s (−15%) | 847 → 486 MB | 704 → 511 MB | 29.2 → 23.0 s (−21%) | 702 → 341 MB | 559 → 366 MB |
| `pull_full` | 93 → 89 s | 652 MB | 1,009 → 819 MB | 164 → 159 s | 423 MB | 752 → 562 MB |

Peak memory is unchanged (within ±5%) except in small writes (narrow 0.97 → 0.48 GB, wide 1.43 → 0.90 GB) and push (narrow 0.49 → 0.45 GB, wide 0.41 → 0.35 GB).

### What changed

1. **Small writes are three times faster** and now faster than in 2.4.3 (132 and 144 s), which skipped part of the work. Each write of 1,000 molecules takes about 4 s instead of 11 s and moves about 111 MB each way instead of 303 MB: the model-level `access.json` (129 MB) is gone (WS5.2) and `index.sqlite` is half the size (WS5.3).
2. **Push is 15–21% faster.** It is still about three times slower than in 2.4.3, which sent an incomplete molecule list (the bug fixed in 2.4.4).
3. **The first read of a model written by this version downloads 82 MB less**, because the index is smaller. The remote copies keep the old layout until something writes to them, so reading them downloads the same as before.
4. **No case is slower** by more than 2%. Differences under about 10% are within this machine's variation between sessions and are not a claim.

The narrow model here has 200 columns, so it already used `index.sqlite`. Models under 100 columns (WS5.1) are measured in [DECISIONS.md](DECISIONS.md), section 7. A small read still downloads all the data of the model (WS4.5).

## Workstream 4: read path (23 December 2026)

Measured at the end of workstream 4 (tag `ws4-done`, commit `6d187cd`). Same machine and setup as before; `pull_remote_full` was not run. Arrows read workstream 3 → workstream 4. Narrow `write_20x1k` failed once because GitHub did not answer (each of its 20 writers fetches `run_columns.csv`); it and the narrow cases after it were run again the same evening, and those rows replace the failed run. Full numbers: [benchmarks/results/2026-12-23_2.4.4_ws4-read.csv](../benchmarks/results/2026-12-23_2.4.4_ws4-read.csv).

| Case | Narrow: time | Narrow: peak RAM | Wide: time | Wide: peak RAM |
|---|---|---|---|---|
| `write_full` | 60 → 61 s | 1.36 → 1.36 GB | 178 → 181 s | 4.01 → 4.01 GB |
| `write_20x1k` | 220 → 225 s | 0.97 → 0.97 GB | 227 → 224 s | 1.43 → 1.43 GB |
| `read_1k` | 2.0 → 1.8 s | 1.29 → 1.31 GB | 35.4 → 12.4 s (−65%) | 2.45 → 0.75 GB |
| `read_10k` | 2.3 → 2.0 s | 1.30 → 1.33 GB | 41.0 → 14.1 s (−66%) | 3.16 → 1.23 GB |
| `read_100k` | 7.2 → 4.4 s (−39%) | 1.46 → 1.48 GB | 105 → 29 s (−73%) | 6.97 → 4.15 GB |
| `read_full` | 87 → 45 s (−49%) | 3.54 → 2.84 GB | 1,124 → 175 s (−84%) | 43.8 → 3.2 GB |
| `read_full_csv` | 97 → 48 s (−50%) | 3.41 → 3.00 GB | 1,222 → 204 s (−83%) | 43.7 → 3.3 GB |
| `read_cloud_1k` | 5.0 → 3.5 s | 0.57 → 0.44 GB | 35.5 → 12.5 s (−65%) | 2.44 → 0.75 GB |
| `read_cloud_10k` | 5.9 → 3.8 s | 0.68 → 0.54 GB | 41.2 → 14.1 s (−66%) | 3.25 → 1.24 GB |
| `push` | 32.7 → 32.5 s | 0.49 → 0.49 GB | 30.2 → 29.2 s | 0.42 → 0.41 GB |
| `pull_full` | 91 → 93 s | 1.78 → 1.79 GB | 161 → 164 s | 2.78 → 2.88 GB |

Downloads are unchanged in every case above. Two new cases read once untimed first, so the read cache holds the model's small files:

| Case | Narrow: downloaded (cold → warm) | Wide: downloaded (cold → warm) |
|---|---|---|
| `read_1k_warm` | 586 → 393 MB | 435 → 242 MB |
| `read_cloud_1k_warm` | 652 → 627 MB | 422 → 242 MB |

### What changed

1. **Wide reads are 3–7 times faster and use far less memory** (WS4.3). Rows used to go from Arrow to pandas and back for every piece of every chunk, one column at a time (2,050 columns); now they stay in Arrow until one conversion per output batch. A full wide read fell from 19 minutes and 43.8 GB to 3 minutes and 3.2 GB, so it now runs on a 16 GB laptop. The memory came from open spill files: each kept about 1.9 MB of bookkeeping per write for 2,048 columns.
2. **Large narrow reads are about twice as fast, small ones 10–15%**, for the same reason: the benchmark's narrow model has 200 columns, and isaura treats models with 100 columns or more as wide, so its reads take the same path. Models under 100 columns read through DuckDB, which this benchmark does not cover (WS4.2 changed that path; it has a test, no benchmark number).
3. **Reads from the remote copy gain the same way** (wide 35.5 → 12.5 s): the time was in isaura, not in the download.
4. **A repeat read of the same model downloads 193 MB less** (WS4.1): the Bloom filter and `index.sqlite` are reused while unchanged. That is 33% of a narrow and 44% of a wide 1k read. The narrow remote copy saves only the Bloom filter (25 MB): its production layout has no `index.sqlite` yet.
5. **Writing the result to CSV now costs little beyond the read** (WS4.4): narrow 3.6 s more, wide 29 s, against 10 s and 98 s before.
6. **Writes, push and pull are unchanged** (within ±4%): this workstream did not touch them. Pulls do not reorder, so they keep their pandas path.

A small read still downloads the whole model (WS4.5): stored row groups hold about 8,100 molecules, and 1,000 random molecules touch 167 of 188 of them. Changing that needs a new file layout, a team decision (see [DECISIONS.md](DECISIONS.md), section 7).

## Workstream 3: write path (23 December 2026)

Measured at the end of workstream 3 (tag `ws3-done`; the CSV says `08b6704-dirty` because the workstream 3 commits were not yet committed when it ran). Same machine and setup as before; `pull_remote_full` was not run. Arrows read workstream 2 → workstream 3. Full numbers: [benchmarks/results/2026-12-23_2.4.4_ws3-write.csv](../benchmarks/results/2026-12-23_2.4.4_ws3-write.csv).

| Case | Narrow: time | Narrow: peak RAM | Wide: time | Wide: peak RAM | Downloaded |
|---|---|---|---|---|---|
| `write_full` | 82 → 60 s (−27%) | 1.38 → 1.36 GB | 439 → 178 s (−59%) | 4.02 → 4.01 GB | unchanged |
| `write_20x1k` | 204 → 220 s (see 3) | 0.97 → 0.97 GB | 211 → 227 s (see 3) | 1.43 → 1.43 GB | unchanged |
| `read_1k` | 1.9 → 2.0 s | 1.31 → 1.29 GB | 35.0 → 35.4 s | 2.47 → 2.45 GB | unchanged |
| `read_10k` | 2.3 → 2.3 s | 1.31 → 1.30 GB | 41.0 → 41.0 s | 3.17 → 3.16 GB | unchanged |
| `read_100k` | 7.1 → 7.2 s | 1.47 → 1.46 GB | 104 → 105 s | 6.97 → 6.97 GB | unchanged |
| `read_full` | 86 → 87 s | 3.52 → 3.54 GB | 1,157 → 1,124 s | 43.6 → 43.8 GB | unchanged |
| `read_full_csv` | 99 → 97 s | 3.35 → 3.41 GB | 1,192 → 1,222 s | 43.7 → 43.7 GB | unchanged |
| `read_cloud_1k` | 5.0 → 5.0 s | 0.57 → 0.57 GB | 35.6 → 35.5 s | 2.47 → 2.44 GB | unchanged |
| `read_cloud_10k` | 5.9 → 5.9 s | 0.72 → 0.68 GB | 41.1 → 41.2 s | 3.21 → 3.25 GB | unchanged |
| `push` | 29.0 → 32.7 s (see 3) | 0.48 → 0.49 GB | 27.2 → 30.2 s (see 3) | 0.41 → 0.42 GB | unchanged |
| `pull_full` | 107 → 91 s (−15%) | 1.82 → 1.78 GB | 427 → 161 s (−62%) | 2.91 → 2.78 GB | unchanged |

### What changed

1. **Writing a wide model is now 7.6 times faster than in 2.4.3** (22.6 min → 3.0 min). Values are converted one whole column at a time instead of one value at a time (WS3.1). The narrow write gains less (−27%) because it has 10 times fewer columns to convert.
2. **Pulls gain the same way**: a pull writes what it downloads, so the wide pull fell from 7.1 to 2.7 minutes and the narrow pull by 15%.
3. **Small writes and push are not slower because of this workstream.** They came out 7–13% slower, so they were run again the same evening, workstream 2 code and workstream 3 code back to back: 20 small writes took 229 s and 228 s, push 33.0 s and 32.3 s. The machine was slower that evening; the code is not. The access-tag merge, the only workstream 3 change on these paths, takes 4.1 s per write in both versions.
4. **Reads, downloads and memory are unchanged** (within ±5%, except `read_cloud_10k` memory, 6% lower). This workstream did not touch the read path.

The write-side metadata cache (WS3.2) was built and measured but is not included: it cut the small writes' downloads from 6,045 to 300 MB but did not make them faster, because uploads, not downloads, take most of the time. See [DECISIONS.md](DECISIONS.md), section 7.

## Workstream 2: review and clean-up (22 December 2026)

Measured at the end of workstream 2 (tag `ws2-done`; the CSV says `6e77aaf-dirty` because the last three workstream 2 commits were not yet committed when it ran). Same machine, libraries and MinIO image as the baseline. `pull_remote_full` was not run: it uses the real remote. Full numbers: [benchmarks/results/2026-12-22_2.4.4_ws2-cleanup.csv](../benchmarks/results/2026-12-22_2.4.4_ws2-cleanup.csv).

| Case | Narrow: time | Narrow: peak RAM | Wide: time | Wide: peak RAM | Downloaded (narrow / wide) |
|---|---|---|---|---|---|
| `write_full` | 152 → 82 s (−46%) | 1.20 → 1.38 GB | 1,359 → 439 s (−68%) | 5.65 → 4.02 GB | 0 → 0 / 17 → 0 MB |
| `write_20x1k` | 132 → 204 s (+55%) | 0.93 → 0.97 GB | 144 → 211 s (+47%) | 1.38 → 1.43 GB | 3,106 → 6,045 MB |
| `read_1k` | 2.1 → 1.9 s | 1.21 → 1.31 GB | 37.9 → 35.0 s | 2.51 → 2.47 GB | 425 → 586 / 280 → 435 MB |
| `read_10k` | 2.5 → 2.3 s | 1.26 → 1.31 GB | 44.7 → 41.0 s | 3.14 → 3.17 GB | same as `read_1k` |
| `read_100k` | 7.3 → 7.1 s | 1.29 → 1.47 GB | 109 → 104 s | 7.02 → 6.97 GB | same as `read_1k` |
| `read_full` | 89 → 86 s | 3.35 → 3.52 GB | 1,143 → 1,157 s | 43.6 → 43.6 GB | same as `read_1k` |
| `read_full_csv` | fails → 99 s | 3.35 GB | fails → 1,192 s | 43.7 GB | same as `read_1k` |
| `read_cloud_1k` | 5.3 → 5.0 s | 0.56 → 0.57 GB | 35.1 → 35.6 s | 2.50 → 2.47 GB | unchanged |
| `read_cloud_10k` | 6.2 → 5.9 s | 0.72 → 0.72 GB | 40.5 → 41.1 s | 3.18 → 3.21 GB | unchanged |
| `push` | 9.5 → 29.0 s | 0.31 → 0.48 GB | 8.2 → 27.2 s | 0.21 → 0.41 GB | 531 → 847 / 386 → 702 MB |
| `pull_full` | 126 → 107 s (−15%) | 1.39 → 1.82 GB | 430 → 427 s | 2.47 → 2.91 GB | unchanged |

### What changed

1. **Full writes are 2–3 times faster.** One writer core with no extra copies of the data (S2, S3): the wide write went from 22.6 to 7.3 minutes, and its memory fell by 29%. The narrow write uses 15% more memory.
2. **`isaura read -o` works again**, at the same speed and memory as a plain full read.
3. **Small writes are slower because `index.sqlite` is now complete (K8, a bug fix).** Before, each write uploaded an index holding only its own molecules. Now each write downloads the stored index (161 MB after the full write), adds its rows and uploads it again: about 147 MB more each way per write, 20 times. Making this cheaper is workstream 3.
4. **Push is slower because it is now correct (2.4.4 push fix).** The remote gets all 1,375,109 molecules instead of 1,000. The extra 19 s and 316 MB come from reading and uploading the complete index.
5. **Every local read now downloads the complete index too** (+155–161 MB). Reads are still 2–8% faster, but narrow reads use 5–14% more memory. The small-file cache in workstream 4 targets this.
6. **Pulls use 18–31% more memory**, probably from merging the pulled rows into the stored index (K8); not yet confirmed.
7. **Reads from the remote copy are unchanged**, within ±5%: they read the production layout, which this workstream did not rewrite.

Apart from the two bug fixes (3 and 4), no case is more than 5% slower. Memory rose by more than 5% in narrow reads, pulls and push; points 5 and 6 explain it.

## Baseline: isaura 2.4.3 (21 December 2026)

Measured before any optimisation work, on commit `15d7246` (branch `perf/code-optimization`, same code as `main` at 2.4.3). Full numbers: [benchmarks/results/2026-12-21_2.4.3_baseline.csv](../benchmarks/results/2026-12-21_2.4.3_baseline.csv).

**Setup.** Laptop with an Intel i7-1360P (16 threads) and 62 GB RAM, Linux, Python 3.12, pyarrow 21.0.0, DuckDB 1.3.2, pandas 2.3.0. Two throwaway MinIO servers on the same machine play the local and the remote store, so times reflect isaura's own work, not network speed (except `pull_remote_full`, which pulls from the real remote over Tailscale). Small reads ran 3 times (median shown); costly cases ran once.

**Models.** Narrow: `eos8a4x` (200 decimal columns). Wide: `eos5axz` (2,048 integer columns). Both hold the full reference library of 1,355,109 molecules.

### Results

| Case | What it does | Narrow: time | Narrow: peak RAM | Narrow: downloaded | Wide: time | Wide: peak RAM | Wide: downloaded |
|---|---|---|---|---|---|---|---|
| `write_full` | write all molecules from CSV | 152 s | 1.2 GB | 0 MB | 1,359 s (22.6 min) | 5.7 GB | 17 MB |
| `write_20x1k` | 20 writes of 1,000 new molecules | 132 s | 0.9 GB | 3,106 MB | 144 s | 1.4 GB | 3,106 MB |
| `read_1k` | read 1,000 molecules (local) | 2.1 s | 1.2 GB | 425 MB | 37.9 s | 2.5 GB | 280 MB |
| `read_10k` | read 10,000 molecules (local) | 2.5 s | 1.3 GB | 425 MB | 44.7 s | 3.1 GB | 280 MB |
| `read_100k` | read 100,000 molecules (local) | 7.3 s | 1.3 GB | 425 MB | 109 s | 7.0 GB | 280 MB |
| `read_full` | read all molecules (local) | 89 s | 3.4 GB | 425 MB | 1,143 s (19 min) | 43.6 GB | 280 MB |
| `read_full_csv` | the same, written to CSV (`isaura read -o`) | fails | | | fails | | |
| `read_cloud_1k` | read 1,000 molecules from the remote copy | 5.3 s | 0.6 GB | 652 MB | 35.1 s | 2.5 GB | 422 MB |
| `read_cloud_10k` | read 10,000 molecules from the remote copy | 6.2 s | 0.7 GB | 652 MB | 40.5 s | 3.2 GB | 422 MB |
| `push` | push the model to an empty remote | 9.5 s | 0.3 GB | 531 MB | 8.2 s | 0.2 GB | 386 MB |
| `pull_full` | pull all molecules from the remote copy | 126 s | 1.4 GB | 652 MB | 430 s (7.2 min) | 2.5 GB | 434 MB |
| `pull_remote_full` | the same, from the real remote over Tailscale | 137 s | 1.4 GB | 662 MB | 460 s (7.7 min) | 2.4 GB | 430 MB |

"Downloaded" is what the MinIO servers sent to isaura during the case. "Remote copy" is a byte-for-byte copy of the models as they are stored on the real remote today, served locally; it keeps the production file layout, which for `eos8a4x` is 136 legacy files of 10,000 rows stored as float64.

### What the baseline tells us

1. **Every read downloads the whole model, whatever its size.** Reading 1,000 molecules downloads exactly as much as reading all 1,355,109: 425 MB (narrow) or 280 MB (wide) locally, 652 MB or 422 MB from the remote copy. This is the main cost to fix before the remote store moves to AWS, where downloaded data is billed.
2. **Reading a full wide model needs 43.6 GB of RAM.** The data is 280 MB, so memory use is about 160 times the data size. Rows seem to be held in memory as Python objects until the end, so they can be returned in input order. On a 16 GB laptop this read would crash.
3. **Writing a wide model takes 22.6 minutes on a single CPU core.** Values are checked and converted one at a time in Python, so time grows with the number of values (about 9× the narrow model for about 10× the columns), and the other cores sit idle.
4. **Small writes are dominated by metadata.** 20 writes of 1,000 molecules downloaded 3.1 GB, about 155 MB per write: the Bloom filter (25 MB) and `access.json` (about 130 MB) are downloaded and rewritten every time, for any model.
5. **`isaura read -o` is broken** on pyarrow 21, which `pyproject.toml` allows. It fails only at the end: for the wide model, after 12.6 minutes and 43.7 GB of RAM.
6. **Push can make a remote model unreadable.** After the 20 small writes, `push` gave the remote a Bloom filter with 1,000 molecules instead of 1,375,109, and reading stored molecules from it failed. Details in the plan's known issues.
7. **Network is not what makes pulls slow.** Pulling from the real remote took 137 s (narrow) and 460 s (wide), against 126 s and 430 s from the local copy: 7–9% more. The rest is isaura converting and writing the data.
8. **Data written by today's code reads faster than the legacy layout, for narrow models.** Reading 1,000 molecules of `eos8a4x` takes 2.1 s when written by 2.4.3 (5 large float32 files) against 5.3 s in the remote's legacy layout (136 float64 files), downloading a third less. Wide reads show no such gain (37.9 s against 35.1 s).

### Estimated AWS cost

At S3 Standard prices (about $0.09 per GB downloaded to the internet, $0.0004 per 1,000 GET requests; see [benchmarks/aws_prices.json](../benchmarks/aws_prices.json)), each remote read or full pull costs about **$0.06 for `eos8a4x` and $0.04 for `eos5axz`**, whether it asks for 1,000 molecules or all of them. Almost all of it is download (egress); requests cost a fraction of a cent. Downloads to a machine in the same AWS region would be free.

## Earlier benchmarks (2025, tranche design)

These measurements come from the original 2025 design and are kept for history; they are not comparable with the baseline above.

This report summarizes the performance improvements achieved in the Isaura querying engine, comparing the original tranche-based DuckDB implementation with optimized versions leveraging Hive-style data partitioning and join-less querying.

---

### Overview

The original DuckDB query engine used a tranche-based structure (e.g., `tranch_0_0`) and performed queries via view registration and inner joins between in-memory DataFrames and Parquet data. While functional, this approach resulted in heavy I/O operations and slow query performance when handling high-dimensional datasets.

#### Original Structure

```
tranches/
  tranch_0_0/
  tranch_0_1/
  tranch_1_0/
  ...
```

#### Improved Hive-Based Structure

```
eos5axz/v1/tranches/
  row=1/
      col=1/
      col=2/
      ...
  row=2/
      col=1/
      ...
```

The Hive-style directory layout improved data partition pruning and I/O locality, allowing DuckDB to leverage predicate pushdown for faster queries.

---

### Benchmark Setup

| Parameter | Value    |
| --------- | -------- |
| Model     | eos5axz  |
| Data type | int      |
| Dimension | 2048     |
| Data size | 10k      |
| Caching   | Disabled |

#### Baseline Performance (Tranche-Based)

| Configuration | Elapsed (s) | Rate (rows/s) |
| ------------- | ----------- | ------------- |
| Without Hive  | 341.21      | 29.1          |
| With Hive     | 276.08      | 36.2          |

---

### Query Optimization Steps

Further performance gains were achieved by:

* Disabling view registration
* Removing INNER JOIN operations
* Allowing direct `WHERE IN (SELECT * FROM UNNEST(?))` filtering

These changes allowed DuckDB to perform predicate pushdown, reducing Parquet scan size and improving CPU efficiency.

#### Results for eos5axz

| Data Size | Elapsed (s) | Rate (rows/s) |
| --------- | ----------- | ------------- |
| 10k       | 15.97       | 626.1         |
| 30k       | 17.06       | 882.0         |

#### Results for eos8a4x

| Model   | dtype | Dim | Data Size       | Elapsed (s) | Rate (rows/s) |
| ------- | ----- | --- | --------------- | ----------- | ------------- |
| eos8a4x | float | 200 | 10k             | 4.11        | 9722.9        |
| eos8a4x | float | 200 | 10k / 100k scan | 6.29        | 17496.2       |
| eos8a4x | float | 200 | 50k / 100k scan | 7.48        | 14709.3       |

---

### Memory Efficiency

Isaura demonstrated excellent memory efficiency during both read and write operations, largely due to:

* Reduced in-memory intermediate views
* Streaming parquet scans
* Optimized batch sizes

This improvement not only accelerates query time but also enables scalable inference across large molecular datasets.
