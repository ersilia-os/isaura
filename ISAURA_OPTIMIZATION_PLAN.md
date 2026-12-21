# Isaura: production readiness and optimisation plan

*Audience: isaura developers. Status: draft for team review, December 2026.*

## Goal

**A version of isaura that is ready to be published.** That means code the team understands, trusts and can maintain, not only code that runs faster.

Isaura will hold precalculations for every model in the Ersilia Model Hub (up to 1,355,109 molecules per model, some models with 2,000+ output columns). Its original developer has left. He recorded few of his design decisions, and parts of the code look generated quickly and never fully reviewed. The code is documented now, but nobody has yet gone through it to check each decision, remove stale code and tune it. In practice:

- it is slow and memory-hungry on wide models, mostly because of data conversions left over from the old tranche design;
- reads download more data than they need, which will cost time and money once the remote store is on AWS;
- two index formats and two very large modules (`manage.py` 2.3k lines, `base.py` 1.8k lines) make bugs likely and fixes risky;
- some behaviour is surprising or broken, and nothing records why it is the way it is (see the list in workstream 2).

This plan does that work **without changing the stored data format** (agreed). Two small metadata changes are proposed separately (workstream 5) for the team to decide.

## When is it ready to publish?

We do not set speed targets in advance: we cannot know what is realistic before the code has been reviewed. Instead, a version is ready to publish when every item below is true:

1. **Every design decision is explained or removed.** Anything in the code that looks odd either has a written reason in `docs/DECISIONS.md` or has been taken out.
2. **No dead code.** Tranche leftovers, unused settings and `README.old.md` are gone. There is a decision on the approximate search (NNS) code: keep it, make it optional, or remove it.
3. **Behaviour is protected by tests.** The tests from workstream 1 pass, CI runs them and `ruff` on every push, and the known bugs are fixed.
4. **Configuration is predictable.** Importing isaura has no side effects, environment variables work as expected, and no endpoints or bucket names are hardcoded.
5. **No large known waste in speed or memory.** For example, reading 1,000 molecules does not download a whole model. Every optimisation shows a before/after benchmark.
6. **Release hygiene.** One version number everywhere, dependency ranges instead of exact pins, and a changelog.

## Rules for this work

1. **Measure first.** No optimisation without a benchmark number before and after.
2. **Keep behaviour.** The goals behind today's design stay (see "What must not change"). Tests pin them before code changes.
3. **One change per commit**, each with its benchmark result in the message when it affects performance (see "How we work until the release").
4. **Format compatible.** Data written by isaura 2.4.x must be readable by every new version, and the other way round, unless workstream 5 is approved.

## What must not change

These look like oddities in the code but are deliberate:

- **Strict types** from the model's `run_columns.csv`: float → float32, integer → int32; a bad value fails the write instead of becoming empty.
- **Reads return rows in the user's input order**, with a blank row for each molecule not in the store, and repeated inputs repeated.
- **Few, large chunk files** per model (fast listing and scans).
- **Per-molecule access tags in project buckets**, so `persist` can route molecules to public or private.
- **An exact list of stored molecules** (today `index.json` for narrow models, `index.sqlite` for wide). The Bloom filter cannot list or delete keys; remove, push-merge, count and inspect need the exact list.

## Background: why the data is converted so many times

Git history shows how the current design came about:

- **v2 (Oct 2025)** routed each molecule to a *tranche* by RDKit molecular weight × logP, with one buffer per tranche. Rows were handled one by one as dicts, read with `csv.DictReader` (every value a string). `index.json` stored each molecule's tranche.
- **Mar 2026 (`e377098`)** removed tranches: every molecule now goes to `(1, 1)`. The row-by-row buffers stayed.
- **Jun 2026 (`167423e`)** added strict types. Because values could be strings or mixed objects, each value is checked in a Python loop.

Result today:
- Write: CSV → pandas → one dict per row → one list per column → Python loop per value → Arrow → Parquet. A 2,048-column model creates about 200 million Python objects per 100,000 rows.
- Read (ordered streaming path): Parquet → Arrow → pandas → one dict per row keyed by SMILES → pandas → CSV.

The reasons are gone; the structure remains. That is the main target of this plan.

## Workstreams

Sizes: S = up to 2 days, M = up to a week, L = more than a week.

### 0. Benchmark and baseline (S) — first

- Add `benchmarks/` with a script that records, per case: wall time, peak memory, **bytes downloaded**, number of S3 requests. It runs against throwaway local MinIO servers, one playing the local store and one playing the remote, seeded with a read-only copy of the real models. It never writes to the real remote. See [benchmarks/README.md](benchmarks/README.md).
- Cases:
  - Narrow model `eos8a4x` (200 float columns) and wide model `eos5axz` (2,048 int columns), as in [docs/BENCHMARK.md](docs/BENCHMARK.md).
  - Read 1k / 10k / 100k random molecules, and the full 1,355,109 set.
  - Write the full set; write 20 small batches of 1k (the ersilia pattern).
  - `push` and `pull` of one model.
- Save results as `benchmarks/results/<date>_<version>_<stage>.csv`, where the stage label says what the run measures (`baseline`, `ws2-cleanup`, `ws3-write`, …); add a summary to `docs/BENCHMARK.md`.
- `benchmarks/report.py` compares all stages, with narrow and wide models shown separately. It produces figures (speed-up against the baseline, and wall time, peak memory, data downloaded, S3 requests and estimated AWS cost per case) and a table of every number by stage. The costly cases (full-set writes, reads and pulls) run once per stage; the small reads run 3 times and show their spread.
- What the benchmark is for, since there are no fixed targets:
  - **Safety net:** clean-up PRs must not make anything slower or more memory-hungry by accident.
  - **Priorities:** it shows where the real waste is, so effort goes where it pays off.
  - **Evidence:** every performance commit shows before and after, which makes changes easier to review.
- **Done when:** baseline for 2.4.3 recorded and summarised in `docs/BENCHMARK.md`.

### 1. Safety net: tests that pin behaviour (M) — before any refactor

The suite already covers a lot (84 tests, e.g. reorder with duplicates and all-missing in `tests/test_wide_io.py`). Add what is missing:
- Golden round-trip: write a small narrow and a small wide model, read back, compare with a stored expected CSV (values, dtypes, order, blanks, duplicates).
- Strict types: a bad value in a float column fails; `"535.0"` in an integer column is accepted.
- `persist` routes public and private molecules correctly from a project bucket.
- `remove` then read: removed molecules are gone; Bloom filter rebuilt.
- `push` merge: two pushes of different molecules to the same remote model keep both.
- Run `ruff check` and the unit tests in CI on every push and PR, including pushes to `perf/code-optimization` (today CI runs integration tests only).
- Note: `test_writer_buffers_raw_rows_until_flush` pins today's row-dict buffer and will be rewritten in workstream 3.
- **Done when:** all of the above pass on 2.4.4 unchanged.

**Status:** tests written in `tests/test_safety_net.py` (golden files in `tests/golden/`, regenerate with `ISAURA_UPDATE_GOLDEN=1`). `tests/conftest.py` now runs every test session against a throwaway MinIO in docker, with an empty home folder, so tests never read `~/.isaura/.env` and can never reach the real store. Two-machine push is a strict `xfail` (known issue below). CI runs on every push and PR; ruff is report-only until workstream 2 clears the 46 existing warnings, then becomes blocking. The test MinIO is the same source-built image `isaura engine` uses (MinIO no longer publishes images); CI builds it on each run.

### 2. Code review, decision record and clean-up (L) — no behaviour change except bug fixes

**Review first.** Go through the code one module at a time. For each design choice that looks odd, decide whether to keep it, change it or remove it. Record the decision and the reason in `docs/DECISIONS.md` (one short entry each). This record is the documentation the original developer did not leave, and it feeds workstreams 3–5.

Known issues found so far (fix each, or record why it stays):
- **Fixed in 2.4.4 (PR #37). Push could make a remote model unreadable.** Every write replaces `index.sqlite` with only the molecules of that write session. This is deliberate, per the docstring of `build_location_index` ([base.py:573](isaura/base.py#L573)): reads fall back to scanning the files. But `push` treats `index.sqlite` as the complete molecule list and builds the remote Bloom filter from it. Measured in the benchmark: after one full write plus 20 small writes (the ersilia pattern), `push` left a remote Bloom filter with 1,000 molecules instead of 1,375,109, and reading 1,000 stored molecules from that remote copy failed with "inputs not indexed". All the data files were there; only the index and Bloom filter were wrong. 2.4.4 makes `push` and `inspect` rebuild the molecule list from the data files when `index.sqlite` is partial (regression test: `test_push_and_inspect_see_every_key_when_index_is_partial`). Writes still leave a partial index by design: decide in the review whether to keep that.
- **Fixed on this branch.** `isaura read -o` failed on pyarrow 21, which `pyproject.toml` allows: `StreamingCsvSink` passed `quoting_header`, which only pyarrow 22+ accepts. The header is now written by hand, so the output is the same on every pyarrow version.
- `isaura read -o` crashes when any value contains a comma or a quote (for example a string output holding a list): the CSV writer uses `quoting_style="none"` ([progress.py](isaura/progress.py), `StreamingCsvSink`).
- `push` writes to buckets named `isaura-public` / `isaura-private` whatever the configuration says ([manage.py](isaura/manage.py), `IsauraPush.push`).
- `push` copies chunk files by name. If two machines each hold a `chunk_1` for the same model and both push, the second overwrites the first on the cloud, while the merged Bloom filter still claims both sets of molecules. Pinned by the strict `xfail` test `test_pushes_from_two_machines_keep_both`.
- When the Bloom filter says a molecule is stored but its row is missing, reads fail silently: the narrow path returns an empty table and the wide path returns blank rows, with no error (seen in the two-machine test).
- A read that includes a molecule the store does not have exits with an error (`SystemExit`, "inputs not indexed"). "What must not change" below says reads return a blank row for such molecules. Decide which is intended and make code and docs agree.
- An integer output column with blanks comes back from a read as `float64` (pandas cannot hold blanks in a plain integer column). Record whether that is acceptable or whether reads should use pandas' nullable `Int32`.
- The version differs between `pyproject.toml` (2.4.3), the CLI banner and the installed package metadata (2.0.1).
- The Bloom filter checkpoint (every 50,000 molecules, [base.py:460](isaura/base.py#L460)) is uploaded before the rows it covers. If a write or pull crashes midway, the store claims molecules it never wrote, and the next run skips them as duplicates.
- `access.json` is about 129 MB per model on the remote, larger than the data of `eos5axz` (see workstream 5, item 2).

**Then clean up:**
- Split the two large modules:
  ```
  isaura/
    config.py      settings from env, no side effects at import
    storage.py     S3 client, DuckDB connection, range reads, local cache
    index.py       Bloom filter, JSON and SQLite index behind one interface
    schema.py      run_columns types, validation, casting (from parquet.py)
    write.py       IsauraWriter, chunk writing
    read.py        IsauraReader, query and streaming paths, reordering
    admin.py       copy, move, remove, persist, push, pull, inspect, stat
    cli.py
  ```
- Remove tranche leftovers (names like `TrancheState`, the unused `rc` coordinates, `tranches` variables).
- Decide on the approximate search code (Milvus/NNS, `nns.py`): disabled in the CLI and in docker-compose. Proposal: move it to an optional extra (`pip install isaura[nns]`) or remove it.
- Library code raises exceptions instead of calling `sys.exit` (e.g. in `MinioStore.__init__` and the reader); only `cli.py` exits.
- `const.py` stops writing `~/.isaura/.env` at import and stops overriding shell variables.
- Dependencies: replace exact pins `pandas==2.3.0` and `psutil==7.0.0` with ranges, so isaura installs cleanly next to ersilia and model environments.
- Delete `README.old.md`.
- **Done when:** every module reviewed and its decisions in `docs/DECISIONS.md`; known issues fixed or explained; tests from workstream 1 pass; benchmark unchanged (±5%) apart from bug fixes; no module over ~600 lines.

### 3. Write path (L)

1. **Keep data in columns end to end.** pandas chunk → Arrow table → cast to declared types with `pyarrow.compute` (vectorised) → Parquet. Same strict checks as `build_typed_array` ([parquet.py:171](isaura/parquet.py#L171)), done on whole columns. A DataFrame path already exists (`flush_df`, `_write_chunk_df` in [base.py](isaura/base.py)); make the writer use it and delete the row-dict path (`to_dict("records")`, [manage.py:375](isaura/manage.py#L375)).
2. **Bloom check per chunk in one pass**, not a Python lambda per row.
3. **Narrow writes stop rewriting the open chunk.** Today each `write()` downloads the open chunk (up to 2M rows), rewrites it and uploads it ([base.py:1117](isaura/base.py#L1117)). Write a new chunk file instead (readers already list all `chunk_*.parquet`), and add `isaura compact` to merge small chunks into large ones as a maintenance task. Keeps "few, large files" without paying for it on every write.
4. **Fewer metadata uploads.** Upload Bloom filter, index, `access.json` and `catalog.json` once per write call (plus checkpoints), not more.
- **Done when:** the benchmark shows clearly lower time and memory for full-set writes, with no other case worse; 20 small writes no longer re-upload the open chunk; golden tests pass.

### 4. Read path (L)

1. **Local cache for small files** (Bloom filter, indexes, `catalog.json`, model metadata from GitHub), checked by ETag. Today every read downloads the Bloom filter ([manage.py:468](isaura/manage.py#L468)) and fetches metadata from GitHub (`fetch_schema_from_github`).
2. **Schema probe reads only the Parquet footer.** `_detect_parquet_col` downloads a whole chunk to read column names ([manage.py:595](isaura/manage.py#L595)); use `_S3RangeFile`.
3. **Reorder with Arrow, not dicts.** Replace the dict keyed by SMILES in the ordered streaming path ([stream.py:435](isaura/stream.py#L435)) with `pyarrow.compute.index_in` + `take`, or a DuckDB join with row numbers. Keep blanks and duplicates.
4. **Write CSV straight from Arrow** (`pyarrow.csv.write_csv`) instead of pandas `to_csv`. Check how float32 values are printed against the golden files.
5. **Wide reads fetch only the needed row groups** with range requests, using `index.sqlite`, instead of downloading whole chunk files to disk ([stream.py:174](isaura/stream.py#L174)).
6. **Narrow reads use the index** to pick files and row groups, instead of scanning the input column of every file (depends on workstream 5, item 1).
- **Done when:** a 1k or 10k read downloads only a small part of the model, not all of it; full ordered reads are faster, with no other case worse; golden tests pass.

### 5. Metadata changes — needs a team decision (M)

Small format changes. Readers support old and new for at least one minor version; an `isaura reindex` command upgrades existing models.
1. **One index for all models.** Narrow models move from `index.json` (molecule → placeholder `(1, 1)`, [manage.py:378](isaura/manage.py#L378)) to the `index.sqlite` wide models already use: exact molecule list plus real chunk/row-group locations. One code path instead of two.
2. **`access.json` only where needed.** Today a pretty-printed JSON list with one entry per molecule, rewritten on every write ([metadata.py:135](isaura/metadata.py#L135)). In `isaura-public` / `isaura-private` the bucket is the access level, so drop it there; in project buckets store it as Parquet.
3. **Optional, later:** replace `bloom.pkl` (Python pickle, [base.py:408](isaura/base.py#L408)) with a non-pickle format. Loading a pickle can run code, which matters if access to the store widens.

### 6. Documentation and release

- Update README, `docs/HOW_IT_WORKS.md` (remove tranche wording), `docs/CONFIGURATION.md`, `docs/BENCHMARK.md`.
- **Final performance report:** after the last workstream, run the full benchmark one more time and generate the report across every stage (baseline → each workstream). It shows, case by case, how each stage changed speed, memory, data downloaded, requests and estimated AWS cost, and becomes the summary in `docs/BENCHMARK.md`.
- **One release, when every workstream is done** and the "ready to publish" checklist is met. Users and ersilia upgrade once. The version is 3.0.0 if the public API changes, otherwise the next 2.x minor.
- Before the release: run `ersilia serve` with the isaura store on one narrow and one wide model; update `ersilia/ersilia/store/isaura.py` if the API changed.

## Data clean-up on the remote store (after the code work)

A read-only scan of all 219 model versions on the remote store (2026-12-21) found no damage from the push bug fixed in 2.4.4: in every model, all sampled molecules were in the Bloom filter. It found models that store some molecules more than once. Reads still work, but they download 2–2.7 times more data than needed and may return a molecule's row twice. Clean these up once the code work is done, with the fixed tools, and only with explicit approval (it writes to the remote):

| Model | Rows stored | Molecules | Notes |
|---|---|---|---|
| eos3e6s/v1 | 3,609,340 | 1,355,109 | 2.7× |
| eos2egp/v1 | 2,700,223 | 1,355,109 | 2.0× |
| eos59rr/v1 | 2,563,636 | 1,355,109 | 1.9×; 1,241 chunk files |
| eos9ym3/v1 | 2,450,245 | 1,355,109 | 1.8×; one of the batch CSVs with broken headers |
| eos9ivc/v2 | 1,355,122 | 1,355,109 | 13 duplicates; molecule column is named `smiles` |
| eos8a4x/v1 | 1,355,114 | 1,355,109 | 5 duplicates |

## How we work until the release

- All work goes onto the branch `perf/code-optimization`. Nothing is released from it until the end.
- **One change per commit**, with a message that says what changed and why (e.g. "fix: CSV writer works on pyarrow 21"). Performance changes include their benchmark numbers in the message. The history must tell the story, because the final diff will be too big to review in one go.
- **Merge `main` into the branch regularly** (weekly, or whenever `main` changes), so conflicts stay small. `main` is frozen except for urgent fixes.
- **Exception for urgent bugs:** a small bug fix that users need now (for example `isaura read -o` on pyarrow 21) can also go to `main` as a 2.4.x patch release.
- **Keep ersilia working:** `isaura.manage` stays importable with the old names after the module split, because ersilia imports from it. Run `ersilia serve` against the branch at the end of each workstream, not only before the release.
- **Mark each workstream's end** with a git tag (`ws0-done`, `ws1-done`, …) and a full labelled benchmark run (`bench.py run --label <stage>`), so every stage in the final report points to a known commit.

## Order and links with the AWS migration

```
0 Benchmark ─▶ 1 Tests ─▶ 2 Review & clean-up ─┬─▶ 3 Write path
                                               ├─▶ 4 Read path
                                               └─▶ 5 Metadata (if approved)
```

- Workstream 2 tasks that the AWS migration needs (config without side effects, no hardcoded endpoints, exceptions instead of `sys.exit`, a health check that works on any S3) go first.
- Read-path items 4.1 and 4.2 are cheap and cut cost on AWS; ship them with the migration if possible.
- Workstreams 3–5 can run in parallel with the migration: the data format does not change.

## Verification

- Benchmark re-run after each performance change (the `quick` preset is enough), and a full labelled run at the end of each workstream; the final report compares every stage with the 2.4.3 baseline in `docs/BENCHMARK.md`.
- Golden round-trip tests pass on every commit.
- Data written by 2.4.3 is read correctly by the new version, and the other way round (for workstreams 0–4).
- `ersilia serve` with the isaura store enabled works on one narrow and one wide model.

## Open questions

- Agree the "ready to publish" checklist above.
- Keep, move to an extra, or remove the approximate search (NNS) code?
- Approve the metadata changes in workstream 5?
- Owners per workstream.
