# Isaura code optimisation plan

*Audience: isaura developers. Status: draft for team review, December 2026.*

## Why

Isaura will hold precalculations for every model in the Ersilia Model Hub (up to 1,355,109 molecules per model, some models with 2,000+ output columns). The code works, but:

- it is slow and memory-hungry on wide models, mostly because of data conversions left over from the old tranche design;
- reads download more data than they need, which will cost time and money once the remote store is on AWS;
- two index formats and two very large modules (`manage.py` 2.3k lines, `base.py` 1.8k lines) make bugs likely and fixes risky.

This plan makes isaura faster, lighter and easier to maintain **without changing the stored data format** (agreed). Two small metadata changes are proposed separately (workstream 5) for the team to decide.

## Rules for this work

1. **Measure first.** No optimisation without a benchmark number before and after.
2. **Keep behaviour.** The goals behind today's design stay (see "What must not change"). Tests pin them before code changes.
3. **One change per PR**, each with its benchmark result in the description.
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

- Add `benchmarks/` with a script that runs against a local MinIO and records, per case: wall time, peak memory, **bytes downloaded**, number of S3 requests.
- Cases:
  - Narrow model `eos8a4x` (200 float columns) and wide model `eos5axz` (2,048 int columns), as in [docs/BENCHMARK.md](docs/BENCHMARK.md).
  - Read 1k / 10k / 100k random molecules, and the full 1,355,109 set.
  - Write the full set; write 20 small batches of 1k (the ersilia pattern).
  - `push` and `pull` of one model.
- Save results as `benchmarks/results/<date>_<version>.csv`; add a summary to `docs/BENCHMARK.md`.
- **Done when:** baseline for 2.4.3 recorded; the team agrees 2–3 targets (e.g. "wide write of 1.35M molecules under X min and Y GB RAM").

### 1. Safety net: tests that pin behaviour (M) — before any refactor

The suite already covers a lot (84 tests, e.g. reorder with duplicates and all-missing in `tests/test_wide_io.py`). Add what is missing:
- Golden round-trip: write a small narrow and a small wide model, read back, compare with a stored expected CSV (values, dtypes, order, blanks, duplicates).
- Strict types: a bad value in a float column fails; `"535.0"` in an integer column is accepted.
- `persist` routes public and private molecules correctly from a project bucket.
- `remove` then read: removed molecules are gone; Bloom filter rebuilt.
- `push` merge: two pushes of different molecules to the same remote model keep both.
- Run `ruff check` and the unit tests in CI on every PR (today CI runs integration tests only).
- Note: `test_writer_buffers_raw_rows_until_flush` pins today's row-dict buffer and will be rewritten in workstream 3.
- **Done when:** all of the above pass on 2.4.3 unchanged.

### 2. Structure and clean-up (M) — no behaviour change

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
- **Done when:** tests from workstream 1 pass, benchmark unchanged (±5%), no module over ~600 lines.

### 3. Write path (L)

1. **Keep data in columns end to end.** pandas chunk → Arrow table → cast to declared types with `pyarrow.compute` (vectorised) → Parquet. Same strict checks as `build_typed_array` ([parquet.py:171](isaura/parquet.py#L171)), done on whole columns. A DataFrame path already exists (`flush_df`, `_write_chunk_df` in [base.py](isaura/base.py)); make the writer use it and delete the row-dict path (`to_dict("records")`, [manage.py:375](isaura/manage.py#L375)).
2. **Bloom check per chunk in one pass**, not a Python lambda per row.
3. **Narrow writes stop rewriting the open chunk.** Today each `write()` downloads the open chunk (up to 2M rows), rewrites it and uploads it ([base.py:1117](isaura/base.py#L1117)). Write a new chunk file instead (readers already list all `chunk_*.parquet`), and add `isaura compact` to merge small chunks into large ones as a maintenance task. Keeps "few, large files" without paying for it on every write.
4. **Fewer metadata uploads.** Upload Bloom filter, index, `access.json` and `catalog.json` once per write call (plus checkpoints), not more.
- **Done when:** wide full-set write meets the agreed target; 20 small writes no longer re-upload the open chunk; golden tests pass.

### 4. Read path (L)

1. **Local cache for small files** (Bloom filter, indexes, `catalog.json`, model metadata from GitHub), checked by ETag. Today every read downloads the Bloom filter ([manage.py:468](isaura/manage.py#L468)) and fetches metadata from GitHub (`fetch_schema_from_github`).
2. **Schema probe reads only the Parquet footer.** `_detect_parquet_col` downloads a whole chunk to read column names ([manage.py:595](isaura/manage.py#L595)); use `_S3RangeFile`.
3. **Reorder with Arrow, not dicts.** Replace the dict keyed by SMILES in the ordered streaming path ([stream.py:435](isaura/stream.py#L435)) with `pyarrow.compute.index_in` + `take`, or a DuckDB join with row numbers. Keep blanks and duplicates.
4. **Write CSV straight from Arrow** (`pyarrow.csv.write_csv`) instead of pandas `to_csv`. Check how float32 values are printed against the golden files.
5. **Wide reads fetch only the needed row groups** with range requests, using `index.sqlite`, instead of downloading whole chunk files to disk ([stream.py:174](isaura/stream.py#L174)).
6. **Narrow reads use the index** to pick files and row groups, instead of scanning the input column of every file (depends on workstream 5, item 1).
- **Done when:** bytes downloaded per query drop for 1k/10k reads; ordered read targets met; golden tests pass.

### 5. Metadata changes — needs a team decision (M)

Small format changes. Readers support old and new for at least one minor version; an `isaura reindex` command upgrades existing models.
1. **One index for all models.** Narrow models move from `index.json` (molecule → placeholder `(1, 1)`, [manage.py:378](isaura/manage.py#L378)) to the `index.sqlite` wide models already use: exact molecule list plus real chunk/row-group locations. One code path instead of two.
2. **`access.json` only where needed.** Today a pretty-printed JSON list with one entry per molecule, rewritten on every write ([metadata.py:135](isaura/metadata.py#L135)). In `isaura-public` / `isaura-private` the bucket is the access level, so drop it there; in project buckets store it as Parquet.
3. **Optional, later:** replace `bloom.pkl` (Python pickle, [base.py:408](isaura/base.py#L408)) with a non-pickle format. Loading a pickle can run code, which matters if access to the store widens.

### 6. Documentation and release

- Update README, `docs/HOW_IT_WORKS.md` (remove tranche wording), `docs/CONFIGURATION.md`, `docs/BENCHMARK.md`.
- Releases:
  - **2.5.0** — workstreams 0–2 (no behaviour change).
  - **2.6.0** — workstreams 3–4.
  - **2.7.0** — workstream 5, if approved (reads old and new).
- After each release: run `ersilia serve` with the isaura store on one narrow and one wide model; update `ersilia/ersilia/store/isaura.py` if the API changed.

## Order and links with the AWS migration

```
0 Benchmark ─▶ 1 Tests ─▶ 2 Structure ─┬─▶ 3 Write path
                                       ├─▶ 4 Read path
                                       └─▶ 5 Metadata (if approved)
```

- Workstream 2 tasks that the AWS migration needs (config without side effects, no hardcoded endpoints, exceptions instead of `sys.exit`, a health check that works on any S3) go first.
- Read-path items 4.1 and 4.2 are cheap and cut cost on AWS; ship them with the migration if possible.
- Workstreams 3–5 can run in parallel with the migration: the data format does not change.

## Verification

- Benchmark re-run after each PR; final results against the 2.4.3 baseline in `docs/BENCHMARK.md`.
- Golden round-trip tests pass on every PR.
- Data written by 2.4.3 is read correctly by the new version, and the other way round (for workstreams 0–4).
- `ersilia serve` with the isaura store enabled works on one narrow and one wide model.

## Open questions

- Targets: which numbers count as "done"?
- Keep, move to an extra, or remove the approximate search (NNS) code?
- Approve the metadata changes in workstream 5?
- Owners per workstream.
