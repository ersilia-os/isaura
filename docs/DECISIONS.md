# Isaura design decisions

This file records why isaura works the way it does. Every design choice that looked odd during the
workstream 2 review (December 2026) has one entry: **keep** (and why), **change** (to what) or
**remove**. It replaces the reasoning the original code never wrote down. When you change one of
these behaviours, update its entry.

**Status** of each entry: *Decided* (agreed, keep as is), *Proposed* (the review's recommendation,
waiting for agreement), *Open* (needs a team decision), *Done* (changed, with the commit or release).
**Behaviour change** says whether users would notice the change.

Line numbers refer to the code at tag `ws1-done`.

---

## 1. Deliberate choices to keep

**K1. Strict output types from `run_columns.csv`.** *Decided.* Float columns are stored as float32,
integer columns as int32, and a value that cannot be converted makes the write fail instead of
becoming empty. Reason: a silent blank is indistinguishable from "the model returned nothing".

**K2. Reads return rows in input order, repeats included.** *Decided.* Callers (ersilia, the CLI) join
results back by position.

**K3. Few, large chunk files per model.** *Decided.* Listing and scanning cost grows with the number of
files. See C9 for how incremental writes erode this.

**K4. Chunk files are never appended to, only added.** *Decided* (commit ddf2b6e). Rewriting a
partial chunk to append rows cost more than writing a new one. Consequence: every write session
ends with its own partial chunk, so a compaction step is needed (S7).

**K5. Per-molecule access tags in project buckets.** *Reversed by WS5.2* (24 December 2026): the
project's access level decides. Tags written by older versions are still followed.

**K6. The bucket decides access, not the caller.** *Decided* (isaura 2.3.0, commit 8fb331a).
`IsauraWriter` reads the access level from the bucket's `access.json`; it no longer accepts an
`access` argument. ersilia still passes `access=` and must be updated (decided December 2026:
change ersilia, not isaura).

**K7. An exact list of stored molecules besides the Bloom filter.** *Decided.* `index.sqlite`
for every model (WS5.1; narrow models had `index.json`). The Bloom filter cannot list or delete keys; remove, push merge, count and
inspect need the exact list.

**K8. `index.sqlite` lists every stored molecule.** *Done* (bee178f, December 2026). Until then each write
session uploaded an `index.sqlite` holding only its own molecules
([base.py:573](../isaura/base.py#L573)), readers fell back to a full scan for the rest, and `push` and
`inspect` had to be fixed for it in 2.4.4. Now writes, persist and pull merge their rows into the
stored index; a model without one, or with a pre-K8 partial one, gets its older chunks scanned in once.
This removes the class of bugs behind the 2.4.4 push fix. Cost: one index download per write; measure
it in workstream 3. Tests `test_k8_*`.

**K9. Bloom filter false-positive rate 1e-14.** *Decided.* A false positive silently skips a write, so
a very low rate is worth the size (about 27 MB at 1.35 M molecules).

**K10. `IsauraChecker.seen_many` returns `{input: [found, bucket]}`.** *Decided.* ersilia uses the
bucket element to route reads. Part of the public API.

**K11. `isaura.helpers` stays as a small public facade.** *Proposed.* ersilia imports `logger` from it.
Give it an explicit `__all__`; internal modules import from the real modules instead (S10).

**K12. MinIO is built from source** (`isaura/configs/minio.Dockerfile`). *Decided* (commit 4613cfa).
MinIO no longer publishes images or binaries. Tests and CI use the same image.

**K13. Temporary files live outside `/tmp`** (`~/isaura/isaura-temp`). *Decided.* `/tmp` is often
small or in RAM, and wide pulls spill gigabytes. See R10 for clean-up of leftovers.

**K14. Wide reads wait for in-flight downloads on early exit**
([stream.py:330](../isaura/stream.py#L330)). *Decided.* Avoids racing the temp-directory removal.

**K15. The local index database is written without journaling** (`journal_mode=OFF`). *Decided.* It is
a temporary file rebuilt from scratch on failure.

---

## 2. Privacy and data safety (fix first)

**P1. `persist` copied the full list of private molecules into the public bucket.** *Done* (56f723a: each bucket now gets only its own tags, merged with the tags already there; an unreadable existing file stops the command instead of being overwritten; test `test_persist_gives_each_bucket_only_its_own_access_tags`).
`_copy` passes the project's whole per-model `access.json` (public and private SMILES) to both the
public and the private writer, which upload it verbatim
([base.py:1386](../isaura/base.py#L1386)). `push` then relays it to the cloud. It also overwrites
instead of merging. ersilia runs `persist` after every write, so ersilia users are affected.
**Change:** each bucket gets only its own molecules, merged with what is there; or no `access.json` in
canonical buckets at all (the bucket is the tag). Behaviour change: yes. The cloud
private bucket is empty (December 2026), so nothing private was persisted and pushed: the remote is
not affected, only local stores.

**P2. `persist` of a wide model put private molecules in the public `index.sqlite`.** *Done* (56f723a: each writer now has its own temporary folder; test `test_persist_keeps_each_bucket_index_to_its_own_molecules`). The
public and private writers share one temporary index file (same `tmpdir_sinkw`,
[base.py:1285](../isaura/base.py#L1285)), so each uploaded index lists both sets. Reproduced locally.
The inflated public index also makes `push` add private keys to the cloud public Bloom filter.
**Change:** one index file per writer. Behaviour change: yes (fixes it).

**P3. Missing or unknown access tags fail open to public.** *Done* (cba3087: unknown or missing tags raise; an absent project access.json still means public; tests test_p3_*). Any tag other than exactly
`private` (a typo, `"Private "`, a missing field) routes to public
([base.py:1724](../isaura/base.py#L1724)); a missing or unreadable bucket `access.json` is read as
public ([manage.py:243](../isaura/manage.py#L243)); a failed tag upload is ignored. **Change:**
accept only `public`/`private`, fail on anything else. Behaviour change: yes, for broken metadata.

**P4. `isaura create` on an existing project overwrites its access level.** *Done* (December 2026: a
project that holds data keeps its access level and `create` with another level fails; the same level
only reports that the project exists; an empty bucket can still be given one; names must follow the
S3 rules; tests `test_p4_*`). Re-running it
with `--access public` silently turns a private project public
([cli.py:156](../isaura/cli.py#L156)). **Change:** refuse if the project exists with another access
level; validate names against S3 rules (lowercase, 3–63 characters). Behaviour change: yes.

**P5. `isaura destroy` without `-m` destroys the whole project, even when `-v` is given.** *Decided: keep*
(December 2026). This is intended: the command destroys a project bucket or one model version in it.
The only protection is that `isaura-public` and `isaura-private` can never be destroyed as a whole.

**P6. Unreadable index files are treated as absent, then overwritten.** *Done* (cba3087: only a missing file means new, any other load error raises; tests test_p6_*). Any error while
downloading `bloom.pkl` or `index.json` (timeout, server error, the MinIO lock error) gives an empty
filter, which the caller later uploads over the real one
([base.py:405](../isaura/base.py#L405)). During `push`, the cloud forgets every molecule other
machines pushed. **Change:** only "not found" means new; any other error aborts. Behaviour change:
yes (fails instead of corrupting).

**P7. Direct writes into `isaura-public` / `isaura-private` are allowed.** *Decided: keep*
(December 2026). Commit 8fb331a removed the CLI check that required `--force`, and it stays removed.
**Change:** delete the `--force` option, which is still defined but unused.

**P8. Two-machine `push` overwrites chunks.** *Done* (December 2026: new chunks are named
`chunk_<n>.parquet` with n = microseconds since 1970 × 1000 plus 3 random digits, always above the
model's last chunk; unique across machines and increasing in time, so "first stored copy wins" (C3)
still means first written; still `chunk_<int>`, so isaura 2.4.x reads it; existing files keep their
names; tests `test_pushes_from_two_machines_keep_both`, `test_p8_*`). `push` copies chunk files by name, so a second
machine's `chunk_1` replaces the first's; locally, two writers on one model pick the same next chunk
number ([base.py:854](../isaura/base.py#L854)). Was pinned by a strict xfail test, which now passes.
**Change:** unique chunk names, so files never collide. Behaviour change: chunk file names.

**P9. The Bloom filter checkpoint is uploaded before the rows it covers.** *Done* (cba3087: molecules join the filter only after their rows are uploaded; tests test_p9_*). Every 50,000
molecules ([base.py:460](../isaura/base.py#L460)). A crash mid-write leaves the store claiming
molecules it never wrote. **Change:** upload the filter only after the rows. Behaviour change: no
(only after a crash).

**P10. `bloom.pkl` is a Python pickle.** *Proposed* (later). Anyone who can write to a bucket can run
code on every machine that reads it, and the format is tied to the unmaintained `pybloom-live`.
**Change:** store the bit array and parameters in a plain format. For now record: bucket writers are
trusted.

**P11. `~/.isaura/.env` holds cloud secrets with default permissions** (readable by every local user
on this machine: `-rw-rw-r--`). *Done* (cba3087: `~/.isaura/.env` is owner-only, existing files are tightened; tests
`test_p11_*`). Behaviour change: no.

**P12. The local MinIO listens on all network interfaces** with fixed credentials
(`isaura/configs/docker-compose.yml`). *Done* (December 2026: ports bound to `127.0.0.1`, container `isaura-minio`; `isaura engine
--start` replaces an old `minio` container, data in `~/minio-data` is kept, and `--status` points to
that; tests `test_p12_*`). Anyone on the same network can read and write the
local store. **Change:** bind to `127.0.0.1`; rename the container from `minio` to `isaura-minio`.

---

## 3. Wrong results and silent data loss

**C1. Spaces around a molecule break reads.** *Done* (70d70f8, December 2026: write and pull/copy store the stripped molecule; tests test_c1_padded_input_is_stored_stripped_and_readable, test_c1_sink_writer_stores_stripped_input). Writers strip spaces before the Bloom check
but store the original value ([manage.py:353](../isaura/manage.py#L353),
[base.py:1311](../isaura/base.py#L1311)). A read of the clean molecule passes the Bloom check and
finds no row. **Change:** store the stripped value. Behaviour change: only for padded inputs.

**C2. A file without an `input`/`smiles` column writes nothing, silently.** *Done* (24f3966, December 2026: a frame/CSV without input or smiles raises ValueError; NaN/None/blank inputs are dropped and reported as blank inputs, separately from duplicates; tests test_c2_frame_without_molecule_column_raises_and_stores_nothing, test_c2_empty_inputs_are_dropped_not_stored_as_text, test_c2_sink_writer_drops_empty_inputs). Every row is
dropped and reported as "duplicates skipped" (the cause of the eos3mk2/eos9ym3 header incident).
Empty input cells are stored as the text `"nan"`. **Change:** fail on a missing column, drop empty
inputs, report blanks separately from duplicates. Behaviour change: yes.

**C3. Reads hide missing rows.** *Done* (ae641d8, December 2026: every read path returns one row per input in input order, first stored copy wins, a molecule the Bloom filter claims without a row is padded and reported; a chunk download is retried 3 times then fails the read; read_batched(ordered=False) yields found rows only; tests test_c3_molecule_in_bloom_without_row_is_padded_and_reported, test_c3_duplicate_stored_row_returns_one_row_per_input, test_c3_failed_chunk_download_is_retried_then_fails_the_read, test_c3_reorder_takes_first_stored_copy_and_pads_misses). When the Bloom filter says a molecule is stored but no row
exists, the narrow DuckDB path returns fewer rows, the other paths return blank rows, and none
reports it. A chunk that fails to download is skipped with a warning
([stream.py:196](../isaura/stream.py#L196)), so its molecules come back blank and the command
succeeds. **Change:** one contract for all read paths: one row per input, misses counted and
reported; a failed download retries then fails. Behaviour change: yes.

**C4. A read with any unstored molecule exits.** *Done* (ae641d8, December 2026: unstored molecules come back as blank rows with one warning (count and up to 5 examples) and are not looked up; pull skips them with a warning; tests test_c4_unstored_molecules_read_as_blank_rows_with_one_warning, test_c4_pull_skips_unstored_molecules). Exact mode stopped with "inputs not indexed"
([manage.py:584](../isaura/manage.py#L584)), while the earlier plan said blank rows. Contract, matching
C3: a blank row for each unstored molecule and one warning with the count. ersilia filters with
`IsauraChecker` first, so it is not affected.

**C5. ersilia's private reads stop ersilia.** *Decided: postponed* until isaura is ready. ersilia switches a reader to the private bucket by
setting `reader.bucket`, but the reader keeps the public bucket's Bloom filter, finds the private
molecules "not indexed" and calls `sys.exit`, which ersilia does not catch. **Change:** either a
bucket change rebuilds the filter, or ersilia uses one reader per bucket (fits K6: change ersilia).
Also fixed by R1 (exceptions instead of exit).

**C6. Wide or narrow is decided from live GitHub metadata.** *Done* (b2e2e97, December 2026: writes record output_dimension in catalog.json; reader, copy and pull take it from there, then GitHub, then one stored chunk footer, and use is_wide(); a GitHub fetch must return HTTP 200 metadata (timeout 5/30 s) or it raises, so a new model cannot be written without it; tests test_c6_catalog_records_output_dimension, test_c6_wide_layout_comes_from_catalog_when_github_fails, test_c6_layout_counted_from_stored_chunk_without_catalog_or_github, test_c6_new_model_write_fails_without_github_metadata, test_c6_fetch_schema_from_github_rejects_error_pages, test_c6_github_requests_have_a_timeout). If GitHub is unreachable or
rate-limited, a 404 page is parsed as metadata ([metadata.py:117](../isaura/metadata.py#L117)) and a
wide model is treated as narrow: written with 2 M-row chunks and `index.json`, read through DuckDB
(out of memory). The reader also hardcodes `>= 100` instead of the configurable threshold.
**Change:** record the layout in `catalog.json` at write time and read it from there; GitHub only
as a fallback; a failed fetch is an error. Behaviour change: yes, when GitHub fails.

**C7. Without `run_columns.csv`, types are guessed per batch.** *Done* (ff161a5: writes fail when run_columns.csv cannot be fetched or declares an unknown type; ISAURA_ALLOW_INFERRED_TYPES=1 restores the old fallback with a warning; tests test_c7_*). A missing or rate-limited
file logs an error and the write continues with inferred types, which can differ between batches,
breaking K1. Unknown declared types become strings. **Change:** fail, with an explicit override.

**C8. Pulled integer columns with blanks become float64.** *Done* (e003888, December 2026: persist and pull take column types from the stored chunk's Parquet schema, so an int32 column with blanks stays int32; tests test_c8_persist_and_pull_keep_integer_column_with_blanks_as_int32, test_c8_resolve_copy_types_prefers_stored_schema). `resolve_copy_types` reads types
from the pandas frame, where an int32 column with nulls is already float64
([parquet.py:252](../isaura/parquet.py#L252)). **Change:** take types from the Parquet schema.

**C9. `remove` can rebuild an incomplete Bloom filter.** *Done* (4c398bb: remove takes membership from the Bloom filter and rebuilds filter, index.json (if present) and index.sqlite from the surviving chunks; a failed chunk rewrite aborts before any index changes; repeated keys de-duplicated; scan errors raise; tests test_c9_*). For models with an `index.json`,
membership and the rebuilt filter come from `index.json`, which wide writers stopped updating in
workstream 4; molecules written since are dropped from the filter. A chunk that fails to rewrite or
scan is skipped, yet the molecules are removed from the index. Models with repeated rows crash the
index rebuild after the chunks were rewritten. **Change:** rebuild from the chunk files, abort before
touching any index if a chunk fails, de-duplicate keys. Behaviour change: yes.

**C10. `persist` and `pull` swallow errors.** *Done* (ee4de67: persist and pull abort on any add_rows error; tests test_c10_persist_chunk_upload_failure_aborts). `_SinkWriter.add_rows` catches everything but
`RuntimeError` (so a bad cast or failed upload becomes "0 rows added",
[base.py:1342](../isaura/base.py#L1342)); a retry can store rows twice. **Change:** let errors abort
the command.

**C11. `pull` reports the wrong count.** *Done* (7e53afa, December 2026: pull prints the molecules added this run plus how many were already local, and writes access.json tags with the local bucket's access; tests test_c11_pull_counts_only_molecules_added_this_run, test_c11_pulled_model_has_access_tags). "N rows fetched" prints the total stored locally,
not the rows pulled ([base.py:1671](../isaura/base.py#L1671)). Pulled models get no per-model
`access.json`, so they cannot be persisted later.

**C12. `inspect` ignores a `smiles` header** *Done* (ec483ff, December 2026: inspect -i accepts input or smiles (ValueError, clean CLI error, otherwise) and decides presence with each model's Bloom filter; tests test_c12_inspect_accepts_input_or_smiles_header, test_c12_inspect_without_molecule_column_raises, test_c12_inspect_uses_bloom_filter_like_read). It reported 0 rows; it also decides presence from the index
while `read` uses the Bloom filter, so the two can disagree. **Change:** same header handling and same
membership test as `read`.

**C13. Log messages lose text in square brackets.** *Done* (130af24, December 2026: console logger uses markup=False; tests test_c13_log_messages_keep_square_brackets). The console logger reads messages as
Rich markup ([logging.py:38](../isaura/logging.py#L38)): `[stream]`, `[dtype]` and SMILES atoms like
`[nH]` disappear (checked: `c1cc[nH]c1` prints as `c1ccc1`), and a message containing `[/` is lost.
**Change:** `markup=False`.

**C14. `isaura read -o` crashes on values with commas or quotes.** *Done* (b0e1e0e, December 2026: values and header names are quoted only when they contain a comma, quote or newline; tests test_c14_streaming_csv_sink_quotes_values_that_need_it). The CSV writer uses
`quoting_style="none"` ([progress.py](../isaura/progress.py)). **Change:** quote when needed.

**C15. `persist -o DIR` crashes** after downloading every model in the project, not just the one asked
for. *Done* (December 2026: `-o` removed from `persist`, with the dump code behind it and the
`output_dir` parameter of `IsauraCopy`/`IsauraPull`, which ersilia never passes; test `test_c15_*`).

**C16. Catalog and stats can mix up `v1` and `v10`.** *Done* (8b24e9c, December 2026: inspect, catalog and stats list model/version prefixes with a trailing /; tests test_c16_inspect_and_stats_keep_v1_and_v10_apart). Model prefixes have no trailing `/`
([manage.py:1865](../isaura/manage.py#L1865)). **Change:** add it.

---

## 4. Robustness

**R1. Library code calls `sys.exit`.** *Done* (December 2026: library code raises `isaura.errors.IsauraError`, with the
original error kept as its cause; the CLI catches it in one place, prints the message and exits 1;
`configure.py`, the interactive `isaura configure` screens, still exits; tests `test_r1_*`). `MinioStore`, the reader and others exit the process;
ersilia catches `Exception`, not exits. **Change:** raise exceptions; only `cli.py` exits.

**R2. Configuration has side effects and surprises.** *Done*, except the single settings object, which comes with the module split (S8)
(December 2026: settings are `ISAURA_<NAME>` (`ISAURA_TEMP_DIR` for `STORE_DIRECTORY`); the shell
wins over `~/.isaura/.env`; import writes nothing and leaves `os.environ` alone; old names work until
the next release: silently in the file, with a warning in the shell, never from the shell for the
generic `BATCH`, `TIMEOUT`, `FLUSH_EVERY`, `COLLECTION`, `STORE_DIRECTORY`; `isaura configure` writes
the new names plus the old ones isaura 2.4 reads; a bad value fails naming the setting; bloom file,
wide threshold and run_columns path are fixed; no built-in remote address; tests `test_r2_*`). Importing isaura writes
`~/.isaura/.env` and lets it override shell variables; about 70 variables are parsed at import, some
with generic names (`BATCH`, `TIMEOUT`, `STORE_DIRECTORY`), so an unrelated `BATCH=small` breaks
`import isaura`; `TIMEOUT` becomes a string when set. Layout-defining values
(`WIDE_OUTPUT_DIM_THRESHOLD`, `BLOOM_FILENAME`) can be overridden, which makes existing data
unreadable. A stale cloud IP is the fallback endpoint. **Change:** one settings object, no file
written at import, shell wins over `.env`, `ISAURA_` prefix, layout values fixed, no hardcoded
endpoint.

**R3. Cloud credentials fall back to local ones.** *Done* (December 2026: every remote store gets its keys from
`cloud_credentials(bucket)`: the private pair for `isaura-private`, the public pair otherwise; a
missing pair raises "run isaura configure --remote" instead of sending the local keys; tests
`test_r3_*`). With cloud keys unset, isaura sends the
local keys to the cloud endpoint ([base.py:198](../isaura/base.py#L198)). `pull`, `inspect` and
`stats` use the public key pair even for `isaura-private`, unlike `push`. **Change:** one
`cloud_credentials(bucket)` helper; require explicit keys.

**R4. Network calls without timeouts.** *Proposed.* GitHub metadata fetches
([metadata.py:19](../isaura/metadata.py#L19)) and the NNS posts (`timeout=None`) can hang forever.

**R5. `pull` needs the local bucket to exist** but `create` refuses canonical names, so on a fresh
machine the README's `isaura pull -pn isaura-public` fails. *Done* (December 2026: decided not to
create it silently, since `isaura engine --start` already creates both canonical buckets; a missing
local `isaura-public`/`isaura-private` now gives an error that says to run `isaura engine --start`;
tests `test_r5_*`).

**R6. `delete_prefix` ignores per-object errors** reported by S3 and counts them as deleted.
*Done* (December 2026: it counts only deletes S3 confirms, runs every batch, then raises with the
number of refused objects and up to 5 of them; `destroy` reports "Destroy incomplete" and exits 1;
tests `test_r6_*`).

**R7. The DuckDB connection is a process-wide singleton.** *Done* (December 2026: one connection per store (endpoint and keys), shared within
the process and created on the first query, so a second store cannot re-point the first and code
that never queries (wide reads, writes) never installs httpfs; `close()`, the `threads` argument and
`PRAGMA enable_object_cache` removed; tests `test_r7_*`). Creating one for another endpoint
silently re-points every other user of it; `close()` leaves it broken; it installs `httpfs` (needs
internet) even when unused. **Change:** one connection per configuration, created on first use.

**R8. The logger takes over the host's logging.** *Done* (December 2026: import removes only loguru's untouched default handler,
never handlers the host added; isaura's console shows only isaura's records (`logger.disable("isaura")`
silences them); `logger.exception()` logs tracebacks and `-V` shows the cause of an isaura error;
colours only on a terminal, `FORCE_COLOR=1` forces them; tests `test_r8_*`). `logger.remove()` at import deletes every
loguru sink in the process; errors are logged as `logger.error(e)`, so tracebacks are lost; ANSI
colours are forced even when piped. **Change:** add only isaura's own sink; log exceptions with
tracebacks; detect terminals.

**R9. `catalog` and `info` report errors with exit code 0.** *Done* (December 2026: missing project
name, missing remote credentials, unknown project, bad credentials and no connection exit 1; "no
models/projects found" stays 0; tests `test_r9_*`). Scripts could not detect failure.

**R10. Temporary directories leak after a crash or kill.** *Done* (December 2026: temp folders are
named with their creator's process id; the first temp folder a process makes removes `isaura_*`
folders whose process is gone, and folders from older versions (no id) untouched for 24 hours, then
logs how much it freed; tests `test_r10_*`).

**R11. Exact pins `pandas==2.3.0`, `psutil==7.0.0`** stop isaura installing next to anything that needs
another version. *Done* (December 2026): `pandas>=2.2,<3`, `psutil>=5.9`. The full suite passes with
the oldest (pandas 2.2.3, psutil 5.9.8) and with pandas 2.3.0. Under pandas 3.1 values are identical but
text columns come back as `str` instead of `object`, so pandas 3 stays out until that is decided.

---

## 5. Simplify (no behaviour change unless stated)

*Decided* (22 December 2026): all go except S7. Order: S10, S11, S6, S9, S5, S4, S2+S3, S1, S8.

**S1. One read engine instead of six combinations.** *Done.* Large narrow ordered reads use the same on-disk reorder as wide reads (`stream_parquet_filtered_ordered` removed); `read()` collects `read_batched()`; `copy` reads through `IsauraReader` (wide location index, old molecule column names; a tagged molecule with no row is skipped with one warning). Bench, narrow 1.35 M, old → new: read 85.7 s / 3,434 MB → 86.7 s / 3,444 MB; read to CSV 120.9 s / 3,604 MB → 98.3 s / 3,453 MB. Peak memory is the chunk streaming, not the reorder. Was: Half done by C3 (`read()` and
`read_batched()` share one path); left: the bounded reorder for large narrow reads, and transfers reuse
the reader's engine choice. `read()`, `read_batched(ordered=True/False)` ×
DuckDB / stream / wide. `read()` becomes `concat(read_batched())`; one source iterator per mode; the
bounded external reorder replaces the unbounded in-memory one (`stream_parquet_filtered_ordered`
keeps every row as a dict). Fixes C3 in one place.

**S2. One writer core.** *Done* (with S3). `WriteCore` in base.py does dedupe, register, flush and finalize for both `IsauraWriter` (strict types) and the copy/pull sink (lossless types). `access.json` is merged one way everywhere: one record per molecule, newest tag wins, saved with the fast JSON encoder in 50,000-record pieces. Benchmark (one run each, same entries and chunks), old → new: narrow full write 131.8 s / 1,242 MB → 81.0 s / 1,396 MB; narrow 20 small writes 192.9 s / 944 MB → 198.6 s / 1,295 MB (measured before the piece-wise save, which removes ~100 MB+ of that); wide full write 1,301.8 s / 5,769 MB → 439.7 s / 4,101 MB; wide 20 small writes 206.9 s / 1,420 MB → 209.0 s / 1,501 MB. Was: `IsauraWriter.write` and `_SinkWriter` duplicate the dedupe, register, flush
and finalize logic and have drifted (merge vs overwrite of `access.json`, raise vs swallow). Share
one core with a type-policy parameter (strict for writes, lossless for copies).

**S3. One chunk path.** *Done* (with S2). `ChunkState.flush` takes a DataFrame or a list of them and writes each piece straight to the file (no merged copy, no forced `gc.collect()`); same row groups as one frame (`test_s3_*`). Was: `ChunkState` has row-dict and DataFrame twins of every method
(`flush`/`flush_df`, `_write_chunk`/`_write_chunk_df`, …). Keep the DataFrame/Arrow path only; the
writer stops buffering up to 2 M Python dicts.

**S4.** *Done.* `utils.list_chunks` / `is_chunk_key` (chunks sorted by number, oldest first) and
`IsauraInspect.model_listing` / `molecule_counts` (catalog.json, else chunk footers; size = every file of
the model), shared by `catalog` and `stats`. Local `catalog` on eos8a4x + eos5axz: 14.4 s, 520 MB →
0.6 s, 160 MB. **One chunk-listing helper** (five copies today) and **one "count = catalog, else Parquet footers"
helper** (four copies across `IsauraInspect` and `IsauraStat`, about 680 lines together, which
disagree on sizes and types).

**S5. One retry policy.** *Done:* one attempt each, on top of boto's own retries; one clear error. Three hand-written upload-retry loops sit on top of boto's own retries (up
to 15 attempts).

**S6. `IsauraChecker` becomes read-only.** *Done.* Keep `seen_many` (K10); remove `register`, its checkpoint
counter and `close`, which can only create Bloom/data disagreement.

**S7. Compaction.** *Decided: no command* (23 December 2026). Small chunks (K4 adds one per write
session) are merged by hand during the AWS data migration; isaura gets no `compact` command or
compaction step at `push`. Behaviour change: none in the code.

**S8.** *Done.* `base.py` (removed) and `manage.py` became `storage.py` (S3/DuckDB access, 392 lines),
`index.py` (Bloom filter, location index, catalog.json, 519), `write.py` (writer, chunks, 714), `read.py`
(reader, checker, 742), `transfer.py` (copy, pull, push, 481) and `admin.py` (catalog, stats, remove,
723). Code moved unchanged by script. `manage.py` only re-exports the public classes, so
`from isaura.manage import ...` (ersilia, docs/API_AND_CLI_USAGE.md) keeps working; a test checks the
classes are the same objects. Differs from the plan: two files instead of one `admin.py` (it would be
~1,160 lines); `const.py` and `parquet.py` keep their names. Was: **Split the two large modules** (`base.py` 1,797 lines, `manage.py` 2,341) as in the plan; keep
`isaura.manage` importable with the old names (ersilia).

**S9. Approximate search (NNS).** *Done: optional, switched on by setting `ISAURA_NNS_ENDPOINT`*
(an `isaura[nns]` extra would add no packages, so the code could not tell it is on). Disabled in the CLI, yet `pull` and `persist` still post every
SMILES to `127.0.0.1:8080` with no timeout, and ersilia can still pass `approximate=True`.
Without the setting, nothing is posted and `approximate=True` raises a clear error. Only the new name
counts: the old `NNS_ENDPOINT` was written into every `.env` by old `isaura configure`, so it is ignored
and `configure` does not convert it. The insert post has a timeout.

**S10. Imports.** *Done.* `isaura.helpers.logger` stays (ersilia). `helpers.py` star-imports `const` and `utils` and re-exports from eight modules under
`noqa`, which hides dead code from ruff. Internal modules import from the real module.

**S11. Naming.** *Done.* Names in the code only: the `tranches/` storage folder and the dummy
`[1,1]` values in `index.json` stay (older isaura versions may read them). `self.access_key` is the `access.json` object key while the `access_key` parameter is a
credential; `STORE_DIRECTORY` is the temp directory; `secrete`; `writter`; tranche leftovers
(`TrancheState`, `tranches`, dummy `rc=(1,1)` coordinates).

---

## 6. Remove (dead code, verified by search over `isaura/`, `tests/`, `benchmarks/` and ersilia)

*Decided: all go* (22 December 2026). Re-checked against the code after the WS2 fixes; ersilia uses
none of it. "Dead" means nothing calls it; unless stated, removing it changes nothing for anyone.

**A. Library code that never runs.** *Done.*
- D1. `IsauraMover`, `_BaseTransfer._delete` and the commented-out `move` command.
- D2. `IsauraWriter._set_schema`.
- D3. `_BaseTransfer.select_rows` (the batched one stays), `_load_index`, `_pull`.
- D4. `_BaseTransfer.bi` and `self.base`: every pull, persist and copy loaded the Bloom filter (and
  `index.json`) of its bucket and never used it. Measured on eos8a4x with a local copy: setup 0.13 s →
  0.05 s, about 55 MB less memory; a fresh `pull_full` is unchanged (126.7 s → 125.4 s).
- D5. The narrow "append to the unfilled chunk" path (`if st["open"]` blocks, `mode="append"`,
  `existing_local`, `_rows_in_remote`, `_rows_to_frame`): every flush reset the open chunk first, so it
  never ran (K4). The chunk state keeps only `next`.
- D6. `BloomIndex.rc()`. The dummy `[1,1]` coordinates stay (S11).
- D7. `IsauraInspect.load_metadata`, `list_available`, `entries_from_chunks`, `duckdb_columns`,
  `find_chunk_keys`, `find_any_chunk_key`, `list_objects`.
- D8. The `heavy_index` option of `IsauraInspect` (never set).
- D9. `utils.get_desc`, `utils.split_csv`, `stream._yield_filtered_chunks`,
  `progress.track_write_progress`, `progress.spinner`.
- D10. `query.chunked_query_batched` and its tests.

**B. Command line.** *Done.*
- D11. Eight option definitions no command uses (`opt_model_opt`, `opt_ins_input_file`, `opt_access`,
  `opt_yes_flag`, `opt_force_flag` (P7), `opt_cloud`, `opt_isaura_dir`, `opt_stats_outdir`).
- D12. The hidden, ignored `stats --isaura-dir`. Only someone typing `-d` notices ("no such option").
- D13. "csv/h5" in the `read -o` help: h5 was never supported.

**C. Settings.** *Done.*
- D14. `ISAURA_COLLECTION`, `ISAURA_IMMUTABLE_CHUNK_COLS_THRESHOLD`, `ISAURA_WIDE_READ_SLICE` (nothing
  reads them).

**D. Packaging and repo files.** *Done.* The wheel shrinks from 1,617 KB to 288 KB.
- D15. Dependency `tqdm` (unused). D16. Declare `numpy` and `click` (imported, not declared).
- D17. Ship only `figlet.txt` and the configs (`package-data` and `MANIFEST.in`); the PNGs (1.3 MB)
  stay in the repo for the README.
- D18. Delete `isaura/assets/isaura.png` (referenced nowhere).
- D19. `configs/embedEtcd.yaml` and `configs/user.yaml` (approximate-search server configs, only in
  commented-out lines). The commented-out Milvus block in `docker-compose.yml` still names them; S9
  decides its fate.
- D20. Add `license` and project URLs to `pyproject.toml`.
- D21. `README.old.md`.

**Taken off the old list (no longer dead):** `IsauraReader._reorder` and `_reorder_batched` (every
ordered read uses them since C3); `IsauraReader._load_index` (approximate search, kept by S9);
`configure.LOCAL_DEFAULTS` (used since R2); `DuckDBMinio.close`, `threads` and the object cache (gone
with R7). Stat and Inspect parameters nobody changes from the default are read, so they are
simplification, not removal. **Later steps:** the NNS settings (S9), `IsauraChecker.register` (S6),
the dummy coordinates and tranche names (S11).

---

## 7. Performance (input for workstreams 3 and 4, measure first)

- **Every narrow read downloads a whole chunk to learn the column names**
  ([manage.py:595](../isaura/manage.py#L595)): read only the footer.
- **Every wide read re-downloads the full `index.sqlite`** (its cache is keyed on the input list):
  cache per reader.
- **`persist` re-reads the whole project history on every call** (ersilia calls it after every write):
  copy only molecules the destination does not have.
- **`push` re-uploads every object** and relays `index.sqlite` and the ~129 MB `access.json` raw:
  skip unchanged objects, merge metadata.
- **`pull` downloads molecules that are already local:** subtract local Bloom hits first.
- **Each write re-downloads and re-uploads the whole per-model `access.json`**, pretty-printed.
- **Each Bloom checkpoint re-uploads the full filter and `index.json`** (several GB per full ingest).
- **`write_batch_size` is given a byte size** (`PARQUET_DATA_PAGE_SIZE`, 1 MiB,
  [parquet.py:60](../isaura/parquet.py#L60)); pyarrow reads it as a number of values per page.
  Measured on synthetic data: larger files. Use `data_page_size` or the default, after a benchmark.
- **Narrow row groups of 500,000 rows** limit DuckDB to about 3 threads per chunk: benchmark against
  DuckDB's default (122,880).

### Workstream 3 (write path), agreed 23 December 2026

**WS3.1. Convert whole columns, not values.** *Done.* `build_typed_column` casts numpy number and
bool columns in one Arrow call, with the same safe cast (overflow, fractions in integer columns and
text in number columns still fail); text, mixed and nullable columns keep the per-value path. Used
by writes, copy and pull. Tests `test_ws3_*` check both paths give identical arrays or both fail.
Benchmark (one run each, same entries and chunks), ws2 → now: narrow full write 82.0 s → 60.0 s;
narrow full pull 106.5 s → 90.1 s; wide full write 439 s → 179 s; wide full pull 427 s → 158 s.
Memory unchanged (±5%). The full `ws3-write` benchmark agrees within 2%
([BENCHMARK.md](BENCHMARK.md)); small writes and push were not slowed (ws2 and ws3 run back to back).

**WS3.2. Reuse local copies of metadata files on writes.** *Parked* (23 December 2026). A cache
keyed by ETag cut small-write downloads by 95% (20 small writes: 6,045 → 300 MB) but not their time
(narrow 204 → 215 s, wide 211 → 218 s, one run each, within noise): the store is on the same machine,
so the three downloads cost 0.9 s of a 11–12 s write. About 7 s is uploading `access.json`,
`index.sqlite` and the Bloom filter (316 MB), and about 3 s is rewriting them. Bring it back in the
AWS migration, where writes go to S3 over the network (about 25 s and $0.03 of downloads per small
write at 100 Mbit/s), and measure it there. The real fix for small writes is uploading only each
write's own rows, a file-format change to decide separately.

**WS3.3. Why pulls use more memory.** *Open, revisit in workstream 4.* Narrow `pull_full` peak
memory (bisect on the bench, one run per commit): 1,478 MB at `ws1-done` → 1,671 MB at 7e53afa (C11:
pull keeps the names of the molecules it adds, to tag them for `persist`; a bug fix) → 1,874 MB at
7fe99c6 (S2/S3 writer core; cause not found). `merge_access_records` now takes molecule names plus
one access value instead of one dict per molecule (same file, byte for byte; tests
`test_ws3_access_file_*`), but the peak is earlier, while rows are buffered: 1,820 → 1,840 MB.
Putting back `gc.collect()` after each chunk gave 1,797 MB (−2%): not done.

**WS3.4. Bloom check per row stays.** *Decided: no change.* Checking 1.35 M molecules one by one
takes 3 s (about 4% of a narrow full write, under 1% of a wide one); pybloom_live has no batch check,
so a faster one means a new filter file format.

**WS3.5. One metadata upload per write call.** *Already true:* each write call uploads the Bloom
filter, `index.sqlite`, `access.json` and `catalog.json` once, plus Bloom checkpoints during long
writes. What remains is their size, not their count (WS3.2).

### Workstream 4 (read path), started 23 December 2026

**WS4.3. Reorder in Arrow, not pandas.** *Done.* A wide read of 1,000 molecules spent about 80%
of its 35 s converting pieces between pandas and Arrow (2,050 columns, 168 pieces, one conversion
per column each way), not decoding or downloading. Ordered reads now take Arrow pieces from the
stream, scatter them in Arrow (one sort per piece, then zero-copy slices) and convert to pandas once
per output bucket. Found rows stay in memory up to `WIDE_REORDER_BUFFER_MB` (1 GB); beyond that they
spill to closed files that each hold several neighbouring buckets (up to `WIDE_REORDER_GROUP_MB`,
256 MB). Two causes of the old full-read cost: an open Parquet writer keeps about 1.9 MB per row
group for 2,048 columns (44.8 GB for a full wide read), and each file costs 30–50 ms to write and
to read whatever its size (2,816 files). Buckets keep their size, so output batches and dtypes are
unchanged: compared with the old code on 300 random cases (in memory, partly and fully spilled,
grouped or not), values, blanks and dtypes are identical. Trial runs, ws3 → now (the narrow benchmark model has 200 columns, so it also reads through this path):

| Case | Narrow | Wide |
|---|---|---|
| `read_1k` | 2.0 → 1.8 s | 35.4 → 12.5 s; 2.5 → 0.77 GB |
| `read_10k` | 2.3 → 1.9 s | 41.0 → 14.0 s; 3.2 → 1.2 GB |
| `read_100k` | 7.2 → 4.3 s | 105 → 28.5 s; 7.1 → 4.2 GB |
| `read_full` | 87 → 44 s; 3.62 → 3.03 GB | 1,124 → 175 s; 44.8 → 3.4 GB |
| `read_full_csv` | 97 → 57 s; 3.49 → 2.96 GB | 1,222 → 248 s; 44.8 → 3.4 GB |

**WS4.1. Reads reuse local copies of unchanged small files.** *Done.* `bloom.pkl` (25 MB) and
`index.sqlite` (168 MB) are kept in `~/isaura/isaura-cache` (owner only, up to 2 GB, least recently
used go first; `ISAURA_CACHE_MAX_GB=0` turns it off) and reused while the stored file's ETag is
unchanged: one HEAD request per file instead of a download. Readers and the checker only; writes
are untouched (WS3.2 stays parked). `catalog.json` is not cached: a check costs as much as the
download. The copies list molecules, private ones too, and now stay on the reader's machine.
Benchmark (`read_1k` vs the new `read_1k_warm`, which reads once untimed first): narrow 586 → 393
MB downloaded; wide 435 → 242 MB; wide from the remote copy 422 → 242 MB (about $0.038 → $0.022 per
read at S3 prices). The narrow remote copy saves only the Bloom filter (627 vs 652 MB): its
production layout has no `index.sqlite` yet. Every benchmark case now starts with an empty cache,
so cold numbers stay comparable with earlier stages.

**WS4.2. The molecule-column probe reads a footer.** *Done.* Reads through DuckDB (models under 100
columns, fewer than 200,000 inputs) downloaded the first chunk file whole to learn whether its
molecule column is `input` or `smiles`. They now read that chunk's footer with range requests,
once per reader, shared with the column list used to pad blank rows. Test
`test_ws4_narrow_read_reads_footer_not_chunk` (fails on the old code). The benchmark does not show
it: both benchmark models have 100 columns or more, so they take the streaming path.

**WS4.4. Write CSV straight from Arrow.** *Done; mostly already true.* Since C14, `isaura read -o`
writes with `pyarrow.csv.write_csv`; each output batch's pandas → Arrow step costs about 7 s of a
full wide read. Formatting the text was the cost (0.31 s per 10,000 wide rows, one core), so
batches are now formatted on `ISAURA_CSV_WRITE_WORKERS` threads (up to 4) and written in order,
byte for byte the same (test `test_ws4_threaded_csv_is_byte_identical`). Extra time of
`read_full_csv` over `read_full`: narrow 13 → 2.4 s, wide 73 → 23 s.

**WS4.5. Fetch only the needed row groups.** *Needs a decision.* Stored wide chunks hold 4 row
groups of about 8,100 molecules (1.4 MB each). 1,000 random molecules touch 167 of 188 row groups,
so range requests would save about 11% of a small read's download. A small read downloads little
only if the file layout changes (much smaller row groups, or a different grouping); that is a
format decision, to weigh with workstream 5 and the AWS migration.

**WS4.6. An ordered read could fail on a blank text column.** *Done* (bug from before workstream 4).
Column types came from the first piece's found rows after a pandas conversion; a text column blank in
all of them was typed null, and later text failed the read. The type now comes from the stored file.
It affected ordered streamed reads: models with 100 columns or more at any size, others from 200,000
inputs. Tests `test_ws4_reorder_first_piece_with_blank_text_column` and
`test_streamed_read_when_the_first_chunk_has_only_blank_text` (both fail on the old code).

### Workstream 5 (metadata), agreed 24 December 2026

**WS5.1. One index for every model.** *Done.* Models under 100 columns now write `index.sqlite` (molecule,
chunk, row group), like the others, instead of `index.json` (molecule, placeholder `[1, 1]`). An older
model keeps working as it is; its next write, or a push or remove, indexes its chunks once (this
downloads them) and deletes `index.json`. `push` now merges the remote index with the local one instead
of overwriting it, and drops the old locations of any remote chunk it replaces.
Not done: using the index to speed up reads of these models (plan item 4.6). With 5 columns and 1.35 M
molecules the index is 85 MB (after WS5.3) and all the data 28.5 MB, so a read would download more, not less.

**WS5.2. No access tag per molecule.** *Done.* Isaura no longer writes the model-level `access.json`.
Before 2.3.0 each write chose its access level, so one project could mix both; since then the level
belongs to the project and every tag was a copy of it. `persist` now uses the project's level for every
stored molecule. If an older model-level file exists, its tags win and molecules it does not list use
the project's level; a file that cannot be read, or a tag other than public/private, stops `persist`
(P3). `remove` still takes molecules out of an older file, and now fails if it cannot, so a stale tag
never decides where a rewritten molecule goes. The project-level `access.json` is unchanged.

**WS5.3. `index.sqlite` stores each molecule name once.** *Done.* It held a table in write order plus a
unique index repeating every name. The table is now sorted by name (`WITHOUT ROWID`), so it is its own
index: 165 → 85 MB for 1,355,109 molecules. The queries and the format marker are unchanged; isaura
2.4.4 reads it and uses its locations (checked). A model's next write converts an older index.

Measured on 1,355,109 real molecules with synthetic values, old and new code side by side on local
MinIO servers (one run; bytes are exact, times are indicative):

| Case | 5 columns: before → WS5.1–2 → WS5.3 | 120 columns: before → WS5.1–2 → WS5.3 |
|---|---|---|
| Small write (1,000 molecules), moved each way | 210 → 190 → 110 MB | 300 → 190 → 110 MB |
| First read of 1,000 molecules, downloaded | 25 → 25 → 25 MB (without DuckDB's own reads) | 771 → 771 → 691 MB |

| Time (each arrow is one side-by-side run) | 5 columns | 120 columns |
|---|---|---|
| Small write, WS5.1–2 | 13.8–20.8 → 9.2–9.7 s | 11.7–21.7 → 9.0–11.3 s |
| Small write, WS5.3 | 7.6–9.4 → 6.0–8.7 s | 6.8–10.2 → 6.1–7.7 s |
| Full write, WS5.1–2 | 34.6 → 26.1 s | 72.4 → 63.4 s |
| Full write, WS5.3 | 28.6 → 28.6 s | 58.9 → 64.5 s |

**Mixed versions.** isaura 2.4.x can read models written by this version. It should not write to them:
it would record a wrong molecule count for narrow models and cannot `persist` a project without the
model-level file. Everyone who writes to a shared store should upgrade together.

---

## 8. Done

- **Push trusted a partial `index.sqlite`.** Fixed in 2.4.4 (PR #37).
- **`isaura read -o` failed on pyarrow 21.** Fixed on `perf/code-optimization` (commit 9927638).
