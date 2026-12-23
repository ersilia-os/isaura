# Configuration

isaura reads its settings from two places, in this order (the first one found wins):

1. 💻 your shell environment (`export ISAURA_...`), for CI or a one-off change;
2. 🧾 the file `~/.isaura/.env`, written by `isaura configure`.

Anything not set uses the built-in default. Importing isaura only reads settings: it never
creates or changes files, and it does not modify the process environment.

Every setting is named `ISAURA_<NAME>`. A value that cannot be read (for example
`ISAURA_PUSH_WORKERS=lots`) stops isaura with a message naming the setting.

> 🔁 **Renamed settings (isaura 2.5).** Settings used to have names without the `ISAURA_` prefix
> (`MINIO_ENDPOINT`, `PUSH_WORKERS`, ...), and `STORE_DIRECTORY` is now `ISAURA_TEMP_DIR`. Until the
> next release the old names still work:
> - in `~/.isaura/.env` they are read silently; `isaura configure` writes the new names, plus the old
>   ones under a comment so an older isaura sharing the file keeps working;
> - in the shell they work with a warning that names the new setting. The generic old names
>   `BATCH`, `TIMEOUT`, `FLUSH_EVERY` and `STORE_DIRECTORY` are no longer read from the
>   shell, since other programs use them too.

---

## 🚀 Local store

The defaults match `isaura engine --start`, so a local-only setup needs no configuration.

```bash
ISAURA_MINIO_ENDPOINT=http://127.0.0.1:9000
ISAURA_MINIO_LOCAL_AK=minioadmin123
ISAURA_MINIO_LOCAL_SK=minioadmin1234
ISAURA_DEFAULT_BUCKET_NAME=isaura-public
ISAURA_DEFAULT_PRIVATE_BUCKET_NAME=isaura-private
```

## ☁️ Remote store

Run `isaura configure --remote`. It asks for the remote address and keys and saves them to
`~/.isaura/.env` (readable by you only). There is no built-in remote address: without one, remote
commands stop and say to run `isaura configure --remote`.

```bash
ISAURA_MINIO_ENDPOINT_CLOUD=<remote address>
ISAURA_MINIO_CLOUD_AK=<access key>        # isaura-public
ISAURA_MINIO_CLOUD_SK=<secret key>
ISAURA_MINIO_PRIV_CLOUD_AK=<access key>   # isaura-private
ISAURA_MINIO_PRIV_CLOUD_SK=<secret key>
```

Each remote bucket uses its own key pair: `isaura-private` the private pair, every other bucket
the public pair. A missing pair is an error; isaura never sends the local keys to the remote store.

> 🔒 Keep credentials out of git.

---

## 🧾 Settings

### 🧭 Stores and credentials

| Setting                              | Default                 | What it does                                   |
| ------------------------------------ | ----------------------- | ---------------------------------------------- |
| `ISAURA_MINIO_ENDPOINT`              | `http://127.0.0.1:9000` | Address of the local store.                    |
| `ISAURA_MINIO_LOCAL_AK` / `_SK`      | `minioadmin123` / `minioadmin1234` | Local store keys.                   |
| `ISAURA_MINIO_ENDPOINT_CLOUD`        | none                    | Address of the remote store.                   |
| `ISAURA_MINIO_CLOUD_AK` / `_SK`      | none                    | Remote keys for public buckets.                |
| `ISAURA_MINIO_PRIV_CLOUD_AK` / `_SK` | none                    | Remote keys for `isaura-private`.              |
| `ISAURA_DEFAULT_BUCKET_NAME`         | `isaura-public`         | Local public bucket.                           |
| `ISAURA_DEFAULT_PRIVATE_BUCKET_NAME` | `isaura-private`        | Local private bucket.                          |
| `ISAURA_TEMP_DIR`                    | `~/isaura/isaura-temp`  | Temporary files (created on first use).        |
| `ISAURA_CACHE_DIR`                   | `~/isaura/isaura-cache` | Local copies of `bloom.pkl` and `index.sqlite` that reads reuse while the stored file is unchanged (owner-only folder; it lists molecules, private ones too). |
| `ISAURA_CACHE_MAX_GB`                | `2`                     | Size limit of that folder; least recently used copies go first. `0` turns the cache off. |

### ⚡ Performance

| Setting                         | Default | What it does                                                    |
| ------------------------------- | ------: | --------------------------------------------------------------- |
| `ISAURA_PUSH_WORKERS`           |     `4` | Files `push` uploads in parallel; lower it if throttled.        |
| `ISAURA_CHECKPOINT_EVERY`       | `50000` | Molecules between Bloom filter checkpoints during a write.      |
| `ISAURA_MAX_ROWS_PER_FILE`      | `10000` | Rows per chunk file for wide models when size calibration fails. |
| `ISAURA_MINIO_MAX_CONCURRENCY`  |    `10` | Parallel parts per upload or download.                          |
| `ISAURA_CSV_WRITE_WORKERS`     | up to `4` | Threads that format CSV batches for `isaura read -o`.         |

The `ISAURA_STREAM_*`, `ISAURA_WIDE_*`, `ISAURA_PARQUET_*` and `ISAURA_MINIO_MULTIPART_*` settings
tune reads and writes further; see `isaura/const.py` for each one and its default.

### 🔒 Fixed values

These decide how data is stored, so changing them would make existing data unreadable. They can no
longer be set:

| Value                       | Fixed at                                  |
| --------------------------- | ----------------------------------------- |
| Bloom filter file           | `bloom.pkl`                               |
| Wide-model threshold        | 100 output columns                        |
| Column types file in models | `model/framework/columns/run_columns.csv` |
| Accepted input headers      | `input`, else `smiles`                    |

---

## 🧷 Notes

* 🔎 Approximate (ANN) search is off unless `ISAURA_NNS_ENDPOINT` is set to a running NNS service; it is
  available in the Python API only, not the CLI. When it is off, pull and copy send nothing anywhere, and
  reading with `approximate=True` stops with an error. The old name `NNS_ENDPOINT` is ignored, because
  `isaura configure` used to write it into every settings file by default.
