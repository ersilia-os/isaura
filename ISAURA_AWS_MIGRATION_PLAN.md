# Isaura AWS migration plan

*Audience: isaura developers and whoever manages Ersilia's AWS account. Status: draft for team review, updated 24 December 2026.*

## Why

The isaura remote store is a MinIO server on an office machine (`splunk-server`), reachable only through Ersilia's Tailscale network. Its address has already changed once. External users cannot reach it, and the store depends on one machine's disk, power and internet link.

This plan copies the remote store to **Amazon S3**, in a file layout that is cheaper to read, and sets up **access control with API keys**, so the team and external users can read and write the store reliably.

## Scope

In scope:
- S3 buckets for the remote store.
- A new file layout for the stored data, chosen by measuring on S3 (Step 3).
- Copying the current data (322 GB) into the buckets, rewritten in that layout. The old server keeps its data.
- Access control: who can read and write what, and how credentials are issued.
- The isaura client changes needed to talk to S3 and use the new credentials.

Out of scope:
- **No isaura installation on any AWS instance.** No EC2, no containers. Isaura keeps running only where users run it (laptops, ersilia, CI). This can be revisited later if maintenance from laptops is too slow (see "Consequences").
- Deleting or changing anything on the old server.
- Further code optimisation. It stops at workstream 5 of [ISAURA_OPTIMIZATION_PLAN.md](ISAURA_OPTIMIZATION_PLAN.md); that branch, `perf/code-optimization`, is the starting point for this work.
- The precalculation pipeline. It gets its own IAM role later.

## Decisions taken

- The file layout changes **before** the full copy, so every file is rewritten only once.
- The data is **copied, not moved**. The old server keeps its data after the release.
- The old server stays writable until the **final release**, and becomes read-only that day. Until then, regular checks find what changed on it since the copy (Step 4).
- Until the release, data goes one way only: old server → AWS. Trial writes go to `ersilia-isaura-test`, never to the public or private bucket.
- Only `isaura-public` has data to copy (listing of 24 December 2026, see "What is stored today").
- The isaura on `splunk-server` is used for maintenance only. It is not replaced.
- External users sign in with an **Ersilia API key**, never with AWS keys.
- Four access levels that stack: `public-read` < `public-write`; `private-read` also reads public; `private-write` reads and writes both.
- Ersilia team members with AWS accounts get full read/write by default, through their own AWS login.
- Several team members write now; one pipeline will write later.
- Everything goes in **Ersilia's main AWS account**, paid from its budget, in **`eu-central-1`** (Frankfurt), where most of Ersilia's buckets already are.
- Team members sign in with the **IAM users they already have**, set up on their laptops. IAM Identity Center is not needed. **All of Ersilia's IAM users with S3 rights can use the store**, including the private bucket; no new group is needed (24 December 2026: every user except `splunk-bot`).
- Marina owns every step, including the regular checks.
- The old server keeps running after the release until Marina decides to remove it.
- External users with a write key write **straight into the public and private buckets**. Versioning, the write lock and access logs are the safeguards.
- Project staging areas are **team-only**.
- API keys **do not expire**; they stay valid until revoked.
- The AWS setup is defined in **Terraform in a new private repository**.

## What is stored today

Read-only listing of the old server, 24 December 2026:

| Bucket | Objects | Size | Model versions |
|---|---|---|---|
| `isaura-public` | 15,473 | 321.8 GB | 219 (210 models) |
| `isaura-private` | 0 | 0 | 0 |
| `dtype-staging` (leftover) | 0 | 0 | 0 |

- There are no project buckets on the server.
- The store is still in use: the newest object is from 19 December 2026.
- 46 of the 219 model versions have an `index.sqlite`. The new layout needs one for every model.
- Five model versions have 1,241 small chunk files each: eos1vms, eos24ci, eos2fy6, eos59rr and eos82v1 (all v1).

## How isaura talks to the store (today and after)

There is no isaura server. Every `--remote` command (`read`, `push`, `pull`, `catalog`, `inspect`, `stats`) is the **local** isaura talking S3 directly to the remote store: boto3 for files, DuckDB for Parquet queries. MinIO speaks the S3 protocol, so S3 can replace it directly. What changes is the address, the region, the credentials, and a few calls that only work with full admin rights (see "Client changes").

## Architecture

```
                         ┌───────────────────────── AWS account (one region) ─────────────────────────┐
                         │                                                                             │
 External user           │   API Gateway (HTTP API)        Lambda: isaura-broker        DynamoDB       │
 isaura + API key ──(1)──┼─▶ POST /v1/credentials ───────▶ check key ──────────────▶ isaura-api-keys   │
                         │                                   │                                         │
                         │                                   │ STS AssumeRole (role for key's level)   │
 isaura ◀───────(2)──────┼── temporary AWS credentials ◀─────┘                                         │
 temporary credentials   │   (1 hour)                                                                  │
                         │                                                                             │
 isaura ────────(3)──────┼─▶ S3   ersilia-isaura-public     ersilia-isaura-private                     │
                         │        ersilia-isaura-projects   ersilia-isaura-logs                        │
 Team member             │                                                                             │
 isaura + AWS login ─────┼─▶ S3 directly (own IAM user, existing S3 rights)                            │
                         │                                                                             │
 Admin / team member     │                                                                             │
 isaura keys ... ────────┼─▶ API Gateway /v1/keys (signed with own AWS login) ─▶ Lambda ─▶ DynamoDB    │
                         │                                                                             │
 GitHub Actions (CI) ────┼─▶ OIDC role isaura-ci ─▶ S3 ersilia-isaura-test                            │
                         │                                                                             │
                         │   Budgets · CloudWatch alarms · S3 access logs                              │
                         └─────────────────────────────────────────────────────────────────────────────┘
```

**Two kinds of credentials** (external users only):

| | API key (`isk_...`) | Temporary AWS credentials |
|---|---|---|
| What it is | The user's long-term identity with Ersilia | Short-lived AWS access, issued by the broker in exchange for the API key |
| Who handles it | The user: set once in `ISAURA_API_KEY` | isaura only, automatically; the user never sees them |
| Valid for | Until revoked (no expiry) | 1 hour; isaura asks for new ones before they run out |
| Gives access to S3? | No: S3 does not accept it | Yes, at the key's level |
| Why | Easy for users; Ersilia can revoke it at any time | S3 only accepts AWS credentials; if they leak, they stop working within the hour |

Why "temporary": the only way to give someone AWS access **without creating an AWS user for them** is AWS STS, and STS credentials always expire. Because the broker runs in Lambda (itself using a role), AWS caps them at **1 hour** ("role chaining" limit). Isaura renews them automatically, so users do not notice.

Data never passes through API Gateway or Lambda. They only hand out credentials. Isaura reads and writes S3 directly, as it does with MinIO today.

### AWS services

| Service | Used for |
|---|---|
| **S3** | All isaura data, plus access logs. |
| **IAM** | The team's existing users and groups, four access-level roles, the broker's role, the CI role. |
| **STS** | Temporary credentials (1 hour) for API-key users. |
| **API Gateway (HTTP API)** | The broker's public endpoint. |
| **Lambda** | The broker: checks keys, issues credentials, manages keys. |
| **DynamoDB** | The API key table. |
| **CloudWatch, AWS Budgets** | Alarms on errors and costs. |

## Buckets

| Bucket | Holds | Today on MinIO |
|---|---|---|
| `ersilia-isaura-public` | Final public precalculations | `isaura-public` |
| `ersilia-isaura-private` | Final private precalculations | `isaura-private` (empty) |
| `ersilia-isaura-projects` | Project staging areas, one prefix per project: `<project>/<model>/<version>/...` | one bucket per project (none on the server today) |
| `ersilia-isaura-logs` | S3 access logs of the three buckets above | — |
| `ersilia-isaura-test` | CI and tests only | — |

- Names are proposals. S3 bucket names are global, so availability must be checked.
- **Projects become prefixes** instead of buckets. Global names, a bucket quota per account, and per-bucket permissions make one bucket per project impractical on AWS. Below the project prefix, paths are the same as in the other buckets.
- Settings for every bucket:
  - Block Public Access on; ACLs off (Object Ownership: bucket owner enforced).
  - Default encryption SSE-S3.
  - Bucket policy denies requests without TLS (`aws:SecureTransport = false`).
  - **Versioning on**, so an overwrite or delete can be undone.
  - Lifecycle: old versions expire after 30 days; unfinished multipart uploads are removed after 7 days. Logs expire after 1 year.
  - Access logs go to `ersilia-isaura-logs`.

## Access and credentials

### Who gets access, and how

| Who | Signs in with | Gets |
|---|---|---|
| External user | Ersilia API key | Temporary credentials (1 hour) for their level |
| Ersilia team member | Own IAM user, already set up on their laptop | Full access through the S3 rights they already have. No API key needed. |
| Team member outside their AWS setup (Colab, partner server) | Own API key, created with `isaura keys create --self` | `private-write` |
| Admin | Own AWS login, existing `Admin` group | Full access, plus creating and revoking keys for others |
| CI (GitHub Actions) | GitHub OIDC, no stored keys | `ersilia-isaura-test` only |
| Precalculation pipeline (later) | Its own IAM role | Write access, defined when the pipeline is built |

### What each level can do

| Level | `ersilia-isaura-public` | `ersilia-isaura-private` | `ersilia-isaura-projects` |
|---|---|---|---|
| `public-read` | read | — | — |
| `public-write` | read, write, delete | — | — |
| `private-read` | read | read | — |
| `private-write` | read, write, delete | read, write, delete | — |
| Ersilia IAM user (AWS login) | read, write, delete | read, write, delete | read, write, delete; create and delete projects |

- "Read" = `s3:GetObject`, `s3:ListBucket`. "Write" = `s3:PutObject`. "Delete" = `s3:DeleteObject` (needed by `isaura remove`, writes that replace files, and the write lock).
- Versioning means a bad write or delete by any key can be undone for 30 days.
- Projects are **team-only** (decided). API-key users never get access to `ersilia-isaura-projects`.

Example: the `isaura-public-read` role.

```json
{
  "Version": "2012-10-17",
  "Statement": [
    { "Effect": "Allow", "Action": "s3:ListBucket",
      "Resource": "arn:aws:s3:::ersilia-isaura-public" },
    { "Effect": "Allow", "Action": "s3:GetObject",
      "Resource": "arn:aws:s3:::ersilia-isaura-public/*" }
  ]
}
```

Its trust policy lets only the broker's Lambda role assume it, and requires the key ID as source identity:

```json
{
  "Version": "2012-10-17",
  "Statement": [{
    "Effect": "Allow",
    "Principal": { "AWS": "arn:aws:iam::<account-id>:role/isaura-broker-lambda" },
    "Action": ["sts:AssumeRole", "sts:SetSourceIdentity", "sts:TagSession"]
  }]
}
```

### API keys

**Format:** `isk_<key-id>_<secret>`. `<key-id>` is a short random ID; `<secret>` is 32 random bytes. The full key is shown **once**, at creation.

**Stored in DynamoDB** (`isaura-api-keys`, partition key `key_id`):

| Field | Meaning |
|---|---|
| `key_id` | Public part of the key |
| `secret_hash` | SHA-256 of the secret. The key itself is never stored. |
| `level` | `public-read`, `public-write`, `private-read` or `private-write` |
| `owner_name`, `owner_email`, `organisation` | Who the key is for |
| `created_by` | AWS identity of the admin or team member who created it |
| `created_at` | When the key was created. Keys do not expire (decided); they stay valid until revoked. |
| `revoked_at` | Set when revoked |
| `last_used_at` | Updated on every credential request |
| `note` | Free text (project, agreement) |

Point-in-time recovery and deletion protection are on.

**Getting credentials** (`POST /v1/credentials`, header `Authorization: Bearer isk_...`):
1. The Lambda splits the key, reads the item by `key_id`, and compares the secret hash in constant time.
2. It refuses revoked or unknown keys with `401`, without saying which.
3. It calls STS `AssumeRole` on the role for the key's level, with a 1-hour duration, `key_id` as `RoleSessionName` and `SourceIdentity`.
4. It returns the temporary credentials, their expiry, the region and bucket names.
5. It updates `last_used_at`.

API Gateway throttles the route (proposal: 10 requests/second, burst 20). The S3 access logs and CloudTrail show the `key_id` on every request, so usage can be traced to a key.

**Managing keys** (`/v1/keys`, protected by AWS IAM signatures, not by API keys):

| Route | Who | Does |
|---|---|---|
| `POST /v1/keys` | admins: any level and owner; team: only `--self`, level `private-write`, owner = themselves | Creates a key; returns it once |
| `GET /v1/keys` | admins: all; team: their own | Lists keys, never secrets |
| `DELETE /v1/keys/{key_id}` | admins: any; team: their own | Revokes a key |

The Lambda takes the caller's identity from the signed request, which the caller cannot fake, and records it in `created_by`.

**Revoking access.** Revoking a key stops new credentials at once. Credentials already issued stay valid until they expire, at most 1 hour later. In an emergency, "revoke active sessions" on the level's IAM role cuts all current sessions of that level at once.

### In the isaura client

Credential order for the remote store:
1. `ISAURA_API_KEY` is set (environment, or `~/.isaura/config` written by `isaura configure --api-key`, file mode 600) → ask the broker.
2. Otherwise, the standard AWS credential chain (`AWS_PROFILE`, `~/.aws/credentials`, environment variables) → S3 directly with the team member's own rights. The profile must be configurable in isaura, because a laptop can have several AWS accounts and the default one may not be Ersilia's. The region comes from isaura's settings (`eu-central-1`), not from the profile, whose default region can differ.
3. The local store keeps its MinIO settings, unchanged.

Rules:
- Temporary credentials are kept in memory and cached in `~/.isaura/` (file mode 600) until 5 minutes before they expire, then refreshed automatically. Long jobs (writes or pushes of more than 1 hour) must refresh mid-job: boto3 through refreshable credentials, DuckDB by re-creating its S3 secret with the new session token.
- The API key is never printed or logged.
- Clear errors:
  - `401` → "Your API key is invalid or revoked. Ask an Ersilia admin for a new one."
  - S3 `AccessDenied` → "Your key allows `public-read`; this command needs `public-write`."
- New commands: `isaura keys create | list | revoke`, which sign their requests with the user's AWS login.
- `ersilia` uses the same `ISAURA_API_KEY` through isaura; no change in ersilia beyond documentation.

## Client changes needed (isaura)

These ship in the single final release, together with the code optimisation. Its number follows the rule in [ISAURA_OPTIMIZATION_PLAN.md](ISAURA_OPTIMIZATION_PLAN.md): 3.0.0 if the public API changes, otherwise the next 2.x. The "Step" column says when each change is built. The `MINIO_*` settings keep working for the local store.

| Change | Where | Why | Step |
|---|---|---|---|
| Configurable remote: AWS (no `endpoint_url`, real region, virtual-hosted URLs, TLS) or MinIO | `MinioStore`, `DuckDBMinio` in [isaura/storage.py](isaura/storage.py); [isaura/metadata.py](isaura/metadata.py) | Region `us-east-1` and path-style URLs are hardcoded today | 2 |
| Health check with `head_bucket` instead of `/minio/health/ready` | `MinioStore.ping` | The MinIO-only URL does not exist on S3, so every remote command would stop | 2 |
| Credential check without `list_buckets` | `MinioStore.credential_check` | Limited roles cannot list all buckets | 2 |
| `isaura info --remote` lists the known buckets and the project prefixes | [isaura/cli.py](isaura/cli.py) | Same reason | 2 |
| Projects as prefixes in `ersilia-isaura-projects`; `create` / `delete` act on a prefix; `access.json` at `<project>/access.json` | `ensure_bucket`, `require_bucket`, CLI `create`, `delete`, `persist` | No bucket creation on AWS by users | 5 |
| `push` no longer creates buckets | `IsauraPush` in [isaura/transfer.py](isaura/transfer.py) | Same reason | 2 |
| Credential provider: API key → broker, else AWS chain; refresh | new module | Access design above | 2 (AWS login), 5 (API keys) |
| Session token in boto3 and DuckDB | `MinioStore`, `DuckDBMinio` | Temporary credentials need it | 2 |
| Write lock per model/version: create `<base>/.lock` with a conditional PUT (`If-None-Match: *`), remove it when done; `isaura unlock` for stale locks | writer, push, remove, copy, move | Several people write at once; today the last upload silently wins | 5 |
| `isaura keys` commands | [isaura/cli.py](isaura/cli.py) | Key management | 5 |
| Write the new file layout, and keep reading the old one (users' local stores have it) | [isaura/write.py](isaura/write.py), [isaura/read.py](isaura/read.py) | Otherwise new data would go back to the old layout | 3 |
| Clear error messages | CLI | See above | 5 |

Already done: no built-in address for the remote store (it is set with `isaura configure --remote`).

## Steps

| Step | What | Result |
|---|---|---|
| 0 | Prepare | Workstream 5 committed, Terraform installed, users listed |
| 1 | Create the buckets | Public, private and test buckets, team access only |
| 2 | Connect isaura to S3 | The branch reads and writes S3 with an AWS login |
| 3 | Choose and build the file layout | isaura writes the layout that measured best on S3 |
| 4 | Copy the data | All of `isaura-public` on S3, checked, and kept up to date |
| 5 | Access for external users | API keys, broker, write lock |
| 6 | Test everything | All checks in "Verification" pass |
| 7 | Release and freeze the old server | One release, AWS as the remote store |

Isaura is connected to S3 (Step 2) before the layout is chosen (Step 3), because the best layout depends on how S3 behaves: smaller blocks mean less data to download but more requests.

### Step 0 — Prepare

Done (24 December 2026):
- Region: `eu-central-1`. Sign-in: existing IAM users. Owner: Marina.
- The five bucket names in "Buckets" are free.
- Marina's IAM user has administrator rights in Ersilia's account, enough to create everything in this plan.

To do:
- Commit workstream 5 of the optimisation plan (tag `ws5-done`).
- Install Terraform.
- List the current users of the remote store and of its shared keys.
- Turn on MFA for the IAM users with administrator rights (recommended; none has it on 24 December 2026).
- **Done when:** the four items above are done.

### Step 1 — Create the buckets

- Write the AWS resources in Terraform from the start, in a new **private** repository (decided; name proposal: `ersilia-os/isaura-infra`), with state in S3 and native state locking. Nothing is clicked by hand in the console, so the setup can be reviewed and rebuilt.
- Create now: `ersilia-isaura-public`, `ersilia-isaura-private`, `ersilia-isaura-test` and `ersilia-isaura-logs` with the settings in "Buckets"; the budget and its alarms. The files are in `~/ersilia/isaura-infra` until the repository exists.
- Set the region (`eu-central-1`) and Ersilia's AWS profile explicitly in Terraform, so nothing is created in another account or region by mistake.
- Team access only. External access comes in Step 5; `ersilia-isaura-projects` too, since there are no projects to copy.
- **Done when:** `terraform apply` creates everything, tagged `project=isaura`; a team member can read and write the test bucket, and nobody can without an AWS login.

### Step 2 — Connect isaura to S3

- Build the changes marked 2 in "Client changes needed", on the optimisation branch.
- Copy one narrow and one wide model as they are to `ersilia-isaura-test`. Run `read`, `push`, `pull`, `catalog`, `inspect` and `stats` against it.
- Run the benchmark's remote cases against S3 to get the starting numbers for Step 3: time, data downloaded, requests and cost.
- Measure small writes again with local copies of the metadata files reused (DECISIONS WS3.2, parked until now).
- **Done when:** every command works on S3 with an AWS login; the tests against local MinIO still pass; the starting numbers are saved.

### Step 3 — Choose and build the file layout

**The problem.** In the wide benchmark model, molecules are stored in blocks (Parquet row groups) of about 8,100. A block is the smallest piece that can be fetched. Reading 1,000 random molecules touches 167 of 188 blocks, so it downloads almost the whole model, at about $0.04 (wide) or $0.06 (narrow) per read. Better code cannot fix this; only a different layout can (DECISIONS WS4.5).

**What to compare**, on the two models in `ersilia-isaura-test`:

| Choice | Options to measure | Trade-off |
|---|---|---|
| Molecules per block | today's, and several smaller sizes | Smaller blocks: less data per read, but more requests, larger files and a slower full read |
| Order of molecules | as written, or grouped | Grouping helps only if people ask for similar molecules together; random requests gain nothing |
| File size | today's chunk size, or larger files | Fewer files mean fewer requests, but make rewriting a file costlier |
| Compression | today's setting, and stronger ones | Smaller files, slower writes |

Rough estimate, to be checked: with blocks of 1,000 molecules, 1,000 random molecules would still touch about half of the blocks. The gain may therefore be modest, and "keep today's layout" is a possible outcome.

**Measure** for each option: reads of 1,000, 10,000 and all molecules, a full write, small writes, `pull`, stored size, and AWS cost per operation.

**Then:**
- Choose one layout, with the numbers, and record it in [docs/DECISIONS.md](docs/DECISIONS.md).
- Make isaura write it by default. It must keep reading the old layout, because users' local stores have it.
- **Done when:** the layout is agreed; isaura writes it; tests read both layouts; the full benchmark shows no unexpected slowdown.

### Step 4 — Copy the data

**Convert, do not mirror.** A migration script reads each model version from the old server and writes it to `ersilia-isaura-public` in the new layout, with its index, Bloom filter and catalog. It runs on `splunk-server`, next to the data, and only reads from the old store.

**Fixed on the way.** The server's data stays as it is:
- Duplicate rows are dropped (known in 6 models).
- Numbers stored as text become numbers, under the rules already used in `fix_dtypes.py`.
- Small chunk files are merged. This replaces the merge by hand planned in DECISIONS S7.
- Catalogs are written again from the actual rows; eos8aa5/v3 and eos8bpb/v1 had wrong ones on 30 November 2026.
- Superseded versions and archived models are left out. The list is reviewed before the copy.

**Order:**
1. Save an inventory of the server: every object with its size, date and ETag, per model version.
2. Create a temporary IAM role for the migration, allowed to write only to `ersilia-isaura-public`.
3. Try 4 or 5 models: one narrow, one wide, one with 1,241 chunks, one with duplicate rows, one with numbers stored as text. Fix the script until all checks pass.
4. Copy everything. The script can be stopped and started again, and skips what is already done. Uploading 322 GB takes about 7 hours at 100 Mbit/s or 45 minutes at 1 Gbit/s, plus the time to rewrite the files (measured in the trial).

**Checks per model version.** File sizes and checksums cannot be compared, because the files are different:
- The set of molecules is the same on both sides, and each molecule appears once.
- The columns and their order are the same; only the agreed types differ.
- The values of 1,000 random molecules, read with isaura from both stores, are equal. For the trial models, all values are compared.
- The result of every check goes into a migration log.

**Regular checks until the release.** The server stays writable, so the copy slowly gets out of date:
- Once a week (proposal), Marina takes a new inventory and compares it with the one saved at copy time. This shows new, changed and removed model versions. It only lists files, so it is quick.
- Copy new and changed versions again, with the same checks. Removed versions are reported, not deleted from S3 automatically.
- Add one line per check to the migration log.

- **Done when:** every model version passes all checks, and the last regular check shows no difference.

### Step 5 — Access for external users

- Add to Terraform: the four level roles, the broker (API Gateway, Lambda, DynamoDB, Lambda role), `ersilia-isaura-projects`, the CI role with GitHub OIDC, and the broker alarms. The broker code (Python) lives in the same repository, with unit tests.
- Build the changes marked 5 in "Client changes needed": API keys, projects as prefixes, the write lock, error messages.
- Tests:
  - Unit tests with a mocked S3 (moto) for each level: allowed calls succeed, others fail with the right message.
  - Unit tests for the broker Lambda: valid, revoked, unknown key; credential refresh.
  - Integration tests against `ersilia-isaura-test` in CI, through the OIDC role.
- **Done when:** a key of each level can do exactly what "What each level can do" says.

### Step 6 — Test everything

- Run every check in "Verification", including the permission matrix.
- Each team member uses the release candidate with their own AWS login for normal work, writing only to the test bucket and projects.
- Run `ersilia serve` with the isaura store on one narrow and one wide model.
- Run the full benchmark one last time, for the final report.
- **Done when:** all checks pass; problems fixed.

### Step 7 — Release and freeze the old server

On the release day, in this order:
1. Announce it to the users listed in Step 0.
2. Make the old server **read-only** (remove write rights from its keys).
3. Run the regular check one last time and copy what changed. Freezing first means nothing can be missed.
4. Release isaura with AWS as the remote store.
5. Team members update their configuration (AWS login; remove `MINIO_CLOUD_*` keys). Create API keys for current external users; send each key privately, not by email in plain text if avoidable.
6. Update the README, `docs/CONFIGURATION.md`, the changelog and a page in the Ersilia Book ("Accessing Isaura").

- After that day, AWS is the only store that receives new data. The old server keeps its data, read-only, as a backup, until Marina decides to remove it. Older isaura versions can still read from it but no longer write.
- Delete the temporary migration role.
- **Done when:** the last check shows no difference; the first writes on S3 have gone through.

## Costs (approximate, to check on the AWS pricing pages)

| Item | Cost |
|---|---|
| S3 storage, 322 GB (before the new layout) | ~USD 7/month |
| Old versions (30 days) and logs | a few USD/month |
| S3 requests | ~USD 0.0004 per 1,000 reads; ~USD 0.005 per 1,000 writes |
| Data downloaded out of AWS | ~USD 0.09/GB after the first 100 GB/month |
| API Gateway, Lambda, DynamoDB | cents/month at this scale |
| Data uploaded into AWS (migration) | free, apart from the write requests |

The cost to watch is **data downloaded out of AWS**: every external read and every maintenance job run from a laptop. Budget alarms: one on the total (proposal: USD 50/month) and one on data transfer out.

## Monitoring and security

- Alarms (CloudWatch): broker Lambda errors and throttles; spikes in `401` responses.
- Budget alarms as above.
- S3 access logs kept for 1 year; usage per key can be counted from them when needed.
- Team members use long-lived IAM keys stored on their laptops (existing setup). When someone leaves or loses a laptop, their keys are deactivated the same day. CI has no stored keys (OIDC).
- The broker holds no secrets: keys are stored as hashes.
- API keys do not expire, so an admin reviews the key list every 6 months (`isaura keys list` shows `last_used_at`) and revokes keys that are unused or whose owner has left.

## Consequences of not running isaura on AWS

- **Maintenance runs from laptops.** `persist`, `copy`, `move`, `remove`, `stats`, `inspect` and clean-up of old versions download data to the laptop and upload it again. That is slower than on `splunk-server` today and costs data transfer out (~USD 0.09/GB). For a store of this size and occasional maintenance this is acceptable.
- Mitigation in the code: when a whole file moves unchanged (copy, move, version clean-up), use S3 server-side `CopyObject` and `DeleteObject`, so no data goes through the laptop.
- If maintenance becomes too slow or costly, revisit: a short-lived machine in the same region, or scheduled AWS Batch jobs.

## Verification

Permission matrix, run in Step 6 and after any IAM change:

| Action | `public-read` | `public-write` | `private-read` | `private-write` | team login | no key |
|---|---|---|---|---|---|---|
| Read public | ✓ | ✓ | ✓ | ✓ | ✓ | ✗ |
| Write public | ✗ | ✓ | ✗ | ✓ | ✓ | ✗ |
| Read private | ✗ | ✗ | ✓ | ✓ | ✓ | ✗ |
| Write private | ✗ | ✗ | ✗ | ✓ | ✓ | ✗ |
| Projects | ✗ | ✗ | ✗ | ✗ | ✓ | ✗ |
| Create keys for others | ✗ | ✗ | ✗ | ✗ | admins only | ✗ |

Also:
- A revoked key gets `401`; its credentials stop working within 1 hour.
- A write job longer than 1 hour refreshes its credentials and completes.
- Two writers on the same model: the second is refused with a clear message; no data lost.
- Migration checks pass for every model and version, and the last regular check shows no difference (Step 4).
- `ersilia serve` with the isaura store returns precalculated values from S3.

## Open questions

- File layout: chosen in Step 3 from the measurements.
- How often to run the regular check on the old server (proposal: weekly)?
