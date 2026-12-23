# Isaura AWS migration plan

*Audience: isaura developers and whoever manages Ersilia's AWS account. Status: draft for team review, December 2026.*

## Why

The isaura remote store is a MinIO server on an office machine (`splunk-server`), reachable only through Ersilia's Tailscale network. Its address has already changed once and is now hardcoded in [isaura/const.py](isaura/const.py). External users cannot reach it, and the store depends on one machine's disk, power and internet link.

This plan moves the remote store to **Amazon S3** and sets up **access control with API keys**, so the team and external users can read and write the store reliably.

## Scope

In scope:
- S3 buckets for the remote store, and moving the current data (under 1 TB) into them.
- Access control: who can read and write what, and how credentials are issued.
- The isaura client changes needed to talk to S3 and use the new credentials.

Out of scope:
- **No isaura installation on any AWS instance.** No EC2, no containers. Isaura keeps running only where users run it (laptops, ersilia, CI). This can be revisited later if maintenance from laptops is too slow (see "Consequences").
- Changes to the stored data format. Data is copied as it is.
- Code optimisation (see [ISAURA_OPTIMIZATION_PLAN.md](ISAURA_OPTIMIZATION_PLAN.md)).
- The precalculation pipeline. It gets its own IAM role later.

## Decisions taken

- Data today is under 1 TB. The on-disk format stays the same.
- The isaura on `splunk-server` is used for maintenance only. It is not replaced.
- External users sign in with an **Ersilia API key**, never with AWS keys.
- Four access levels that stack: `public-read` < `public-write`; `private-read` also reads public; `private-write` reads and writes both.
- Ersilia team members with AWS accounts get full read/write by default, through their own AWS login.
- Several team members write now; one pipeline will write later.
- Everything goes in **Ersilia's main AWS account**, paid from its budget, in **the region that account already uses** (to be read off the account in Step 0).
- External users with a write key write **straight into the public and private buckets**. Versioning, the write lock and access logs are the safeguards.
- Project staging areas are **team-only**.
- API keys **do not expire**; they stay valid until revoked.
- The old MinIO data is **deleted** after 30 days of read-only fallback.
- The AWS setup is defined in **Terraform in a new private repository**.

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
 isaura + AWS login ─────┼─▶ S3 directly (IAM Identity Center / IAM, group isaura-team)                │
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
| **IAM** | Four access-level roles, the broker's role, the CI role, groups for the team and admins. |
| **IAM Identity Center** (if Ersilia uses it) | Team sign-in (`aws sso login`). Otherwise IAM users with MFA. |
| **STS** | Temporary credentials (1 hour) for API-key users. |
| **API Gateway (HTTP API)** | The broker's public endpoint. |
| **Lambda** | The broker: checks keys, issues credentials, manages keys. |
| **DynamoDB** | The API key table. |
| **CloudWatch, AWS Budgets** | Alarms on errors and costs. |

## Buckets

| Bucket | Holds | Today on MinIO |
|---|---|---|
| `ersilia-isaura-public` | Final public precalculations | `isaura-public` |
| `ersilia-isaura-private` | Final private precalculations | `isaura-private` |
| `ersilia-isaura-projects` | Project staging areas, one prefix per project: `<project>/<model>/<version>/...` | one bucket per project (e.g. `ersilia-hiv`) |
| `ersilia-isaura-logs` | S3 access logs of the three buckets above | — |
| `ersilia-isaura-test` | CI and tests only | — |

- Names are proposals. S3 bucket names are global, so availability must be checked.
- **Projects become prefixes** instead of buckets. Global names, a bucket quota per account, and per-bucket permissions make one bucket per project impractical on AWS. Below the project prefix, the layout is unchanged.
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
| Ersilia team member | Own AWS login (`aws sso login` or IAM user with MFA) | Full access through the `isaura-team` group. No API key needed. |
| Team member outside their AWS setup (Colab, partner server) | Own API key, created with `isaura keys create --self` | `private-write` |
| Admin | Own AWS login, `isaura-admins` group | Full access, plus creating and revoking keys for others |
| CI (GitHub Actions) | GitHub OIDC, no stored keys | `ersilia-isaura-test` only |
| Precalculation pipeline (later) | Its own IAM role | Write access, defined when the pipeline is built |

### What each level can do

| Level | `ersilia-isaura-public` | `ersilia-isaura-private` | `ersilia-isaura-projects` |
|---|---|---|---|
| `public-read` | read | — | — |
| `public-write` | read, write, delete | — | — |
| `private-read` | read | read | — |
| `private-write` | read, write, delete | read, write, delete | — |
| `isaura-team` (AWS login) | read, write, delete | read, write, delete | read, write, delete; create and delete projects |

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
2. Otherwise, the standard AWS credential chain (`AWS_PROFILE`, `aws sso login`, environment variables) → S3 directly with the team member's own rights.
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

These ship in isaura **2.5.0**, together with the configuration clean-up of workstream 2 in [ISAURA_OPTIMIZATION_PLAN.md](ISAURA_OPTIMIZATION_PLAN.md). The `MINIO_*` settings keep working for the local store.

| Change | Where | Why |
|---|---|---|
| Configurable remote: AWS (no `endpoint_url`, real region, virtual-hosted URLs, TLS) or MinIO | `MinioStore`, `DuckDBMinio` in [isaura/storage.py](isaura/storage.py); [isaura/metadata.py](isaura/metadata.py) | Region `us-east-1` and path-style URLs are hardcoded today |
| Remove the hardcoded Tailscale IP and the old-IP patch | [isaura/const.py](isaura/const.py) | Production must not depend on a private address |
| Health check with `head_bucket` instead of `/minio/health/ready` | `MinioStore.ping` | The MinIO-only URL does not exist on S3, so every remote command would stop |
| Credential check without `list_buckets` | `MinioStore.credential_check` | Limited roles cannot list all buckets |
| `isaura info --remote` lists the known buckets and the project prefixes | [isaura/cli.py](isaura/cli.py) | Same reason |
| Projects as prefixes in `ersilia-isaura-projects`; `create` / `delete` act on a prefix; `access.json` at `<project>/access.json` | `ensure_bucket`, `require_bucket`, CLI `create`, `delete`, `persist` | No bucket creation on AWS by users |
| `push` no longer creates buckets | `IsauraPush` in [isaura/transfer.py](isaura/transfer.py) | Same reason |
| Credential provider: API key → broker, else AWS chain; refresh | new module | Access design above |
| Session token in boto3 and DuckDB | `MinioStore`, `DuckDBMinio` | Temporary credentials need it |
| Write lock per model/version: create `<base>/.lock` with a conditional PUT (`If-None-Match: *`), remove it when done; `isaura unlock` for stale locks | writer, push, remove, copy, move | Several people write at once; today the last upload silently wins |
| `isaura keys` commands | [isaura/cli.py](isaura/cli.py) | Key management |
| Clear error messages | CLI | See above |

## Steps

### Step 0 — Prepare (owner: to assign)

- In Ersilia's main AWS account, note the region in use and how team members sign in today (IAM Identity Center or IAM users). If IAM Identity Center is not set up, decide whether to set it up now (recommended: no long-lived keys for people) or use IAM users with MFA.
- Inventory the current store: for each bucket, model and version, the number of objects and total bytes. Use `isaura stats --remote` / `isaura inspect --remote` or `mc du` on the server.
- List current users of the remote store and of its shared keys.
- Check that the bucket names are free.
- **Done when:** decisions written down in this file; inventory saved (e.g. `docs/migration/inventory.csv`).

### Step 1 — Infrastructure as code

- Write all AWS resources in Terraform, in a new **private** repository (decided; name proposal: `ersilia-os/isaura-infra`), with state in S3 and native state locking. Nothing is clicked by hand in the console, so the setup can be reviewed and rebuilt.
- Resources: the five buckets and their settings; the four level roles; `isaura-team` and `isaura-admins` groups or permission sets; the broker (API Gateway, Lambda, DynamoDB, Lambda role); the CI role with GitHub OIDC; the budget and alarms.
- The broker Lambda code (Python) lives in the same repository, with unit tests.
- **Done when:** `terraform apply` creates everything in the chosen region; resources tagged `project=isaura`.

### Step 2 — Client changes

- Implement the changes in "Client changes needed" on a branch of isaura.
- Tests:
  - Unit tests with a mocked S3 (moto) for each level: allowed calls succeed, others fail with the right message.
  - Unit tests for the broker Lambda: valid, revoked, unknown key; credential refresh.
  - Integration tests against `ersilia-isaura-test` in CI, through the OIDC role.
  - The existing tests against local MinIO keep passing.
- **Done when:** isaura 2.5.0 release candidate passes all tests; reading and writing on `ersilia-isaura-test` works with an API key of each level and with an AWS login.

### Step 3 — Trial on AWS

- Copy one narrow and one wide model to the new buckets.
- Each team member configures their AWS login and runs `read`, `push`, `pull`, `catalog`, `inspect`, `stats`.
- Create one key per level and run the permission check matrix (see "Verification").
- Run `ersilia serve` with the isaura store on both models.
- **Done when:** all checks pass; problems fixed.

### Step 4 — Migrate the data

1. Announce a write freeze (proposal: 2 working days). Make the MinIO buckets read-only.
2. Create a temporary IAM role for the migration, allowed to write only to the three data buckets.
3. Merge small chunk files by hand in models that have many (e.g. eos59rr/v1, 1,241 chunks), updating `index.sqlite` locations and `catalog.json`; isaura has no command for this (DECISIONS S7).
4. On `splunk-server`, run `rclone` (a single binary; not isaura) with the MinIO buckets as source and S3 as target:
   - `isaura-public` → `ersilia-isaura-public`
   - `isaura-private` → `ersilia-isaura-private`
   - each project bucket `X` → `ersilia-isaura-projects/X/`
   Time depends on the office upload speed: about 22 hours for 1 TB at 100 Mbit/s, about 2.5 hours at 1 Gbit/s. `rclone sync` can be re-run and only copies what is missing.
5. Check:
   - `rclone check --size-only` per bucket: same objects, same sizes. (Checksums cannot be compared directly, because multipart uploads change ETags.)
   - Per model and version: entry counts in `catalog.json` match.
   - Per model and version: read 1,000 random molecules from MinIO and from S3 with isaura and compare all values. Add a small script for this, e.g. `scripts/verify_migration.py`.
   - Save a migration log with the result per model and version.
6. Delete the temporary migration role.
- **Done when:** every model and version passes all three checks.

### Step 5 — Switch

- Release isaura 2.5.0 with AWS as the default remote.
- Team members update their configuration (AWS login; remove `MINIO_CLOUD_*` keys).
- Create API keys for current external users; send each key privately, not by email in plain text if avoidable.
- Update the README, `docs/CONFIGURATION.md` and a page in the Ersilia Book ("Accessing Isaura").
- Lift the write freeze.
- **Done when:** nobody uses the MinIO remote; the first writes on S3 have gone through.

### Step 6 — Retire MinIO

- Keep `splunk-server` read-only for 30 days as a fallback.
- Then stop MinIO, remove the remote keys and **delete the old data** (decided): S3 with versioning is the single source of truth.

## Costs (approximate, to check on the AWS pricing pages)

| Item | Cost |
|---|---|
| S3 storage, under 1 TB | ~USD 23/month |
| Old versions (30 days) and logs | a few USD/month |
| S3 requests | ~USD 0.0004 per 1,000 reads; ~USD 0.005 per 1,000 writes |
| Data downloaded out of AWS | ~USD 0.09/GB after the first 100 GB/month |
| API Gateway, Lambda, DynamoDB | cents/month at this scale |
| Data uploaded into AWS (migration) | free |

The cost to watch is **data downloaded out of AWS**: every external read and every maintenance job run from a laptop. Budget alarms: one on the total (proposal: USD 50/month) and one on data transfer out.

## Monitoring and security

- Alarms (CloudWatch): broker Lambda errors and throttles; spikes in `401` responses.
- Budget alarms as above.
- S3 access logs kept for 1 year; usage per key can be counted from them when needed.
- No long-lived AWS keys for people (IAM Identity Center, or IAM users with MFA) or for CI (OIDC).
- The broker holds no secrets: keys are stored as hashes.
- API keys do not expire, so an admin reviews the key list every 6 months (`isaura keys list` shows `last_used_at`) and revokes keys that are unused or whose owner has left.

## Consequences of not running isaura on AWS

- **Maintenance runs from laptops.** `persist`, `copy`, `move`, `remove`, `stats`, `inspect` and clean-up of old versions download data to the laptop and upload it again. That is slower than on `splunk-server` today and costs data transfer out (~USD 0.09/GB). For a store under 1 TB and occasional maintenance this is acceptable.
- Mitigation in the code: when a whole file moves unchanged (copy, move, version clean-up), use S3 server-side `CopyObject` and `DeleteObject`, so no data goes through the laptop.
- If maintenance becomes too slow or costly, revisit: a short-lived machine in the same region, or scheduled AWS Batch jobs.

## Verification

Permission matrix, run in Step 3 and after any IAM change:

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
- Migration checks pass for every model and version (Step 4).
- `ersilia serve` with the isaura store returns precalculated values from S3.

## Open questions

- How do team members sign in to Ersilia's AWS account today (IAM Identity Center or IAM users)? Checked in Step 0.
- Owners for each step.
