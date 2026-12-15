# Phase 0: checking the plan's assumptions on MCRI infrastructure

This milestone runs the Hail-free pipeline's phase 0 tools against the real HPC, NFS, S3 and
ClickHouse. Each step tests assumptions the plan
(`plans/HAILLESS_PIPELINE_IMPLEMENTATION.md` in the seqr repository) depends on. A failure here
is cheap. The same failure found in phase 4 or 6 would not be.

**Nothing here writes to ClickHouse.** The `seqr-ingest ch` commands open every session with
`readonly=2`, so ClickHouse refuses any insert, create or drop. Writes go only to the test
directories you give, to `/scratch/$USER`, and to small SLURM test jobs.

Allow about half a day of hands-on time. The profiling array and the stress test run unattended.

| Step | Tests | Plan section |
|---|---|---|
| 1. Environment | `/scratch` is node-local and writable. `/misc` is NFS, with a working rename. Apptainer and Bpipe are present. S3 is reachable through the bastion. SLURM `--dependency=singleton` keeps jobs single-instance. | Scratch and NFS; Bpipe pipelines |
| 2. Cache stress | The lock-free shard cache stays correct with writers, readers and a compactor on different nodes over NFS, and how long a shard takes to become visible on other nodes | Cache store |
| 3. ClickHouse | The tunnel works from the tools. ClickHouse refuses a duplicate `query_id`, which the K2 guard needs. What the server does when the tunnel drops. The **baseline export** before any wipe. | Loader changes (K2); Baseline |
| 4. Run directories | Every loaded family has a Hail run directory in S3. Current runs match the pinned parquet schemas. Runs carry all their variants, which the per-family diff needs. | Run contract; Baseline |
| 5. VCF profiling | Which caller patterns exist across the backlog, and whether inputs really are split, sorted and normalised | Many callers |

## 0. Install

The code is in `seqr-loading-pipelines/seqr_ingest/` and is not committed yet. Get it onto HPC
by committing it to a branch of the fork and pulling it there, or by copying the directory
across. Then, on a login node:

```bash
export P0=/misc/bioinf-ops/seqr-loading-clickhouse-nohail/phase0      # all phase 0 outputs
seqr_ingest/hpc/install.sh /misc/bioinf-ops/seqr-loading-clickhouse-nohail/seqr-ingest
export SEQR_INGEST=/misc/bioinf-ops/seqr-loading-clickhouse-nohail/seqr-ingest/venv/bin/seqr-ingest
mkdir -p "$P0"
```

The installer uses `uv` if it is on `PATH`, because uv can fetch Python 3.11 itself. Otherwise it
needs `python3` 3.10 or newer (`PYTHON=/path/to/python3.11`). HPC cannot reach S3 directly. Every S3 command here goes through the bastion with
`hpc/s3_via_bastion.sh`, which runs the aws CLI there and streams files across SSH as tar. That
is the same pattern as the current load step. Set the same connection details it uses:

```bash
export BASTION=<user>@<bastion host>
export SSH_KEY=<private key>                 # if not the default
export SSH_OPTS="<any other ssh options the load step passes>"
export REMOTE_TMP=<staging dir on the bastion> # default /tmp; needs room for the largest run
S3=seqr_ingest/hpc/s3_via_bastion.sh
```

If compute nodes need a partition or
account, set `export SBATCH_EXTRA="--partition=... --account=..."` for steps 1, 2 and 5.

## 1. Environment check (login node, about 5 minutes)

```bash
seqr_ingest/hpc/env_check.sh "$P0" \
    --vep-cache <the VEP cache directory the Hail pipeline uses> \
    --s3-runs s3://mcri-seqr-dev-seqr-data/imports/GRCh38/SNV_INDEL/runs/
```

It submits two 30-second SLURM jobs with the same name and `--dependency=singleton`, and waits for
them. Results: `$P0/env_check/<host>.txt`.

**Expect PASS for** `scratch_writable`, `rename_same_fs`, `scratch_separate_fs`, `apptainer` and
`slurm_singleton`.

- **If `slurm_singleton` fails,** the load queue and the compactor need another single-instance
  mechanism, such as a fixed host with cron.
- **Record the NFS options it prints** (`vers`, `actimeo`, `acdirmax`, `lookupcache`). They set
  how long a new shard can stay invisible to other nodes.
- **`vep_cache_read` is a rough proxy only.** It shows the size of a node-local copy, and the cost
  of first reads from NFS.

## 2. Cache stress test across nodes (about 10 minutes unattended)

```bash
seqr_ingest/hpc/cache_stress.sh "$P0/stress-1" 600
# when the verify job has finished:
python3 -m json.tool "$P0/stress-1/stress/verify.json" | head -70
```

This runs 6 writers and 3 readers (SLURM arrays) and 1 compactor for 10 minutes. Writers build
shards in `/scratch` and publish them to `/misc` by copy and rename, as the pipeline will.

**Expect:**
- `"passed": true`;
- `distinct_hosts` of 3 or more (if lower, run it again when the cluster is busier, or add
  `--exclude` to `SBATCH_EXTRA` to force spreading);
- `compactions` of at least 1;
- `reader_lost_rows` and `missing_rows` both 0.

**Record `visibility_lag_s.cross_host`** (p50, p95, max). It measures NFS directory caching
between nodes, and assumes node clocks are synced.

- **A non-zero `reader_lost_rows`** means a reader on another node listed the directory from a
  stale cache after compaction deleted shards. Rerun with `GRACE=600` to see whether a longer
  grace period fixes it.
- **Any other failure** means the cache protocol needs changing before phase 3.

## 3. ClickHouse, through the tunnel

Open the SSH tunnel through the bastion exactly as the current load step does. Then set the
loader's own variables:

```bash
export CLICKHOUSE_SERVICE_HOSTNAME=localhost CLICKHOUSE_SERVICE_PORT=<local tunnel port>
export CLICKHOUSE_WRITER_USER=<as for the loader> CLICKHOUSE_WRITER_PASSWORD=<as for the loader>
export CLICKHOUSE_DATABASE=seqr        # or whatever the loader uses
```

### 3a. Connectivity and the `query_id` guard (seconds)

```bash
$SEQR_INGEST ch check
```

**Expect `"passed": true`.** All the GRCh38/SNV_INDEL tables should be present, and
`query_id_guard.second_query_error` should start with `code 216`, meaning ClickHouse refused a
second query with a running query's ID. K2's retry guard depends on that.

### 3b. Baseline export: do this before anything is wiped (minutes)

```bash
$SEQR_INGEST ch baseline-export "$P0/baseline"
```

**Keep `$P0/baseline` until phase 6 is done.** Phase 6 compares the reloaded database against
it. It writes:

| File | Contents |
|---|---|
| `loaded_families.parquet` | Every (project, family, sample type) currently loaded |
| `gt_stats_by_variant.parquet` | Cohort counts per variant, by `variantId` |
| `schema.json`, `ddl/*.sql` | `DESCRIBE` and `CREATE` for every table, with dictionary passwords redacted. Pins the real contract. |
| `manifest.json` | Server version and grants, dictionary sizes (including `gt_stats_dict` memory), key consistency checks, project assays (LRS) |

**Look at `manifest.json` → `findings` and `key_checks`:**

- `keys_mapping_several_variantIds` must be 0. If not, current data already has the key fault
  that earlier wipes could cause.
- `entries_keys_without_key_lookup` and `gt_stats_keys_without_key_lookup` should be 0.
- `project_assays` should list the LRS projects.

### 3c. Tunnel-drop experiment (about 10 minutes, recommended)

This answers what ClickHouse does with a running statement when the tunnel dies. If it keeps
running, the K2 wait-before-retry guard is essential rather than a precaution. You need two
tunnels, on two local ports: A for the test, B to look at the server. Find tunnel A's ssh process
with `pgrep -af 'ssh.*-L'`.

1. **A clean drop.** Through tunnel A, run `$SEQR_INGEST ch hold-query --seconds 180`. Once it
   prints its `query_id`, `kill -9` tunnel A's ssh process. Then, through tunnel B, run
   `$SEQR_INGEST ch find-query <query_id>` straight away, and again after 3 minutes.
2. **A silent drop,** where the client goes quiet without closing, as when a node or network
   path dies. Reopen tunnel A and run `hold-query` again. This time `kill -STOP` tunnel A's ssh
   process and leave it stopped. Run `find-query` through tunnel B after 30 s and again after
   3 minutes. Finally `kill -9` the stopped process.

**What to look for:** `running_now`, and the final `query_log` entry. `QueryFinish` means the
server carried on. `ExceptionWhileProcessing` means it cancelled the query. Case 2 is the one
that matters. A server that keeps running there confirms the hazard the plan guards against.

The session is read-only, so this uses a long `SELECT`. Phase 4 repeats the test with a real
`INSERT … SELECT` against a dev database.

## 4. Run directories from S3

```bash
# The loader's layout is <CLICKHOUSE_DATA_DIR>/GRCh38/SNV_INDEL/runs/<run_id>/. The dev bucket is
# the only one so far and stands in for prod. Use the runs/ prefix, not imports/ itself: imports/
# also holds stray copies of runs, and a metadata.json directly under the pulled directory would
# make runs-index treat the whole tree as one run.
S3_RUNS=s3://mcri-seqr-dev-seqr-data/imports/GRCh38/SNV_INDEL/runs/
# metadata and markers only: small, even for every run
$S3 pull "$S3_RUNS" "$P0/runs-meta/" --exclude '*' \
    --include '*/metadata.json' --include '*/_SUCCESS' --include '*/_CLICKHOUSE_LOAD_SUCCESS'

$SEQR_INGEST runs-index "$P0/runs-meta" --out "$P0/runs_index.parquet" \
    --loaded-families "$P0/baseline/loaded_families.parquet" \
    --baseline-out "$P0/baseline_runs.parquet" --suggest 3 --json "$P0/runs_index.json"
```

**Expect `no_run: 0`:** every loaded family should have a run directory with
`_CLICKHOUSE_LOAD_SUCCESS`.

- **`matched_without_load_marker`** means the run exists but its marker was not synced or never
  written.
- **`several_loaded_runs`** counts families loaded more than once. The latest such run is the
  baseline.

Next, download the suggested runs in full (`suggest` lines: 3 per sample type). Add one or two
runs from LRS projects by hand, and if any family was loaded twice, both of its runs:

```bash
for r in <run ids>; do $S3 pull "$S3_RUNS/$r/" "$P0/runs/$r/"; done   # one at a time: each is staged on the bastion
$SEQR_INGEST inspect-run "$P0"/runs/* --json "$P0/inspect.json"
$SEQR_INGEST diff-runs "$P0/runs/<a run>" "$P0/runs/<the same run>"      # smoke test: IDENTICAL
$SEQR_INGEST diff-runs "$P0/runs/<family X, older>" "$P0/runs/<family X, newer>"   # if one exists
```

**Expect from `inspect-run`:**

- **`*_schema_pinned` PASS.** A `*_schema_differs` warning means current runs differ from the
  January run the schemas were pinned from. That is fine, but they must be re-pinned before
  phase 1. Send the message.
- **`entries_covered` PASS.** An `entries_orphans` warning means the run predates exporting every
  callset variant, so it cannot be diffed on its own. That is expected for runs before commit
  `72c10893`.
- No `fail` findings.

Diffing two Hail runs of one family shows whether Hail output is stable between runs. Any
difference there would also show up in the phase 6 comparison, so it is better to know it now.

## 5. VCF profiling across the backlog

Make `$P0/vcfs.txt` with one VCF path per line: every per-family VCF the reload will use (WES,
WGS and LRS). The `callsets` column of `runs_index.parquet` covers the ones loaded so far.

First, a quick look at one of each kind, on a login node:

```bash
$SEQR_INGEST profile-vcf --max-records 200000 --out-dir "$P0/profiles-quick" <a WES VCF> <a WGS VCF> <an LRS VCF>
$SEQR_INGEST profile-summary "$P0/profiles-quick"
```

Then all of them, as an array. Each task takes every 50th line; a WGS trio takes minutes:

```bash
sbatch ${SBATCH_EXTRA:-} --array=0-49 seqr_ingest/hpc/profile_vcfs.sbatch "$P0/vcfs.txt" "$P0/profiles"
# when done:
$SEQR_INGEST profile-summary "$P0/profiles" --json "$P0/profile_summary.json" --markdown "$P0/profile_summary.md"
```

**`profile_summary.md`** lists the pattern groups: caller, haploid chrX/Y, multi-allelic rows, AD
missing, phasing, partial calls and header problems. Phase 0 picks golden fixtures from it: at
least one VCF per group. Its findings table counts the VCFs that break input assumptions:

- `fail`: `unsorted`, `sv_caller`, `gt_allele_out_of_range`;
- `warn`: `multiallelic`, `star_allele`, `symbolic_allele`, `duplicate_variant`, header type
  mismatches, missing AD.

Profiles include sample names and example positions. Add `PROFILE_ARGS=--anonymise` before
`sbatch` (or `--anonymise` to `profile-vcf`) to replace sample names and drop the examples.

## What to send back

Copy these into the seqr project folder (for example `phase0-results/`, which the development VM
can read), or paste them:

- `env_check/<host>.txt`
- `stress-1/stress/verify.json`
- the output of `ch check`, `baseline/manifest.json`, `baseline/schema.json` and `baseline/ddl/`
- the `find-query` outputs from step 3c, labelled clean or silent and with their times
- `runs_index.json`, `inspect.json`, and the output of any `diff-runs`
- `profile_summary.md` and `profile_summary.json`

Keep these on HPC: `loaded_families.parquet`, `gt_stats_by_variant.parquet`, run parquet, VCFs,
and non-anonymised profiles. `manifest.json` and `inspect.json` contain project and family IDs
and sample IDs from run metadata, but no genotypes.

## Pass criteria for the milestone

| Result | Decides |
|---|---|
| `slurm_singleton` PASS | The load queue and compactor use SLURM singleton (plan as written) |
| Stress `passed`, with at least 3 hosts | The cache protocol holds on `/misc` NFS. The cross-host lag sets the cache's visibility expectations. |
| `query_id_guard.passed` | The K2 retry guard works as designed |
| Silent-drop result | Whether the guard is essential (server keeps running) or a precaution (server cancels) |
| Baseline exported, `key_checks` clean | Phase 6 has its comparison point, and current keys are consistent |
| `runs-index` `no_run: 0` | Every loaded family has a per-family parity baseline in S3 |
| `inspect-run` schemas pinned (or the drift reported) | Phase 1 writes the right parquet |
| `profile_summary.md` | The golden fixture list, and any input assumptions that do not hold |

## Developing and testing locally

```bash
cd seqr_ingest
uv venv && uv pip install -e '.[test]'
.venv/bin/python -m pytest                        # ClickHouse tests are skipped
SEQR_INGEST_TEST_CLICKHOUSE=localhost:9000 .venv/bin/python -m pytest   # with a server
```

The ClickHouse tests create and drop a throwaway database. A plain `clickhouse server`, run
without any config in an empty directory, is enough.
