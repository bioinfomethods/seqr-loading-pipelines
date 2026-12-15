#!/usr/bin/env bash
# Multi-node stress test of the shard cache on the shared filesystem.
#
#   hpc/cache_stress.sh <empty-test-dir-on-/misc> [duration-seconds]
#
# Submits 6 writers and 3 readers (arrays, so they spread over whichever nodes SLURM picks),
# one compactor, and a verify job that runs when they have all finished. Writers build shards
# in /scratch and publish them to <test-dir> by copy + rename, as the pipeline will.
# Extra sbatch options: export SBATCH_EXTRA="--partition=x --account=y"
# Result: <test-dir>/stress/verify.json (and the verify job's log).
set -euo pipefail
ROOT=${1:?usage: cache_stress.sh <empty-test-dir-on-/misc> [duration-seconds]}
DUR=${2:-600}
: "${SEQR_INGEST:?export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest}"
if [ -e "$ROOT/cache" ]; then
    echo "$ROOT/cache exists: use an empty directory for each run"; exit 2
fi
mkdir -p "$ROOT/logs"
LIMIT=$(( DUR / 60 + 15 ))
COMMON="${SBATCH_EXTRA:-} --parsable --ntasks=1 --cpus-per-task=1 --mem=2G --time=${LIMIT}"  # minutes
# Grace before deleting compacted shards: must exceed NFS directory caching (acdirmax, 60 s by
# default) and the longest read. 180 s is the pipeline default.
GRACE=${GRACE:-180}

# shellcheck disable=SC2086
W=$(sbatch $COMMON --array=0-5 --job-name=seqr-ingest-stress-w --output="$ROOT/logs/writer-%a.log" \
    --wrap "$SEQR_INGEST cache-stress writer --root $ROOT --id \$SLURM_ARRAY_TASK_ID --duration $DUR \
            --interval 3 --rows 2000 --local-tmp /scratch/$USER/seqr-ingest-stress/\$SLURM_JOB_ID; \
            rm -rf /scratch/$USER/seqr-ingest-stress/\$SLURM_JOB_ID")
# shellcheck disable=SC2086
R=$(sbatch $COMMON --array=0-2 --job-name=seqr-ingest-stress-r --output="$ROOT/logs/reader-%a.log" \
    --wrap "$SEQR_INGEST cache-stress reader --root $ROOT --id \$SLURM_ARRAY_TASK_ID --duration $DUR --interval 2")
# shellcheck disable=SC2086
C=$(sbatch $COMMON --job-name=seqr-ingest-stress-c --output="$ROOT/logs/compactor.log" \
    --wrap "$SEQR_INGEST cache-stress compactor --root $ROOT --duration $DUR --interval 15 --grace $GRACE --min-shards 8")
# shellcheck disable=SC2086
V=$(sbatch $COMMON --job-name=seqr-ingest-stress-v --output="$ROOT/logs/verify.log" \
    --dependency=afterany:$W:$R:$C \
    --wrap "$SEQR_INGEST cache-stress verify --root $ROOT")

echo "writers=$W readers=$R compactor=$C verify=$V"
echo "Roles start when SLURM schedules them; they overlap only if they start within ${DUR}s of each other."
echo "When job $V has finished:"
echo "  python3 -m json.tool $ROOT/stress/verify.json | head -60"
