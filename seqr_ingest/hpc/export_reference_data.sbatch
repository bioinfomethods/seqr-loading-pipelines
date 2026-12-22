#!/bin/bash
# One-off export of the Hail pipeline's GRCh38 SNV/indel reference datasets to parquet
# (export_reference_data.py), run in the pipeline's own container with the same mounts as the
# loading pipeline's launch script, so it reads exactly the tables a run joins.
#
# One dataset per array task (the nine a GRCh38 SNV/indel run joins, in --list order):
#
#   sbatch --array=0-8 hpc/export_reference_data.sbatch
#   sbatch --array=3 hpc/export_reference_data.sbatch          # just one (index in DATASETS)
#
# A dataset already exported (its manifest.json exists) is skipped, so rerunning the whole array
# after a failure redoes only what is missing. Check the list first, from a compute node:
#
#   MODE=list bash hpc/export_reference_data.sbatch
#
# Set these as in the loading pipeline's launch script (or export them before sbatch):
#   SEQR_ROOT, RUNTIME_ROOT, REF_DATA_ROOT, HAIL_TMP
#   EXPORT_ROOT  where the export goes (default $RUNTIME_ROOT/reference-export/GRCh38)
#   OUTER_SIF    the pipeline image (default $SEQR_ROOT/seqr-loading-nested-apptainer.sif)
#
#SBATCH --job-name=seqr-ref-export
#SBATCH --account=vlabm
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=seqr-ref-export-%A_%a.log
set -euo pipefail

DATASETS=(dbnsfp eigen exac gnomad_exomes gnomad_genomes gnomad_non_coding_constraint screen splice_ai topmed)

: "${SEQR_ROOT:?set SEQR_ROOT}" "${RUNTIME_ROOT:?set RUNTIME_ROOT}" "${REF_DATA_ROOT:?set REF_DATA_ROOT}"
OUTER_SIF=${OUTER_SIF:-$SEQR_ROOT/seqr-loading-nested-apptainer.sif}
EXPORT_ROOT=${EXPORT_ROOT:-$RUNTIME_ROOT/reference-export/GRCh38}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# sbatch runs a copy of this script, so look for export_reference_data.py where sbatch was run.
for d in "$HERE" "${SLURM_SUBMIT_DIR:-.}" "${SLURM_SUBMIT_DIR:-.}/hpc" "${SLURM_SUBMIT_DIR:-.}/seqr_ingest/hpc"; do
    if [ -f "$d/export_reference_data.py" ]; then HERE=$(cd "$d" && pwd); break; fi
done
[ -f "$HERE/export_reference_data.py" ] || { echo "cannot find export_reference_data.py: run sbatch from the directory holding it" >&2; exit 1; }

# Spark scratch: node-local if there is one, else HAIL_TMP.
SCRATCH=${HAIL_TMP:-/scratch/$USER}/seqr-ref-export-${SLURM_JOB_ID:-$$}-${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$SCRATCH" "$EXPORT_ROOT"
trap 'rm -rf "$SCRATCH"' EXIT

ARGS=(--list)
if [ "${MODE:-export}" != list ]; then
    i=${SLURM_ARRAY_TASK_ID:?run as an array job (sbatch --array=0-8), or MODE=list}
    ARGS=(--out /export --dataset "${DATASETS[$i]}" --driver-memory "${DRIVER_MEMORY:-48g}" --tmp-dir /tmp)
    echo "exporting ${DATASETS[$i]} to $EXPORT_ROOT on $(hostname)" >&2
fi

apptainer run \
    -B "$REF_DATA_ROOT/seqr-reference-data:/var/seqr/seqr-reference-data" \
    -B "$SEQR_ROOT/seqr-loading-pipelines/v03_pipeline:/v03_pipeline" \
    -B "$HERE:/seqr_ingest_hpc" \
    -B "$EXPORT_ROOT:/export" \
    -B "$SCRATCH:/tmp" \
    --pwd "$RUNTIME_ROOT" \
    -B "$RUNTIME_ROOT" \
    --cleanenv \
    --env PYTHONPATH=/ \
    --env SPARK_LOCAL_DIRS=/tmp \
    "$OUTER_SIF" \
    uv run python /seqr_ingest_hpc/export_reference_data.py "${ARGS[@]}" \
    2> >(grep -v 'Hail: WARN: struct' >&2)
