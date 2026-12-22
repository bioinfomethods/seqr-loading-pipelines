#!/bin/bash
# Compact the reference export (export_reference_data.sbatch) for row-group lookups: each variant
# dataset is rewritten sorted, one file per chromosome, in row groups of ~1 MiB compressed
# (seqr-ingest refjoin-compact); the interval datasets are copied. One dataset per array task:
#
#   sbatch --array=0-8 hpc/compact_reference_data.sbatch
#   sbatch --array=7 hpc/compact_reference_data.sbatch          # just splice_ai (index in DATASETS)
#
# A dataset already compacted (its manifest.json exists in OUT_ROOT) is skipped, and a dataset
# interrupted part way keeps the chromosomes it finished, so rerunning the array resumes.
#
# Set (or export before sbatch):
#   SEQR_INGEST   the seqr-ingest command (<install-dir>/venv/bin/seqr-ingest)
#   RUNTIME_ROOT  as in the loading pipeline's launch script
#   EXPORT_ROOT   the export (default $RUNTIME_ROOT/reference-export/GRCh38)
#   OUT_ROOT      where the compacted copy goes (default $RUNTIME_ROOT/reference-compact/GRCh38)
#   SORT_TMP      DuckDB's spill directory for the sort (default /scratch/$USER/...: node-local)
#
#SBATCH --job-name=seqr-ref-compact
#SBATCH --account=vlabm
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=seqr-ref-compact-%A_%a.log
set -euo pipefail

DATASETS=(dbnsfp eigen exac gnomad_exomes gnomad_genomes gnomad_non_coding_constraint screen splice_ai topmed)

: "${SEQR_INGEST:?export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest}" "${RUNTIME_ROOT:?set RUNTIME_ROOT}"
EXPORT_ROOT=${EXPORT_ROOT:-$RUNTIME_ROOT/reference-export/GRCh38}
OUT_ROOT=${OUT_ROOT:-$RUNTIME_ROOT/reference-compact/GRCh38}
i=${SLURM_ARRAY_TASK_ID:?run as an array job (sbatch --array=0-8)}
SORT_TMP=${SORT_TMP:-/scratch/$USER}/seqr-ref-compact-${SLURM_JOB_ID:-$$}-$i
mkdir -p "$SORT_TMP" "$OUT_ROOT"
trap 'rm -rf "$SORT_TMP"' EXIT

echo "compacting ${DATASETS[$i]} from $EXPORT_ROOT to $OUT_ROOT on $(hostname)" >&2
"$SEQR_INGEST" refjoin-compact --ref "$EXPORT_ROOT" --out "$OUT_ROOT" --dataset "${DATASETS[$i]}" \
    --threads "${SLURM_CPUS_PER_TASK:-16}" --memory-limit "${MEMORY_LIMIT:-48GB}" --temp-dir "$SORT_TMP"
