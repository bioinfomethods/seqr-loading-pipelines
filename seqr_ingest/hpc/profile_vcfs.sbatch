#!/usr/bin/env bash
# Profile backlog VCFs as a SLURM array: task i profiles lines i, i+N, i+2N ... of the list.
#
#   sbatch --array=0-49 hpc/profile_vcfs.sbatch <vcf-list.txt> <out-dir> [max-records]
#
# Needs SEQR_INGEST in the environment (sbatch passes it on by default). max-records 0 (the
# default) reads each whole VCF: a WGS trio takes minutes. Re-running skips nothing, it simply
# overwrites the profiles.
#SBATCH --job-name=seqr-ingest-profile
#SBATCH --account=vlabm
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=08:00:00
#SBATCH --output=seqr-ingest-profile-%A_%a.log
set -euo pipefail
LIST=${1:?usage: profile_vcfs.sbatch <vcf-list> <out-dir> [max-records]}
OUT=${2:?usage: profile_vcfs.sbatch <vcf-list> <out-dir> [max-records]}
MAX=${3:-0}
: "${SEQR_INGEST:?export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest}"
"$SEQR_INGEST" profile-vcf --list "$LIST" \
    --task-index "${SLURM_ARRAY_TASK_ID:-0}" --task-count "${SLURM_ARRAY_TASK_COUNT:-1}" \
    --out-dir "$OUT" --max-records "$MAX" ${PROFILE_ARGS:-}
