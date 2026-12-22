#!/bin/bash
# Annotate one VCF into a run directory on one node: `seqr-ingest annotate` (split, variant cache,
# VEP, transform, reference join, liftover, assemble), with VEP run by vep_seqr_ingest.sh.
#
#   hpc/annotate_vcf.sh <vcf> <run-id> <WES|WGS> <project_guid>=<pedigree.tsv> [more projects]
#   sbatch hpc/annotate_vcf.sh ...                 (same arguments, as a job)
#
# Writes <INGEST_ROOT>/runs/<run-id>/ (new_variants/new_transcripts/new_entries parquet,
# metadata.json, READY) and adds what it computed to <INGEST_ROOT>/cache/. Running a second VCF
# with overlapping variants reuses them. Compare with the Hail pipeline's run for the same VCF:
#
#   $SEQR_INGEST diff-runs <hail-run-dir> <INGEST_ROOT>/runs/<run-id>
#
# Environment:
#   SEQR_INGEST     the seqr-ingest command (<install-dir>/venv/bin/seqr-ingest)       required
#   SEQR_VEP_SIF    the VEP image built from Dockerfile.vep_GRCh38 (with LOFTEE)       required
#   SEQR_VEP_CACHE  VEP data (default /hpc/genomes/seqr/vep-data/GRCh38)
#   SEQR_VEP_CONFIG the pipeline's VEP config, for its JSON schema
#                   (default $SEQR_VEP_CACHE/vep-GRCh38.json)
#   RUNTIME_ROOT    default /misc/bioinf-ops/seqr-clickhouse-ingest
#   INGEST_ROOT     runs/ and cache/ go here (default $RUNTIME_ROOT/seqr-ingest)
#   REF_ROOT        reference data (default $RUNTIME_ROOT/reference-compact/GRCh38)
#   WORK            working directory, node-local (default /scratch/$USER/seqr-ingest-<job>)
#   ASSAY           'LRS' for long-read runs (they load as WGS), else empty
#   ANNOTATE_ARGS   extra arguments for seqr-ingest annotate (e.g. --vep-chunk-size 5000)
#
#SBATCH --job-name=seqr-ingest-annotate
#SBATCH --account=vlabm
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=seqr-ingest-annotate-%j.log
set -euo pipefail

USAGE='usage: annotate_vcf.sh <vcf> <run-id> <WES|WGS> <project_guid>=<pedigree.tsv> [...]'
VCF=${1:?$USAGE}
RUN_ID=${2:?$USAGE}
SAMPLE_TYPE=${3:?$USAGE}
shift 3
[ $# -ge 1 ] || { echo "$USAGE" >&2; exit 1; }

: "${SEQR_INGEST:?export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest}"
: "${SEQR_VEP_SIF:?export SEQR_VEP_SIF=<the VEP image built from Dockerfile.vep_GRCh38>}"
export SEQR_VEP_SIF
export SEQR_VEP_CACHE=${SEQR_VEP_CACHE:-/hpc/genomes/seqr/vep-data/GRCh38}
SEQR_VEP_CONFIG=${SEQR_VEP_CONFIG:-$SEQR_VEP_CACHE/vep-GRCh38.json}
RUNTIME_ROOT=${RUNTIME_ROOT:-/misc/bioinf-ops/seqr-clickhouse-ingest}
INGEST_ROOT=${INGEST_ROOT:-$RUNTIME_ROOT/seqr-ingest}
REF_ROOT=${REF_ROOT:-$RUNTIME_ROOT/reference-compact/GRCh38}
WORK=${WORK:-/scratch/$USER/seqr-ingest-${SLURM_JOB_ID:-$$}}
PY=$(dirname "$SEQR_INGEST")/python

# sbatch runs a copy of this script: find the wrapper beside the original.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
for d in "$HERE" "${SLURM_SUBMIT_DIR:-.}" "${SLURM_SUBMIT_DIR:-.}/hpc" "${SLURM_SUBMIT_DIR:-.}/seqr_ingest/hpc"; do
    if [ -f "$d/vep_seqr_ingest.sh" ]; then HERE=$(cd "$d" && pwd); break; fi
done
WRAPPER=$HERE/vep_seqr_ingest.sh
[ -f "$WRAPPER" ] || { echo "cannot find vep_seqr_ingest.sh: run from the directory holding it" >&2; exit 1; }

mkdir -p "$WORK" "$INGEST_ROOT"
trap 'rm -rf "$WORK"' EXIT

# The pipeline's config with its command replaced by the wrapper (which sets PERL5LIB and the
# mounts itself): the JSON schema, which the transform needs, stays the pipeline's.
"$PY" - "$SEQR_VEP_CONFIG" "$WRAPPER" "$WORK/vep-config.json" <<'EOF'
import json, sys
src, wrapper, out = sys.argv[1:]
c = json.load(open(src))
c['command'] = ['bash', wrapper]
c['env'] = {}
json.dump(c, open(out, 'w'), indent=1)
EOF

PROJECTS=()
for p in "$@"; do PROJECTS+=(--project "$p"); done

echo "annotating $VCF as $RUN_ID on $(hostname); VEP image $SEQR_VEP_SIF" >&2
"$SEQR_INGEST" annotate --vcf "$VCF" "${PROJECTS[@]}" --sample-type "$SAMPLE_TYPE" --assay "${ASSAY:-}" \
    --run-id "$RUN_ID" --runs "$INGEST_ROOT/runs" --cache "$INGEST_ROOT/cache" --ref "$REF_ROOT" \
    --vep-config "$WORK/vep-config.json" --vep-file "$SEQR_VEP_SIF" --vep-file "$WRAPPER" --vep-dir "$SEQR_VEP_CACHE" \
    --work "$WORK" --json "$INGEST_ROOT/runs/$RUN_ID.report.json" ${ANNOTATE_ARGS:-}
