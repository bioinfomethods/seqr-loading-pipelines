#!/usr/bin/env bash
# Regenerate the committed golden runs (seqr_ingest/tests/golden/<case>/) by running the real
# Hail pipeline on every case in parity/cases.tsv, or only the cases named as arguments.
#
#   seqr_ingest/parity/make_goldens.sh [case ...]
#
# Run from the seqr-loading-pipelines root, in the pipeline environment: Hail 0.2.136 and
# Java 11 (JAVA_HOME). PYTHON defaults to python3.
set -euo pipefail
cd "$(dirname "$0")/../.."
PYTHON=${PYTHON:-python3}
CASES=seqr_ingest/parity/cases.tsv
OUT=seqr_ingest/tests/golden

grep -v '^#' "$CASES" | while IFS=$'\t' read -r name vcf sample_type projects vep_fixture; do
    [ -n "$name" ] || continue
    if [ $# -gt 0 ] && ! printf '%s\n' "$@" | grep -qx "$name"; then
        continue
    fi
    args=()
    IFS=',' read -ra plist <<<"$projects"
    for p in "${plist[@]}"; do args+=(--project "$p"); done
    if [ -n "${vep_fixture:-}" ]; then args+=(--vep-fixture "$vep_fixture"); fi
    echo "== $name" >&2
    PYTHONPATH=. "$PYTHON" seqr_ingest/parity/hail_golden.py \
        --vcf "$vcf" --sample-type "$sample_type" --out "$OUT/$name" "${args[@]}" >/dev/null
done
