#!/usr/bin/env bash
# Regenerate the reference-export fixtures of tests/test_refjoin.py (tests/data/refjoin/) by running
# hpc/export_reference_data.py, the script that exports MCRI's real tables, on:
#   test_tables/  the pipeline's own test tables (v03_pipeline/var/test/reference_datasets), which
#                 the golden runs except refjoin_synth were made with
#   synthetic/    the tables synthetic_reference.py builds, which the refjoin_synth golden used
# HGMD is exported too (ACCESS_PRIVATE_REFERENCE_DATASETS=1), as the golden runs join it.
#
#   seqr_ingest/parity/make_refjoin_fixtures.sh
#
# Run from the seqr-loading-pipelines root, in the pipeline environment: Hail 0.2.136 and
# Java 11 (JAVA_HOME). PYTHON defaults to python3.
set -euo pipefail
cd "$(dirname "$0")/../.."
PYTHON=${PYTHON:-python3}
OUT=seqr_ingest/tests/data/refjoin
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

export_to() {  # REFERENCE_DATASETS_DIR (holding GRCh38/), destination
    rm -rf "$2"
    ACCESS_PRIVATE_REFERENCE_DATASETS=1 REFERENCE_DATASETS_DIR=$1 PRIVATE_REFERENCE_DATASETS_DIR=$1 PYTHONPATH=. \
        "$PYTHON" seqr_ingest/hpc/export_reference_data.py --out "$2" --tmp-dir "$WORK" --driver-memory 2g
    # Spark's checksum and marker files: no reader uses them
    find "$2" \( -name '.*.crc' -o -name '_SUCCESS' \) -delete
    # manifests name the machine, the time and absolute paths: keep them comparable across rebuilds
    "$PYTHON" - "$2" "$1" <<'EOF'
import glob, json, os, sys
for path in glob.glob(os.path.join(sys.argv[1], '*', '*', 'manifest.json')):
    m = json.load(open(path))
    m.update(exported_at=None, host=None, source=os.path.relpath(m['source'], sys.argv[2]))
    with open(path, 'w') as fh:
        json.dump(m, fh, indent=1)
        fh.write('\n')
EOF
}

export_to "$PWD/v03_pipeline/var/test/reference_datasets" "$OUT/test_tables"
PYTHONPATH=. "$PYTHON" seqr_ingest/parity/synthetic_reference.py "$WORK/synthetic/GRCh38"
export_to "$WORK/synthetic" "$OUT/synthetic"
