#!/usr/bin/env bash
# Install seqr-ingest into a virtualenv on the shared filesystem, so every compute node can use it.
#
#   hpc/install.sh <install-dir>
#   e.g. hpc/install.sh /misc/bioinf-ops/seqr-clickhouse-ingest/seqr-ingest
#
# Uses uv if it is on PATH (it can fetch a Python 3.11 itself); otherwise needs python3 >= 3.10.
# Afterwards: export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest
set -euo pipefail

DEST=${1:?usage: install.sh <install-dir>}
SRC=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$DEST"

if command -v uv >/dev/null 2>&1; then
    # --allow-existing: rerunning updates the venv. --reinstall-package: the version number does not
    # change with the code, and uv would otherwise keep (or reuse its cached build of) the old one.
    uv venv --allow-existing --python 3.11 "$DEST/venv"
    uv pip install --python "$DEST/venv/bin/python" --reinstall-package seqr-ingest "$SRC"
else
    PY=${PYTHON:-python3}
    "$PY" - <<'EOF' || { echo "python3 >= 3.10 needed (set PYTHON=/path/to/python3.11, or install uv)"; exit 1; }
import sys
sys.exit(0 if sys.version_info >= (3, 10) else 1)
EOF
    "$PY" -m venv "$DEST/venv"
    "$DEST/venv/bin/pip" install --upgrade pip
    "$DEST/venv/bin/pip" install --force-reinstall --no-deps "$SRC"
    "$DEST/venv/bin/pip" install "$SRC"
fi

"$DEST/venv/bin/seqr-ingest" --help >/dev/null
echo
echo "Installed. Add to your shell:"
echo "  export SEQR_INGEST=$DEST/venv/bin/seqr-ingest"
