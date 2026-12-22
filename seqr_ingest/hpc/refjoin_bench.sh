#!/usr/bin/env bash
# Time refjoin on real sites against the compacted reference data, at a few batch sizes, and
# check the compacted data gives the same answer as the export.
#
#   hpc/refjoin_bench.sh <sites.parquet> <work-dir> [compact-root] [export-root]
#
# sites.parquet: from `seqr-ingest split-vcf` on any real VCF (it stays on HPC). Run on a compute
# node. Each batch size uses a different random sample, so most reads are cold the first time.
# Prints, per run: wall time, per dataset the row groups and MB read, and refjoin's timing
# breakdown (from refjoin --json). SIZES picks the batch sizes (default "200 2000 20000"; add
# "all" for every site); IO_THREADS sets refjoin --io-threads (default 32).
set -euo pipefail
SITES=${1:?usage: refjoin_bench.sh <sites.parquet> <work-dir> [compact-root] [export-root]}
WORK=${2:?usage: refjoin_bench.sh <sites.parquet> <work-dir> [compact-root] [export-root]}
COMPACT=${3:-/misc/bioinf-ops/seqr-clickhouse-ingest/reference-compact/GRCh38}
EXPORT=${4:-/misc/bioinf-ops/seqr-clickhouse-ingest/reference-export/GRCh38}
: "${SEQR_INGEST:?export SEQR_INGEST=<install-dir>/venv/bin/seqr-ingest}"
PY=$(dirname "$SEQR_INGEST")/python
mkdir -p "$WORK"

"$PY" - "$SITES" "$WORK" <<'EOF'
import random, sys
import pyarrow.parquet as pq
sites, work = sys.argv[1], sys.argv[2]
t = pq.read_table(sites, columns=['variantId', 'chrom', 'pos', 'ref', 'alt'])
print(f'{t.num_rows} sites in {sites}')
for n in (200, 2000, 20000):
    if n < t.num_rows:
        pq.write_table(t.take(sorted(random.Random(n).sample(range(t.num_rows), n))), f'{work}/sites_{n}.parquet')
pq.write_table(t, f'{work}/sites_all.parquet')
EOF

run() {  # name sites ref io-threads
    local start end
    start=$(date +%s.%N)
    "$SEQR_INGEST" refjoin --sites "$2" --ref "$3" --out "$WORK/$1.parquet" --json "$WORK/$1.json" --io-threads "$4" >/dev/null
    end=$(date +%s.%N)
    "$PY" - "$1" "$WORK/$1.json" "$start" "$end" <<'EOF'
import json, sys
name, path, start, end = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
s = json.load(open(path))
reads = s.get('reads', {})
total = sum(r.get('bytes', 0) for r in reads.values())
print(f"{name}: {s['variants']} variants, {end - start:.1f} s, {total / 1e6:.0f} MB read")
for d, r in reads.items():
    print(f"    {d:16s} {r.get('row_groups', 0):7d} row groups {r.get('bytes', 0) / 1e6:9.1f} MB  matched {s['matched'].get(d)}")
print(f"    timing: {json.dumps(s.get('timing'))}")
EOF
}

for n in ${SIZES:-200 2000 20000}; do
    [ -f "$WORK/sites_$n.parquet" ] && run "compact_$n" "$WORK/sites_$n.parquet" "$COMPACT" "${IO_THREADS:-32}"
done
# 200 sites against the export as written (40-115 MB row groups, so fewer threads to bound
# memory): slower, and must agree exactly.
if [ -f "$WORK/sites_200.parquet" ] && [ -f "$WORK/compact_200.parquet" ]; then
    run export_200 "$WORK/sites_200.parquet" "$EXPORT" 8
    "$PY" -c "import pyarrow.parquet as pq,sys; a=pq.read_table(sys.argv[1]); b=pq.read_table(sys.argv[2]); print('compact == export (200 sites):', a.equals(b))" "$WORK/compact_200.parquet" "$WORK/export_200.parquet"
fi
