#!/bin/bash
# Check that the new VEP wrapper (vep_seqr_ingest.sh, run on the compute node) gives the same
# VEP JSON as the Hail pipeline's path (/vep.sh, run inside the outer pipeline container).
#
#   hpc/vep_compare.sh SITES.vcf[.gz] OUT_DIR [N_SITES]
#
# SITES.vcf is any VCF; only CHROM, POS, REF and ALT of up to N_SITES (default 300) bi-allelic
# rows are used, picked at random with a fixed seed. A public set (e.g. ClinVar) keeps OUT_DIR
# shareable. Run it on a compute node (srun --pty, a few GB of memory), with the variables the
# Hail launch script sets:
#
#   SEQR_ROOT, RUNTIME_ROOT, REF_DATA_ROOT   as in the launch script
#   OUTER_SIF   the pipeline image (default $SEQR_ROOT/seqr-loading-nested-apptainer.sif)
#
#   SEQR_VEP_SIF  the image for the new path (default: MCRI's vep_110.1.sif, the Hail path's
#                 image, so only the wrapper differs); set it to the LOFTEE image
#                 (vep_110.1_loftee.sif) to see what that changes
#
# The new path mounts $REF_DATA_ROOT/vep-data/GRCh38 at /opt/vep/.vep (SEQR_VEP_CACHE), as the
# pipeline container does: the VEP image has no data of its own. The summary counts, for every
# transcript field, how many transcripts differ between the two paths.
set -euo pipefail

SITES=${1:?usage: vep_compare.sh SITES.vcf[.gz] OUT_DIR [N_SITES]}
OUT=${2:?usage: vep_compare.sh SITES.vcf[.gz] OUT_DIR [N_SITES]}
N=${3:-300}
: "${SEQR_ROOT:?set SEQR_ROOT}" "${RUNTIME_ROOT:?set RUNTIME_ROOT}" "${REF_DATA_ROOT:?set REF_DATA_ROOT}"
OUTER_SIF=${OUTER_SIF:-$SEQR_ROOT/seqr-loading-nested-apptainer.sif}
HERE=$(cd "$(dirname "$0")" && pwd)
WRAPPER=$HERE/vep_seqr_ingest.sh
export SEQR_VEP_SIF=${SEQR_VEP_SIF:-/hpc/bpipeLibrary/shared/seqr-loading-clickhouse/vep_110.1.sif}

mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
TMP=$(mktemp -d "$OUT/tmp.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

# The exact input hl.vep writes: this header, then one line per variant.
{
    printf '##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n'
    zcat -f "$SITES" | grep -v '^#' \
        | awk -F'\t' '$5 !~ /[,*.<]/ && length($5) < 500 && $4 ~ /^[ACGTN]+$/ {
              c = $1; if (c !~ /^chr/) c = "chr" c
              if (c ~ /^chr([0-9]+|X|Y)$/) print c "\t" $2 "\t.\t" $4 "\t" $5 "\t.\t.\tGT" }' \
        | shuf -n "$N" --random-source=<(yes) \
        | sort -k1,1V -k2,2n
} > "$OUT/input.vcf"
echo "input: $(grep -vc '^#' "$OUT/input.vcf") sites -> $OUT/input.vcf" >&2

# 1. The Hail pipeline's path: /vep.sh inside the outer container, with its VEP-related binds
#    and environment (Hail adds the config's env, PERL5LIB=/plugins, when it starts VEP).
echo "running /vep.sh in the pipeline container..." >&2
mkdir -p "$TMP/hailtmp"
apptainer run \
    -B "$RUNTIME_ROOT" \
    -B "$RUNTIME_ROOT/vep.sh:/vep.sh" \
    -B "$OUT" \
    -B "$REF_DATA_ROOT/vep-data:/var/seqr/vep-reference-data" \
    -B "$TMP/hailtmp:/tmp" \
    -B "$REF_DATA_ROOT/vep-data/GRCh38:/opt/vep/.vep" \
    --pwd "$RUNTIME_ROOT" \
    --cleanenv \
    --env PERL5LIB=/plugins \
    "$OUTER_SIF" bash -c /vep.sh < "$OUT/input.vcf" > "$OUT/hail_path.json" 2> "$OUT/hail_path.stderr" \
    || echo "WARN: /vep.sh exited $?" >&2
cp "$TMP/hailtmp/vep_warnings.txt" "$OUT/hail_path.warnings" 2>/dev/null || true

# 2. The new path.
echo "running vep_seqr_ingest.sh (image $SEQR_VEP_SIF)..." >&2
SEQR_VEP_CACHE=$REF_DATA_ROOT/vep-data/GRCh38 PERL5LIB=/plugins "$WRAPPER" < "$OUT/input.vcf" \
    > "$OUT/new_path.json" 2> "$OUT/new_path.stderr" \
    || echo "WARN: wrapper exited $?" >&2

# 3. Compare as parsed JSON (VEP does not fix key order), keyed by the echoed input line.
python3 - "$OUT" <<'EOF' | tee "$OUT/summary.txt"
import json, sys
out = sys.argv[1]

def load(name):
    recs, bad = {}, 0
    try:
        fh = open(f'{out}/{name}.json')
    except OSError:
        return None, 0
    for line in fh:
        try:
            r = json.loads(line)
        except ValueError:
            bad += 1
            continue
        recs[r.get('input')] = r
    return recs, bad

def plugin_counts(recs):
    keys = {'lof': 0, 'am_pathogenicity': 0, 'spliceregion': 0, 'fiveutr_consequence': 0}
    for r in recs.values():
        for tc in r.get('transcript_consequences') or []:
            for k in keys:
                if k in tc:
                    keys[k] += 1
    return keys

def stderr_lines(name):
    try:
        return [l.rstrip() for l in open(f'{out}/{name}.stderr') if l.strip()]
    except OSError:
        return []

n_in = sum(1 for l in open(f'{out}/input.vcf') if not l.startswith('#'))
base, base_bad = load('hail_path')
print(f'input sites: {n_in}')
for name in ('hail_path', 'new_path'):
    recs, bad = load(name)
    if recs is None:
        print(f'{name}: no output'); continue
    err = stderr_lines(name)
    print(f'{name}: {len(recs)} records, {bad} non-JSON lines, plugin keys {plugin_counts(recs)}, '
          f'{len(err)} stderr lines' + (f' (first: {err[0][:150]})' if err else ''))
if not base:
    print('RESULT: the Hail path gave no records; see hail_path.stderr'); sys.exit()
recs, _ = load('new_path')
if not recs:
    print('RESULT new_path: no records'); sys.exit()
missing = [k for k in base if k not in recs]
differ = [k for k in base if k in recs and recs[k] != base[k]]
verdict = 'MATCHES' if not missing and not differ and len(recs) == len(base) else 'DIFFERS FROM'
print(f'RESULT new_path: {verdict} the Hail path ({len(differ)} records differ, {len(missing)} missing)')

# Where they differ: top-level fields, and per transcript field (transcripts matched by id).
top, per_field, tx_only = {}, {}, [0, 0]
for k in differ:
    a, b = base[k], recs[k]
    for f in set(a) | set(b):
        if f != 'transcript_consequences' and a.get(f) != b.get(f):
            top[f] = top.get(f, 0) + 1
    ta = {t.get('transcript_id'): t for t in a.get('transcript_consequences') or []}
    tb = {t.get('transcript_id'): t for t in b.get('transcript_consequences') or []}
    tx_only[0] += len(set(ta) - set(tb))
    tx_only[1] += len(set(tb) - set(ta))
    for t in set(ta) & set(tb):
        for f in set(ta[t]) | set(tb[t]):
            if ta[t].get(f) != tb[t].get(f):
                per_field[f] = per_field.get(f, 0) + 1
if differ:
    print(f'   record fields that differ (records): {dict(sorted(top.items()))}')
    print(f'   transcript fields that differ (transcripts): {dict(sorted(per_field.items()))}')
    print(f'   transcripts only in hail path: {tx_only[0]}, only in new path: {tx_only[1]}')
    print(f'   e.g. {[k.split(chr(9))[:2] for k in differ[:5]]}')
EOF
