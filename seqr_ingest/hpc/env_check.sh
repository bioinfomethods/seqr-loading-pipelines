#!/usr/bin/env bash
# Phase 0 environment check for the Hail-free pipeline.
#
#   hpc/env_check.sh <test-dir-on-/misc> [--vep-cache DIR] [--s3-runs s3://bucket/prefix/] [--skip-slurm]
#
# --s3-runs lists the prefix through the bastion: set BASTION (and SSH_KEY, SSH_OPTS) first.
#
# Writes only under <test-dir> and /scratch/$USER/seqr-ingest-check. Run it on a login node:
# it submits two small SLURM jobs for the singleton test and waits up to 15 minutes for them.
# Extra sbatch options (partition, account): export SBATCH_EXTRA="--partition=x --account=y"
# Results: <test-dir>/env_check/<host>.txt
set -u

ROOT=${1:?usage: env_check.sh <test-dir-on-/misc> [--vep-cache DIR] [--s3-runs URL] [--skip-slurm]}
shift
VEP_CACHE=""
S3_RUNS=""
SKIP_SLURM=0
while [ $# -gt 0 ]; do
    case "$1" in
        --vep-cache) VEP_CACHE=$2; shift 2 ;;
        --s3-runs) S3_RUNS=$2; shift 2 ;;
        --skip-slurm) SKIP_SLURM=1; shift ;;
        *) echo "unknown option $1"; exit 2 ;;
    esac
done

HOST=$(hostname -s)
mkdir -p "$ROOT/env_check"
OUT="$ROOT/env_check/$HOST.txt"
: > "$OUT"
FAILS=0
say() { echo "$*" | tee -a "$OUT"; }
result() { # level name detail
    say "$(printf '%-5s %-28s %s' "$1" "$2" "$3")"
    [ "$1" = "FAIL" ] && FAILS=$((FAILS + 1))
    return 0
}

say "# seqr-ingest phase 0 environment check: $HOST $(date -Is)"
say "os: $(. /etc/os-release 2>/dev/null; echo "${PRETTY_NAME:-unknown}") kernel=$(uname -r) cpus=$(nproc) mem=$(free -g 2>/dev/null | awk '/Mem:/{print $2"G"}')"

# --- Python and the tool
if [ -n "${SEQR_INGEST:-}" ] && "$SEQR_INGEST" --help >/dev/null 2>&1; then
    result PASS seqr-ingest "$SEQR_INGEST ($("$(dirname "$SEQR_INGEST")/python" --version 2>&1))"
else
    result FAIL seqr-ingest "SEQR_INGEST not set or not runnable: run hpc/install.sh first"
fi

# --- node-local scratch
SCR=/scratch/$USER/seqr-ingest-check
if mkdir -p "$SCR" 2>/dev/null && touch "$SCR/probe" 2>/dev/null; then
    result PASS scratch_writable "$SCR ($(stat -f -c %T /scratch) $(df -h /scratch | awk 'NR==2{print $4" free of "$2}'))"
else
    result FAIL scratch_writable "cannot write $SCR"
fi

# --- shared filesystem
if mkdir -p "$ROOT/rename_test" && touch "$ROOT/rename_test/probe"; then
    FS=$(stat -f -c %T "$ROOT")
    MNT=$(findmnt -T "$ROOT" -no SOURCE,FSTYPE,OPTIONS 2>/dev/null)
    result INFO shared_fs "$ROOT type=$FS"
    say "      mount: $MNT"
    case "$MNT" in
        *nfs*) for opt in vers actimeo acregmin acregmax acdirmin acdirmax lookupcache noac sync; do
                   v=$(echo "$MNT" | tr ',' '\n' | grep -E "^$opt(=|$)" | head -1)
                   [ -n "$v" ] && say "      nfs option: $v"
               done ;;
    esac
    # atomic rename within the shared filesystem
    T="$ROOT/rename_test"
    echo "payload-$$" > "$T/tmp.$$" && sync && mv "$T/tmp.$$" "$T/final.$$" && grep -q "payload-$$" "$T/final.$$" \
        && result PASS rename_same_fs "rename within $ROOT works" \
        || result FAIL rename_same_fs "rename within $ROOT failed"
    rm -f "$T/final.$$" "$T/probe"
    # /scratch and /misc must be different filesystems: rename between them is a copy
    if [ -d "$SCR" ]; then
        if [ "$(stat -c %d "$SCR")" != "$(stat -c %d "$ROOT")" ]; then
            result PASS scratch_separate_fs "scratch and $ROOT are different filesystems (publish = copy then rename on $ROOT)"
        else
            result WARN scratch_separate_fs "scratch and $ROOT report the same device"
        fi
    fi
else
    result FAIL shared_fs "cannot write $ROOT"
fi

# --- containers and workflow
if command -v apptainer >/dev/null 2>&1; then
    result PASS apptainer "$(apptainer --version 2>&1 | head -1)"
elif command -v singularity >/dev/null 2>&1; then
    result WARN apptainer "apptainer not found, singularity is: $(singularity --version 2>&1 | head -1)"
else
    result FAIL apptainer "neither apptainer nor singularity on PATH (try: module load apptainer)"
fi
if command -v bpipe >/dev/null 2>&1; then
    result PASS bpipe "$(command -v bpipe) $(bpipe -v 2>&1 | grep -iE 'version|bpipe' | head -1)"
else
    result WARN bpipe "bpipe not on PATH (module load bpipe?)"
fi
# HPC has no direct S3 access: S3 goes through the bastion (hpc/s3_via_bastion.sh, needs BASTION).
if [ -n "$S3_RUNS" ]; then
    if [ -z "${BASTION:-}" ]; then
        result FAIL s3_runs "set BASTION=user@host (and SSH_KEY, SSH_OPTS if needed) to list $S3_RUNS"
    else
        N=$("$(dirname "$0")/s3_via_bastion.sh" ls "$S3_RUNS" 2>>"$OUT" | wc -l)
        [ "$N" -gt 0 ] && result PASS s3_runs "$N entries under $S3_RUNS via $BASTION" || result FAIL s3_runs "cannot list $S3_RUNS via $BASTION"
    fi
fi

# --- VEP cache read cost: a rough proxy for whether a node-local copy is worth it
if [ -n "$VEP_CACHE" ]; then
    if [ -d "$VEP_CACHE" ]; then
        SIZE=$(du -sh "$VEP_CACHE" 2>/dev/null | cut -f1)
        NFILES=$(find "$VEP_CACHE" -type f | wc -l)
        result INFO vep_cache_size "$VEP_CACHE: $SIZE in $NFILES files"
        LIST=$SCR/vep_sample.txt
        find "$VEP_CACHE" -type f -size +10k | shuf -n 200 --random-source=<(yes) > "$LIST"
        if [ ! -s "$LIST" ]; then
            result WARN vep_cache_read "no files over 10 KB under $VEP_CACHE: is this the VEP cache directory?"
        else
        T0=$(date +%s.%N); xargs -a "$LIST" -d '\n' cat > /dev/null; T1=$(date +%s.%N)
        BYTES=$(xargs -a "$LIST" -d '\n' stat -c %s | awk '{s+=$1} END {print s}')
        mkdir -p "$SCR/vep_copy"; xargs -a "$LIST" -d '\n' cp -t "$SCR/vep_copy" 2>/dev/null
        sync; T2=$(date +%s.%N); cat "$SCR"/vep_copy/* > /dev/null; T3=$(date +%s.%N)
        result INFO vep_cache_read "$(wc -l < "$LIST") random files ($((BYTES / 1048576)) MiB): shared fs $(awk -v a="$T0" -v b="$T1" 'BEGIN{printf "%.2f", b-a}')s, scratch $(awk -v a="$T2" -v b="$T3" 'BEGIN{printf "%.2f", b-a}')s (the scratch copy is page-cached; the first-read cost on NFS is the number that matters)"
        rm -rf "$SCR/vep_copy"
        fi
    else
        result WARN vep_cache_size "$VEP_CACHE is not a directory"
    fi
fi

# --- SLURM: --dependency=singleton is how the load queue and compactor stay single-instance
if [ "$SKIP_SLURM" = 0 ]; then
    if command -v sbatch >/dev/null 2>&1; then
        result INFO slurm "$(sbatch --version 2>&1 | head -1)"
        S="$ROOT/singleton_test/$$"
        mkdir -p "$S"
        NAME="seqr-ingest-singleton-$$"
        J=""
        for i in 1 2; do
            # shellcheck disable=SC2086
            id=$(sbatch --parsable ${SBATCH_EXTRA:-} --job-name="$NAME" --dependency=singleton \
                --ntasks=1 --cpus-per-task=1 --mem=200M --time=00:05:00 --output="$S/job$i.log" \
                --wrap "echo \"\$(hostname -s) \$(date +%s.%N)\" > $S/start.$i; sleep 30; date +%s.%N > $S/end.$i") \
                || { result FAIL slurm_singleton "sbatch failed (set SBATCH_EXTRA for partition/account)"; break; }
            J="$J $id"
        done
        if [ -n "$J" ]; then
            say "      submitted singleton test jobs:$J (waiting up to 15 minutes)"
            for _ in $(seq 1 90); do
                [ -f "$S/end.1" ] && [ -f "$S/end.2" ] && break
                sleep 10
            done
            if [ -f "$S/end.1" ] && [ -f "$S/end.2" ]; then
                read -r H1 S1 < "$S/start.1"; read -r H2 S2 < "$S/start.2"
                E1=$(cat "$S/end.1"); E2=$(cat "$S/end.2")
                # whichever started second must start after the other ended
                if awk -v s1="$S1" -v e1="$E1" -v s2="$S2" -v e2="$E2" 'BEGIN{exit !((s2 >= e1) || (s1 >= e2))}'; then
                    result PASS slurm_singleton "jobs did not overlap (nodes $H1, $H2)"
                else
                    result FAIL slurm_singleton "jobs with --dependency=singleton overlapped (nodes $H1, $H2)"
                fi
                [ "$H1" != "$H2" ] && say "      note: consecutive jobs ran on different nodes, as expected for /scratch"
            else
                result WARN slurm_singleton "jobs did not finish within 15 minutes; check: squeue -n $NAME; results in $S"
            fi
        fi
    else
        result WARN slurm "sbatch not on PATH (run this on a login node)"
    fi
fi

say ""
say "ssh tunnel to ClickHouse: not checked here; see 'seqr-ingest ch check' in PHASE0.md"
say "failures: $FAILS   (results: $OUT)"
rm -f "$SCR/probe"
exit $(( FAILS > 0 ))
