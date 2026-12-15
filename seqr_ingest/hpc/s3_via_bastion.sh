#!/usr/bin/env bash
# S3 access from HPC, which cannot reach the buckets itself: everything goes through the bastion
# over SSH. The bastion runs the aws CLI; data crosses the SSH connection as a tar stream.
#
#   hpc/s3_via_bastion.sh ls   <s3://prefix/>
#   hpc/s3_via_bastion.sh pull <s3://prefix/> <local-dir> [aws s3 sync options...]
#   hpc/s3_via_bastion.sh push <local-dir> <s3://prefix/> [aws s3 sync options...]
#
# pull: the bastion syncs the prefix into a temporary directory, streams it back as tar and
#       deletes it. Options such as --exclude '*' --include '*/metadata.json' are passed to
#       that sync, so a filtered pull only stages the filtered files on the bastion.
# push: the same as the current load step: tar up, untar on the bastion, sync, delete.
#
# Both stage data on the bastion's disk, so pull large runs one at a time.
#
# Settings (environment):
#   BASTION     user@host of the bastion (required)
#   SSH_KEY     private key for it (optional)
#   SSH_OPTS    extra ssh options, e.g. the ones the current load step uses (optional)
#   REMOTE_TMP  staging directory on the bastion (default /tmp)
set -euo pipefail

: "${BASTION:?set BASTION=user@host of the bastion}"
REMOTE_TMP=${REMOTE_TMP:-/tmp}
CMD=${1:?usage: s3_via_bastion.sh ls|pull|push ...}
shift

SSH=(ssh -o BatchMode=yes)
[ -n "${SSH_KEY:-}" ] && SSH+=(-i "$SSH_KEY")
# shellcheck disable=SC2206  # SSH_OPTS is deliberately word-split
[ -n "${SSH_OPTS:-}" ] && SSH+=($SSH_OPTS)
SSH+=("$BASTION")

# Quote every argument for the remote shell.
q() { if [ $# -gt 0 ]; then printf '%q ' "$@"; fi; }

case "$CMD" in
    ls)
        SRC=${1:?usage: s3_via_bastion.sh ls <s3://prefix/>}
        "${SSH[@]}" "aws s3 ls $(q "$SRC")"
        ;;
    pull)
        SRC=${1:?usage: s3_via_bastion.sh pull <s3://prefix/> <local-dir> [sync options]}
        DEST=${2:?usage: s3_via_bastion.sh pull <s3://prefix/> <local-dir> [sync options]}
        shift 2
        mkdir -p "$DEST"
        # aws output goes to stderr: stdout carries the tar stream.
        "${SSH[@]}" "set -euo pipefail
            d=\$(mktemp -d -p $(q "$REMOTE_TMP") s3pull.XXXXXX)
            trap 'rm -rf \"\$d\"' EXIT
            aws s3 sync --only-show-errors $(q "$SRC") \"\$d\" $(q "$@") >&2
            tar -cf - -C \"\$d\" ." \
            | tar -xf - -C "$DEST"
        ;;
    push)
        SRC=${1:?usage: s3_via_bastion.sh push <local-dir> <s3://prefix/> [sync options]}
        DEST=${2:?usage: s3_via_bastion.sh push <local-dir> <s3://prefix/> [sync options]}
        shift 2
        tar -cf - -C "$SRC" . \
            | "${SSH[@]}" "set -euo pipefail
                d=\$(mktemp -d -p $(q "$REMOTE_TMP") s3push.XXXXXX)
                trap 'rm -rf \"\$d\"' EXIT
                tar -xf - -C \"\$d\"
                aws s3 sync --only-show-errors \"\$d\" $(q "$DEST") $(q "$@")"
        ;;
    *)
        echo "unknown command $CMD (ls, pull or push)" >&2
        exit 2
        ;;
esac
