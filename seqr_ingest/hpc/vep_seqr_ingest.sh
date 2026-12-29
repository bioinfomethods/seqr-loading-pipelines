#!/bin/bash
# VEP wrapper for `seqr-ingest vep-run`.
#
# Same image, flags and plugins as the Hail pipeline's /vep.sh (named by
# /hpc/genomes/seqr/vep-data/GRCh38/vep-GRCh38.json), with three changes so that several
# pipelines can run VEP at once on one node:
#   - warnings go to stderr, where vep-run checks for plugin load failures (a fixed
#     --warning_file would hide them, and every process on the node would share it);
#   - no `tee` copy of the output in /tmp;
#   - no stderr redirect (in /vep.sh it only applied to sed).
#
# It runs directly on the compute node, not inside the pipeline's outer container, so it
# rebuilds what that container gave VEP: a clean environment with PERL5LIB, and (when
# SEQR_VEP_CACHE is set) the VEP data directory mounted at /opt/vep/.vep, as the outer
# container's `-B $REF_DATA_ROOT/vep-data/GRCh38:/opt/vep/.vep` does. hpc/vep_compare.sh
# checks that the output matches the Hail pipeline's /vep.sh.
#
# Input is VCF on stdin, output is VEP JSON on stdout, as hl.vep and vep-run expect.
#
#   SEQR_VEP_SIF    the VEP image (required: vep_110.1_loftee.sif, built from Dockerfile.vep_GRCh38).
#                   No default, so a run can never fall back to an image without LOFTEE.
#   SEQR_VEP_CACHE  host directory to mount at /opt/vep/.vep (default: none, use the image's)
#   SEQR_VEP_PERL_HASH_SEED
#                   Perl hash seed, default 0. Some plugins (UTRAnnotator) report whichever of
#                   several answers a Perl hash gives first, so with Perl's per-process random
#                   seed the same variant can be annotated differently from run to run. A fixed
#                   seed makes runs repeatable. Set it to the empty string for Perl's default.
set -o pipefail

SIF=${SEQR_VEP_SIF:?export SEQR_VEP_SIF=<the VEP image built from Dockerfile.vep_GRCh38>}
BINDS=()
if [ -n "${SEQR_VEP_CACHE:-}" ]; then
    BINDS=(-B "$SEQR_VEP_CACHE:/opt/vep/.vep")
fi
ENVS=(--env "PERL5LIB=${PERL5LIB:-/plugins}")
HASH_SEED=${SEQR_VEP_PERL_HASH_SEED-0}
if [ -n "$HASH_SEED" ]; then
    ENVS+=(--env "PERL_HASH_SEED=$HASH_SEED" --env PERL_PERTURB_KEYS=0)
fi

apptainer run --cleanenv "${ENVS[@]}" "${BINDS[@]}" "$SIF" vep \
    --warning_file STDERR --format vcf -json --hgvs --biotype --canonical --mane --minimal --numbers --regulatory --allele_number --no_stats --cache --offline \
    --dir_cache /opt/vep/.vep \
    --assembly GRCh38 --fasta /opt/vep/.vep/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz --check_ref --dont_skip \
    --plugin LoF,loftee_path:/plugins,gerp_bigwig:/opt/vep/.vep/gerp_conservation_scores.homo_sapiens.GRCh38.bw,human_ancestor_fa:/opt/vep/.vep/human_ancestor.fa.gz,conservation_file:/opt/vep/.vep/loftee.sql \
    --plugin UTRAnnotator,file=/opt/vep/.vep/uORF_5UTR_GRCh38_PUBLIC.txt --plugin SpliceRegion,Extended \
    --plugin AlphaMissense,file=/opt/vep/.vep/AlphaMissense_hg38.tsv.gz --dir_plugins /plugins \
    --output_file STDOUT \
    | sed s/5utr/fiveutr/g
