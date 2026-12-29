// Hail-free SNV/indel annotation of one VCF into runs/<RUN_ID>, one SLURM job per contig.
//
//   bpipe run -p RUN_ID=<id> -p SAMPLE_TYPE=WGS -p PROJECTS=<GUID>=<pedigree.tsv> \
//       <checkout>/seqr_ingest/bpipe/annotate.groovy <vcf.gz>
//
// The VCF must be bgzipped and indexed (.tbi or .csi). Settings are in bpipe.config.

load 'stages.groovy'

run {
    vep_config + prepare + chr(1..22, 'X', 'Y', 'M') * [annotate_contig] + finish_run
}
