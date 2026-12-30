// Stages of the Hail-free SNV/indel annotation: seqr-ingest prepare, annotate-contig (one job per
// contig) and finish. See annotate.groovy for the pipeline and bpipe.config for the settings
// (paths, the VEP image, SLURM resources), each overridable with -p NAME=value.
//
// Each run needs a Bpipe run directory of its own: prepare refuses a directory that holds
// another run. The run's state lives in WORK (run.json, the split, per-contig stats), which
// must be on a filesystem every node sees: it is relative to the Bpipe run directory. Each
// contig job's intermediate files go to node-local TMP.

WORK = 'work'

// The pipeline's VEP config with its command replaced by the VEP wrapper. It is part of
// vep_version, so it must be written the same way as hpc/annotate_vcf.sh writes it, which is
// why both use seqr-ingest vep-config.
vep_config = {
    doc 'VEP config that runs VEP through the wrapper script'
    requires SEQR_INGEST : 'the seqr-ingest command (<install-dir>/venv/bin/seqr-ingest)',
             VEP_CONFIG : "the pipeline's vep-GRCh38.json",
             VEP_WRAPPER : 'hpc/vep_seqr_ingest.sh'

    produce('vep-config.json') {
        exec "$SEQR_INGEST vep-config --config $VEP_CONFIG --wrapper $VEP_WRAPPER --out $output.json", 'seqr_ingest_small'
    }
}

// Split the VCF and fix the run's settings and versions in WORK/run.json.
prepare = {
    doc 'Split the VCF (contigs in parallel) and fix the run: settings, cache versions, contigs'
    requires SEQR_INGEST : 'the seqr-ingest command',
             RUN_ID : 'the run ID (runs/<RUN_ID>)',
             SAMPLE_TYPE : 'WES or WGS (LRS loads as WGS, with ASSAY=LRS)',
             PROJECTS : 'GUID=pedigree.tsv, comma separated for several projects',
             RUNS : 'runs root', CACHE : 'variant cache root', REF : 'compacted reference data root',
             VEP_SIF : 'the VEP image', VEP_WRAPPER : 'hpc/vep_seqr_ingest.sh', VEP_DATA : 'VEP cache and plugin data'
    var ASSAY : '', HGMD : false

    // One run per Bpipe run directory: Bpipe skips commands whose outputs are up to date,
    // whatever the parameters, so a second run started here would silently reuse this one's.
    // This check runs even when the command is skipped.
    def state = new File("$WORK/run.json")
    if (state.exists()) {
        def prev = new groovy.json.JsonSlurper().parse(state)
        def vcf = new File("$input.gz").canonicalPath
        if (prev.run_id != RUN_ID || new File(prev.vcf).canonicalPath != vcf)
            fail """This directory (${new File('.').canonicalPath}) holds run ${prev.run_id} of ${prev.vcf}.
                    Start run $RUN_ID of $vcf in a directory of its own."""
    }

    def projects = PROJECTS.split(',').collect { "--project ${it.trim()}" }.join(' ')
    def hgmd = HGMD.toString() == 'true' ? '--hgmd' : ''
    output.dir = WORK

    produce('run.json') {
        exec """
            $SEQR_INGEST prepare --vcf $input.gz $projects --sample-type $SAMPLE_TYPE --assay '$ASSAY' $hgmd
                --run-id $RUN_ID --runs $RUNS --cache $CACHE --ref $REF
                --vep-config $input.json --vep-file $VEP_SIF --vep-file $VEP_WRAPPER --vep-dir $VEP_DATA
                --work $output.dir --split-workers $threads
        """, 'prepare'
    }
}

// One contig (the branch's chr): annotate and assemble it into the run's staging directory.
// Contigs the VCF has no sites on finish at once.
annotate_contig = {
    doc 'Annotate and assemble one contig'
    requires SEQR_INGEST : 'the seqr-ingest command', VEP_SIF : 'the VEP image',
             VEP_DATA : 'VEP cache and plugin data', TMP : 'node-local scratch'

    output.dir = "$WORK/contigs"

    produce("${chr}.json") {
        exec """
            export SEQR_VEP_SIF=$VEP_SIF

            export SEQR_VEP_CACHE=$VEP_DATA

            $SEQR_INGEST annotate-contig --work $input.json --contig $chr --tmp $TMP --vep-workers $threads
        """, 'annotate_contig'
    }
}

// Every contig done: write metadata.json and publish runs/<RUN_ID> with READY.
finish_run = {
    doc 'Check every contig, write metadata.json, publish the run'
    requires SEQR_INGEST : 'the seqr-ingest command'

    from('run.json') produce('report.json') {
        exec "$SEQR_INGEST finish --work $input.json --keep-state --json $output.json", 'seqr_ingest_small'
    }
}
