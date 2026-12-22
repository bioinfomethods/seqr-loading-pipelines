#!/usr/bin/env python3
"""Run the real Hail pipeline on one VCF and keep its run directory: the parity reference.

    hail_golden.py --vcf in.vcf --project R0001_x=pedigree.tsv [--project ...] \
        --sample-type WES --out golden/<name> [--run-id ID]

It runs `RunPipelineTask`, the task production runs, in a throwaway data root, so the run
directory it writes is what MCRI's pipeline would write for the same VCF and pedigree. The
output is a legacy (keyed) run directory: compare it with `seqr-ingest diff-runs`.

Only what cannot run here is replaced:
- VEP: every variant gets the pipeline's own mock VEP record (MOCK_38_VEP_DATA), so fields that
  come from VEP are not compared. With --vep-fixture the real hl.vep runs instead, against
  fake_vep.py answering from a fixture of VEP JSON, and the VEP fields are compared.
- reference data: the pipeline's small test tables (v03_pipeline/var/test/reference_datasets),
  so most populations and predictions are missing; or, with --reference-tables, a directory of
  invented tables in the same layout (synthetic_reference.py). HGMD is joined, as
  ACCESS_PRIVATE_REFERENCE_DATASETS is on here (it is off in MCRI's production runs).
- the ClinGen allele registry (no CAIDs) and the GENCODE to RefSeq map (empty).
Validations are skipped as MCRI's production runs skip them: each of SKIPPABLE_VALIDATIONS by
name, not `ALL_VALIDATIONS`. The difference matters: only when `validate_no_duplicate_variants`
is named does `split_multi_hts` drop duplicate rows (`distinct_by_row`). The sex and relatedness
checks are skipped, as in production.

Needs the pipeline environment (Hail, Java 11) and the repository root as the working
directory: run it with `PYTHONPATH=.` from seqr-loading-pipelines.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import shutil
import sys
import tempfile


def _set_data_root(root: str) -> None:
    # Env reads these at import time, so they must be set before v03_pipeline is imported.
    for name in (
        'PIPELINE_DATA_DIR',
        'LOADING_DATASETS_DIR',
        'REFERENCE_DATASETS_DIR',
        'PRIVATE_REFERENCE_DATASETS_DIR',
        'VEP_REFERENCE_DATASETS_DIR',
        'LOCAL_DISK_MOUNT_DIR',
    ):
        os.environ[name] = os.path.join(root, name.lower())
        os.makedirs(os.environ[name], exist_ok=True)
    os.environ['HAIL_TMP_DIR'] = os.path.join(root, 'hail_tmp')
    os.makedirs(os.environ['HAIL_TMP_DIR'], exist_ok=True)
    os.environ.setdefault('ACCESS_PRIVATE_REFERENCE_DATASETS', '1')
    os.environ['CLINGEN_ALLELE_REGISTRY_LOGIN'] = ''
    os.environ['CLINGEN_ALLELE_REGISTRY_PASSWORD'] = ''


def _write_fake_vep_config(fixture: str) -> None:
    """The production VEP config with its command replaced by fake_vep.py over a fixture.

    The real hl.vep then runs: Hail writes the VEP input, runs the command, and parses the JSON
    with the production schema, so the golden's VEP columns are Hail's transform of the fixture.
    """
    with open('v03_pipeline/var/vep/GRCh38/vep-GRCh38.json') as fh:
        config = json.load(fh)
    config['command'] = [
        sys.executable,
        os.path.abspath(os.path.join(os.path.dirname(__file__), 'fake_vep.py')),
        os.path.abspath(fixture),
    ]
    config['env'] = {}
    path = os.path.join(os.environ['VEP_REFERENCE_DATASETS_DIR'], 'GRCh38', 'vep-GRCh38.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(config, fh)


def run(
    vcf: str,
    projects: dict[str, str],
    sample_type: str,
    out: str,
    run_id: str,
    keep_root: bool,
    vep_fixture: str | None = None,
    validations_to_skip: list[str] | None = None,
    reference_tables: str | None = None,
    reference_tables_from: str | None = None,
) -> dict:
    root = tempfile.mkdtemp(prefix='hail_golden_')
    _set_data_root(root)
    if vep_fixture:
        _write_fake_vep_config(vep_fixture)

    from unittest.mock import patch

    import hail as hl

    # Before any pipeline import: some modules build Hail expressions at import time
    # (MOCK_38_VEP_DATA), which would start Hail with default settings and a log in the
    # working directory.
    hl.init(
        tmp_dir=os.environ['HAIL_TMP_DIR'],
        local_tmpdir=os.environ['HAIL_TMP_DIR'],
        log=os.path.join(root, 'hail.log'),
        quiet=True,
        spark_conf={'spark.driver.memory': os.environ.get('HAIL_GOLDEN_DRIVER_MEMORY', '3g')},
    )

    import luigi.worker
    from v03_pipeline.lib.core import DatasetType, ReferenceGenome, SampleType
    from v03_pipeline.lib.misc.validation import SKIPPABLE_VALIDATIONS
    from v03_pipeline.lib.paths import runs_path, valid_reference_dataset_path
    from v03_pipeline.lib.reference_datasets.reference_dataset import ReferenceDataset
    from v03_pipeline.lib.tasks.run_pipeline import RunPipelineTask
    from v03_pipeline.lib.test.misc import copy_project_pedigree_to_mocked_dir
    from v03_pipeline.var.test.vep.mock_vep_data import MOCK_38_VEP_DATA
    genome, dataset, stype = ReferenceGenome.GRCh38, DatasetType.SNV_INDEL, SampleType(sample_type)

    # The pipeline's test reference tables, as MockedReferenceDatasetsTestCase copies them.
    ref_src = reference_tables or os.path.join('v03_pipeline/var/test/reference_datasets', genome.value)
    for name in os.listdir(ref_src):
        shutil.copytree(
            os.path.join(ref_src, name),
            os.path.dirname(valid_reference_dataset_path(genome, ReferenceDataset(name))),
        )
    for project_guid, pedigree in projects.items():
        copy_project_pedigree_to_mocked_dir(pedigree, genome, dataset, stype, project_guid)

    task = RunPipelineTask(
        reference_genome=genome,
        dataset_type=dataset,
        sample_type=stype,
        callset_path=os.path.abspath(vcf),
        project_guids=list(projects),
        validations_to_skip=(
            validations_to_skip
            if validations_to_skip is not None
            else [f.__name__ for f in SKIPPABLE_VALIDATIONS]
        ),
        skip_check_sex_and_relatedness=True,
        skip_expect_tdr_metrics=True,
        run_id=run_id,
        attempt_id=0,
    )
    vep_patch = (
        contextlib.nullcontext()
        if vep_fixture
        else patch('v03_pipeline.lib.vep.hl.vep', side_effect=lambda ht, **_: ht.annotate(vep=MOCK_38_VEP_DATA))
    )
    with (
        vep_patch,
        patch(
            'v03_pipeline.lib.tasks.write_new_variants_table.load_gencode_ensembl_to_refseq_id',
            return_value=hl.empty_dict(hl.tstr, hl.tstr),
        ),
    ):
        worker = luigi.worker.Worker()
        worker.add(task)
        ok = worker.run()
    if not ok or not task.complete():
        msg = f'RunPipelineTask failed for {vcf}; the Hail log is {os.path.join(root, "hail.log")}'
        raise RuntimeError(msg)

    run_dir = os.path.join(runs_path(genome, dataset), run_id)
    if os.path.exists(out):
        shutil.rmtree(out)
    # The run's three parquet directories and metadata.json; not the Hail table or Spark's
    # checksum files, which no reader of a run directory uses.
    shutil.copytree(run_dir, out, ignore=shutil.ignore_patterns('*.ht', '.*.crc'))
    # metadata.json names the callset and the throwaway data root by absolute path: make both
    # machine-independent so a rebuilt golden run is byte-for-byte comparable.
    meta_path = os.path.join(out, 'metadata.json')
    with open(meta_path) as fh:
        meta_text = fh.read()
    meta_text = meta_text.replace(os.path.abspath(vcf), os.path.relpath(os.path.abspath(vcf))).replace(root, '<data_root>')
    with open(meta_path, 'w') as fh:
        fh.write(meta_text)
    info = {
        'vcf': os.path.relpath(os.path.abspath(vcf)),  # relative to the repository root
        'projects': projects,
        'sample_type': sample_type,
        'run_id': run_id,
        'mocked': [*([] if vep_fixture else ['vep']), 'reference_datasets', 'caids', 'gencode_refseq'],
        **({'reference_tables': reference_tables_from} if reference_tables_from else {}),
        **({'vep_fixture': os.path.relpath(os.path.abspath(vep_fixture))} if vep_fixture else {}),
        'hail_version': hl.version(),
    }
    with open(os.path.join(out, 'golden.json'), 'w') as fh:
        json.dump(info, fh, indent=1)
    if not keep_root:
        shutil.rmtree(root, ignore_errors=True)
    return info


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--vcf', required=True)
    p.add_argument(
        '--project',
        action='append',
        required=True,
        metavar='GUID=PEDIGREE',
        help='a project and its pedigree TSV (the pipeline format); repeat for more',
    )
    p.add_argument('--sample-type', required=True, choices=['WES', 'WGS'])
    p.add_argument('--out', required=True, help='where to put the run directory')
    p.add_argument('--run-id', default='golden')
    p.add_argument('--keep-root', action='store_true', help='keep the throwaway data root')
    p.add_argument(
        '--vep-fixture',
        help='VEP JSON lines to answer VEP from (parity/fake_vep.py) instead of the mock VEP record',
    )
    p.add_argument(
        '--reference-tables',
        help='a directory laid out like v03_pipeline/var/test/reference_datasets/GRCh38 to use instead '
        'of the test tables (e.g. built by synthetic_reference.py)',
    )
    p.add_argument(
        '--reference-tables-from',
        help='what built --reference-tables, recorded in golden.json',
    )
    p.add_argument(
        '--validations-to-skip',
        nargs='+',
        help="override the default (every skippable validation named); e.g. 'all', as MCRI's "
        'Hail runs pass it, which also turns off duplicate removal',
    )
    a = p.parse_args(argv)
    projects = dict(x.split('=', 1) for x in a.project)
    info = run(
        a.vcf,
        projects,
        a.sample_type,
        a.out,
        a.run_id,
        a.keep_root,
        a.vep_fixture,
        a.validations_to_skip,
        a.reference_tables,
        a.reference_tables_from,
    )
    print(json.dumps(info, indent=1))
    return 0


if __name__ == '__main__':
    sys.exit(main())
