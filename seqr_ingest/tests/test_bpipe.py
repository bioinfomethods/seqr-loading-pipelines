"""bpipe/annotate.groovy end to end with Bpipe's local executor and a stand-in for VEP.

Needs Bpipe (on PATH, or BPIPE=/path/to/bin/bpipe) and htslib's bgzip/tabix; skipped without.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys

import pytest

from seqr_ingest import golden, run_diff

pytest.importorskip('cyvcf2')

HERE = os.path.dirname(__file__)
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
PIPELINE = os.path.join(REPO, 'seqr_ingest', 'bpipe', 'annotate.groovy')
CASE = {c['name']: c for c in golden.cases()}['vep_synth']
BPIPE = os.environ.get('BPIPE') or shutil.which('bpipe')


@pytest.fixture
def setup(tmp_path):
    if not BPIPE:
        pytest.skip('Bpipe not installed (set BPIPE to its bin/bpipe)')
    if not (shutil.which('bgzip') and shutil.which('tabix')):
        pytest.skip('bgzip/tabix not installed')
    data, run = tmp_path / 'data', tmp_path / 'run'
    data.mkdir()
    run.mkdir()
    vcf = data / 'in.vcf.gz'
    with open(os.path.join(REPO, CASE['vcf']), 'rb') as src, open(vcf, 'wb') as dst:
        subprocess.run(['bgzip', '-c'], stdin=src, stdout=dst, check=True)
    subprocess.run(['tabix', '-p', 'vcf', str(vcf)], check=True)
    fake = data / 'fake_vep.sh'
    fixture = os.path.join(REPO, CASE['vep_fixture'])
    fake.write_text(f'#!/bin/bash\nexec {sys.executable} {REPO}/seqr_ingest/parity/fake_vep.py {fixture}\n')
    fake.chmod(0o755)
    (data / 'fake.sif').touch()
    (data / 'vepdata').mkdir()
    seqr_ingest = shutil.which('seqr-ingest', path=os.path.dirname(sys.executable))
    # The run directory's bpipe.config takes precedence over the pipeline's: local, small.
    (run / 'bpipe.config').write_text(f"""
executor = 'local'
commands {{
    seqr_ingest_small {{ procs = 1; memory = '1' }}
    prepare {{ procs = 2; memory = '1' }}
    annotate_contig {{ procs = 2; memory = '1' }}
}}
parameters {{
    SEQR_INGEST = '{seqr_ingest}'
    VEP_CONFIG = '{REPO}/v03_pipeline/var/vep/GRCh38/vep-GRCh38.json'
    VEP_WRAPPER = '{fake}'
    VEP_SIF = '{data}/fake.sif'
    VEP_DATA = '{data}/vepdata'
    RUNS = '{tmp_path}/runs'
    CACHE = '{tmp_path}/cache'
    REF = '{REPO}/seqr_ingest/tests/data/refjoin/test_tables'
    TMP = '{tmp_path}/scratch/$USER'
}}
""")
    (project,) = (f'{g}={os.path.join(REPO, p)}' for g, p in CASE['projects'].items())
    cmd = [
        BPIPE, 'run', '-n', '4', '-m', '8000', '-p', 'RUN_ID=bp1', '-p', f'SAMPLE_TYPE={CASE["sample_type"]}',
        '-p', f'PROJECTS={project}', '-p', 'HGMD=true', PIPELINE, str(vcf),
    ]  # fmt: skip
    return tmp_path, run, cmd


def _bpipe(cmd, run):
    p = subprocess.run(cmd, cwd=run, capture_output=True, text=True, timeout=900, check=False)
    assert p.returncode == 0 and 'Pipeline Succeeded' in p.stdout, p.stdout[-4000:] + p.stderr[-2000:]
    return p.stdout


def test_annotate_groovy(setup):
    tmp_path, run, cmd = setup
    _bpipe(cmd, run)
    out = tmp_path / 'runs' / 'bp1'
    assert (out / 'READY').exists()
    report = json.loads((run / 'report.json').read_text())
    assert report['contigs']['chr1']['vep_run'] == 9
    assert json.loads((run / 'work' / 'contigs' / 'chr5.json').read_text()) == {'sites': 0}
    assert not (run / 'work' / 'split').exists()  # finish --keep-state
    d = run_diff.diff_runs(os.path.join(golden.GOLDEN_ROOT, 'vep_synth'), str(out))
    tables = d['tables']
    assert all(not t['column_differences'] for t in tables.values()), run_diff.diff_text(d)
    assert list(tables['new_variants']['type_differences']) == ['populations']  # gnomad_exomes.hom

    # Everything is up to date: a second run runs no command.
    log = (run / 'commandlog.txt').read_text()
    _bpipe(cmd, run)
    rerun = (run / 'commandlog.txt').read_text()[len(log) :]
    assert [x for x in rerun.splitlines() if x.strip() and not x.startswith('#')] == [], rerun

    # Another run ID in the same directory is refused, rather than skipped as up to date.
    other = [x.replace('RUN_ID=bp1', 'RUN_ID=bp2') for x in cmd]
    p = subprocess.run(other, cwd=run, capture_output=True, text=True, timeout=900, check=False)
    assert p.returncode != 0, p.stdout[-4000:]
    assert 'holds run bp1' in p.stdout + p.stderr, p.stdout[-4000:] + p.stderr[-2000:]
    assert not (tmp_path / 'runs' / 'bp2').exists()
