"""End to end: every golden case through pipeline.annotate_vcf (split, both cache levels, VEP,
transform, refjoin, liftover, assemble) must give the golden run directory, apart from what the
golden run mocked. A second run of the same VCF must come entirely from the cache and give the
same run."""

from __future__ import annotations

import gzip
import json
import os
import sys

import pytest

from seqr_ingest import assemble, golden, pipeline, run_diff, vep_runner

pytest.importorskip('cyvcf2')
pq = pytest.importorskip('pyarrow.parquet')

HERE = os.path.dirname(__file__)
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
CONFIG = os.path.join(REPO, 'v03_pipeline', 'var', 'vep', 'GRCh38', 'vep-GRCh38.json')
FAKE_VEP = os.path.join(REPO, 'seqr_ingest', 'parity', 'fake_vep.py')
REF = os.path.join(HERE, 'data', 'refjoin')
CASES = {c['name']: c for c in golden.cases()}
REF_FIXTURE = {'refjoin_synth': 'synthetic'}


def _json(path):
    with open(path) as fh:
        return json.load(fh)


def _vep_for(case):
    """A stand-in for VEP: the fixture's records where the golden had one, else no records
    (the golden run mocked VEP, and its VEP columns are not compared)."""
    if case['vep_fixture']:
        cfg = vep_runner.VepConfig.load(CONFIG)
        cfg.command = [sys.executable, FAKE_VEP, os.path.join(REPO, case['vep_fixture'])]
        cfg.env = {}
        return lambda sites, out: vep_runner.run_vep(cfg, sites, out, chunk_size=4)

    def none(sites, out):
        with gzip.open(out, 'wt') as fh:
            for s in sites:
                fh.write(json.dumps({'variantId': s['variantId'], 'vep': None}) + '\n')

    return none


def _settings(tmp_path, case_name):
    return pipeline.Settings(
        runs_root=str(tmp_path / 'runs'),
        cache_root=str(tmp_path / 'cache'),
        ref_root=os.path.join(REF, REF_FIXTURE.get(case_name, 'test_tables')),
        vep_config=CONFIG,
        work_dir=str(tmp_path / 'work'),
        include_hgmd=True,  # the golden runs join HGMD
        io_threads=4,
    )


def _annotate(case, settings, run_id):
    projects = {g: os.path.join(REPO, p) for g, p in case['projects'].items()}
    return pipeline.annotate_vcf(
        os.path.join(REPO, case['vcf']),
        projects,
        case['sample_type'],
        run_id,
        settings,
        run_vep=_vep_for(case),
        log=lambda _m: None,
    )


@pytest.mark.parametrize('name', sorted(CASES))
def test_matches_golden_then_all_cached(name, tmp_path):
    case = CASES[name]
    settings = _settings(tmp_path, name)
    first = _annotate(case, settings, 'run1')
    run1 = first['run_dir']
    assert os.path.exists(os.path.join(run1, assemble.READY))
    # The golden's reference tables are the ones the pipeline joins here, so those columns are
    # compared too; only what else the golden mocked (VEP without a fixture, CAIDs) is not.
    mocked = _json(os.path.join(golden.GOLDEN_ROOT, name, 'golden.json'))['mocked']
    ignore = [c for m in mocked if m != 'reference_datasets' for c in run_diff.MOCKED_COLUMNS[m]]
    report = golden.compare_to_golden(run1, name, ignore=ignore)
    # refjoin_synth: Hail's interval join picks SCREEN matches in an order of its own (see refjoin)
    known = {'refjoin_synth': {'new_variants': {'screenRegionType': 2}}}.get(name, {})
    for t, tr in report['tables'].items():
        diffs = {c: d.get('rows') for c, d in tr.get('column_differences', {}).items()}
        assert diffs == known.get(t, {}), (t, run_diff.diff_text(report))
        assert not tr.get('error') and not tr['only_in_a'] and not tr['only_in_b'], run_diff.diff_text(report)
        assert not tr['only_in_a_columns'] and not tr['only_in_b_columns']
        assert set(tr['type_differences']) <= ({'populations'} if t == 'new_variants' else set())
    _only_known_type_difference(run1, name)
    meta = _json(os.path.join(run1, 'metadata.json'))
    want = _json(os.path.join(golden.GOLDEN_ROOT, name, 'metadata.json'))
    assert meta['family_samples'] == want['family_samples']
    assert meta['failed_family_samples']['missing_samples'] == want['failed_family_samples']['missing_samples']
    assert (meta['run_contract'], meta['sample_type'], meta['project_guids']) == (
        2,
        want['sample_type'],
        want['project_guids'],
    )

    second = _annotate(case, settings, 'run2')
    for contig, st in second['contigs'].items():
        assert st['annotation_hits'] == st['sites'] and 'vep_run' not in st, (contig, st)
    again = run_diff.diff_runs(run1, second['run_dir'])
    assert again['identical'], run_diff.diff_text(again)


def _only_known_type_difference(run_dir, name):
    """The pinned schemas (a real MCRI run, with the real reference tables) have
    populations.gnomad_exomes.hom int64; the goldens' test table has Hom int32. That is the one
    type the run may differ from its golden in."""
    got = pq.read_table(os.path.join(run_dir, 'new_variants.parquet')).schema.field('populations').type
    want = (
        pq.read_table(os.path.join(golden.GOLDEN_ROOT, name, 'new_variants.parquet')).schema.field('populations').type
    )
    for g, w in zip(got, want, strict=True):
        if g.name == 'gnomad_exomes':
            assert [(f.name, str(f.type)) for f in g.type if f.name != 'hom'] == [
                (f.name, str(f.type)) for f in w.type if f.name != 'hom'
            ]
            assert (str(g.type.field('hom').type), str(w.type.field('hom').type)) == ('int64', 'int32')
        else:
            assert g == w, g.name


def test_vep_level_spares_vep_when_annotation_version_changes(tmp_path):
    """A new reference version is a new annotation_version: rows are rebuilt from cached VEP
    output, and VEP does not run."""
    case = CASES['vep_synth']
    settings = _settings(tmp_path, 'vep_synth')
    _annotate(case, settings, 'run1')
    settings.include_hgmd = False  # changes annotation_version, not vep_version
    second = _annotate(case, settings, 'run2')
    st = second['contigs']['chr1']
    assert st['annotation_hits'] == 0 and st['vep_hits'] == st['sites'] and st['vep_run'] == 0
    assert set(st['timing']) == {
        'read_split',
        'annotation_lookup',
        'vep_lookup',
        'vep_transform',
        'refjoin',
        'liftover',
        'annotation_publish',
        'assemble',
    }  # no VEP ran, so no 'vep' or 'vep_publish'


def test_runs_are_never_rewritten(tmp_path):
    case = CASES['vep_synth']
    settings = _settings(tmp_path, 'vep_synth')
    _annotate(case, settings, 'run1')
    with pytest.raises(assemble.AssembleError, match='never rewritten'):
        _annotate(case, settings, 'run1')


def test_a_site_without_annotation_fails(tmp_path):
    case = CASES['vep_synth']
    settings = _settings(tmp_path, 'vep_synth')
    first = _annotate(case, settings, 'run1')
    split = tmp_path / 'split'
    from seqr_ingest import vcf_split

    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, p)) for g, p in case['projects'].items()]
    vcf_split.split_vcf(os.path.join(REPO, case['vcf']), projects, case['sample_type'], str(split))
    sites, entries = assemble.read_contig(str(split / 'sites.parquet'), str(split / 'entries.parquet'), 'chr1')
    rows = pq.read_table(os.path.join(first['run_dir'], 'new_variants.parquet'))
    part = tmp_path / 'one.parquet'
    from seqr_ingest.variant_cache import VariantCache

    cache = VariantCache(settings.cache_root, 'annotation', first['versions']['annotation_version'])
    hits, _ = cache.lookup(rows['variantId'].slice(1))
    pq.write_table(hits, part)
    with pytest.raises(assemble.AssembleError, match='1 sites have no annotation row'):
        assemble.assemble_contig(sites, entries, [str(part)], 'chr1', str(tmp_path / 'staging'))


def test_contigs_in_parallel_give_the_same_run(tmp_path):
    case = CASES['wes_gatk']  # four contigs
    runs = {}
    for n in (1, 4):
        settings = _settings(tmp_path / str(n), 'wes_gatk')
        settings.contig_workers = n
        runs[n] = _annotate(case, settings, f'run{n}')
    assert list(runs[4]['contigs']) == list(runs[1]['contigs']) == ['chr1', 'chrX', 'chrY', 'chrM']
    d = run_diff.diff_runs(runs[1]['run_dir'], runs[4]['run_dir'])
    assert d['identical'], run_diff.diff_text(d)


def test_a_failing_contig_fails_a_parallel_run(tmp_path):
    case = CASES['wes_gatk']
    settings = _settings(tmp_path, 'wes_gatk')
    settings.contig_workers = 4
    good = _vep_for(case)

    def fail_on_x(sites, out):
        if sites[0]['chrom'] == 'X':
            raise vep_runner.VepRunError('boom on X')
        return good(sites, out)

    projects = {g: os.path.join(REPO, p) for g, p in case['projects'].items()}
    with pytest.raises(vep_runner.VepRunError, match='boom on X'):
        pipeline.annotate_vcf(
            os.path.join(REPO, case['vcf']),
            projects,
            case['sample_type'],
            'run1',
            settings,
            run_vep=fail_on_x,
            log=lambda _m: None,
        )
    assert not os.path.exists(os.path.join(settings.runs_root, 'run1'))


def test_parallel_contigs_are_logged_as_they_finish(tmp_path):
    """chr1's VEP is slow: the other contigs are logged before it, not all at the end."""
    import time

    case = CASES['wes_gatk']
    settings = _settings(tmp_path, 'wes_gatk')
    settings.contig_workers = 4
    good = _vep_for(case)

    def slow_chr1(sites, out):
        if sites[0]['chrom'] == '1':
            time.sleep(3)
        return good(sites, out)

    logged = []
    projects = {g: os.path.join(REPO, p) for g, p in case['projects'].items()}
    pipeline.annotate_vcf(
        os.path.join(REPO, case['vcf']),
        projects,
        case['sample_type'],
        'run1',
        settings,
        run_vep=slow_chr1,
        log=lambda m: logged.append((time.monotonic(), m.split(':')[0])),
    )
    at = {name: t for t, name in logged}
    assert all(at['chr1'] - at[c] > 2 for c in ('chrX', 'chrY', 'chrM')), logged


def test_diff_fields_breaks_a_column_down_by_field(tmp_path):
    """The golden vep_synth run against one without VEP records: transcript fields differ,
    lined up by transcriptId."""
    case = dict(CASES['vep_synth'], vep_fixture=None)
    run = _annotate(case, _settings(tmp_path, 'vep_synth'), 'novep')['run_dir']
    rep = run_diff.field_differences(
        os.path.join(golden.GOLDEN_ROOT, 'vep_synth'), run, 'new_transcripts.transcripts', max_examples=1
    )
    assert rep['rows_examined'] == 8
    biotype = rep['fields']['transcripts[].biotype']
    assert biotype['rows'] == 6
    assert biotype['examples'][0]['path'].startswith('transcripts[ENST')
    assert biotype['examples'][0]['b'] == '(absent)'
    same = run_diff.field_differences(run, run, 'new_variants.rsid')
    assert (same['rows_examined'], same['fields']) == (0, {})


def test_stages_give_the_same_run_as_annotate(tmp_path):
    """prepare, each contig on its own (as separate jobs would, with their own scratch), then
    finish: the same run as annotate_vcf. finish refuses while a contig is missing, and a contig
    the VCF has no sites on is recorded as done."""
    case = CASES['wes_gatk']
    projects = {g: os.path.join(REPO, p) for g, p in case['projects'].items()}
    whole = _annotate(case, _settings(tmp_path / 'whole', 'wes_gatk'), 'run1')

    settings = _settings(tmp_path / 'staged', 'wes_gatk')
    work = str(tmp_path / 'staged' / 'runs' / '.work' / 'run1')
    state = pipeline.prepare(
        os.path.join(REPO, case['vcf']), projects, case['sample_type'], 'run1', settings, work, log=lambda _m: None
    )
    assert list(state['contigs']) == ['chr1', 'chrX', 'chrY', 'chrM']
    run_vep = _vep_for(case)
    for i, contig in enumerate(state['contigs']):
        pipeline.annotate_contig(work, contig, tmp=str(tmp_path / f'node{i}'), run_vep=run_vep)
        if contig == 'chrX':
            with pytest.raises(assemble.AssembleError, match='not annotated yet: chrY, chrM'):
                pipeline.finish(work)
    assert pipeline.annotate_contig(work, 'chr5', run_vep=run_vep) == {'sites': 0}
    staged = pipeline.finish(work)
    assert not os.path.exists(work)
    assert list(staged['contigs']) == list(whole['contigs'])
    d = run_diff.diff_runs(whole['run_dir'], staged['run_dir'])
    assert d['identical'], run_diff.diff_text(d)
    assert _json(os.path.join(staged['run_dir'], 'metadata.json')) == _json(
        os.path.join(whole['run_dir'], 'metadata.json')
    )


def test_stage_commands(tmp_path):
    """The three CLI stages, with VEP answered from the case's fixture through a VEP config."""
    import subprocess

    case = CASES['vep_synth']
    cfg = _json(CONFIG)
    cfg['command'] = [sys.executable, FAKE_VEP, os.path.join(REPO, case['vep_fixture'])]
    cfg['env'] = {}
    vep_config = tmp_path / 'vep.json'
    vep_config.write_text(json.dumps(cfg))
    runs, work = tmp_path / 'runs', tmp_path / 'runs' / '.work' / 'r1'
    project = [x for g, p in case['projects'].items() for x in ('--project', f'{g}={os.path.join(REPO, p)}')]

    def cli(*args):
        p = subprocess.run(
            [sys.executable, '-m', 'seqr_ingest.cli', *args], capture_output=True, text=True, check=False
        )
        assert p.returncode == 0, p.stderr
        return p.stdout.strip()

    contigs = cli(
        'prepare', '--vcf', os.path.join(REPO, case['vcf']), *project, '--sample-type', case['sample_type'],
        '--run-id', 'r1', '--runs', str(runs), '--cache', str(tmp_path / 'cache'),
        '--ref', os.path.join(REF, 'test_tables'), '--vep-config', str(vep_config), '--hgmd', '--work', str(work),
    )  # fmt: skip
    assert contigs == 'chr1'
    out = cli('annotate-contig', '--work', str(work), '--contig', 'chr1', '--tmp', str(tmp_path / 'node'))
    assert json.loads(out.split(': ', 1)[1])['vep_run'] == 9
    assert cli('finish', '--work', str(work), '--json', str(tmp_path / 'report.json')) == str(runs / 'r1')
    assert os.path.exists(runs / 'r1' / 'READY')
    assert _json(tmp_path / 'report.json')['contigs']['chr1']['sites'] == 9
