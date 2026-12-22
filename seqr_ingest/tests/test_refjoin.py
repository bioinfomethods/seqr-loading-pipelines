"""refjoin: the reference-data columns of every golden run, from the parquet export of the same
reference tables (tests/data/refjoin, made by parity/make_refjoin_fixtures.sh with the real
export script)."""

from __future__ import annotations

import math
import os
import shutil

import pytest

from seqr_ingest import golden, refjoin, refstore, vcf_split

pa = pytest.importorskip('pyarrow')
pq = pytest.importorskip('pyarrow.parquet')

DATA = os.path.join(os.path.dirname(__file__), 'data', 'refjoin')
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
# refjoin_synth was made with the synthetic tables; every other golden with the test tables.
FIXTURE = {'refjoin_synth': 'synthetic'}

# Where Hail's answer depends on its interval join's internal order (see refjoin's docstring):
# these variants match SCREEN intervals with different region types, and Hail returned one that is
# not the first in table order. refjoin must flag them; it gives the table-order answer.
HAIL_ORDER_ARTIFACTS = {
    'refjoin_synth': {
        ('2-3100-A-G', 'screenRegionType'): ('PLS', 'pELS'),  # (refjoin, Hail)
        ('2-3101-A-G', 'screenRegionType'): ('PLS', 'pELS'),
    },
}


def _norm(v):
    """NaN compares equal to NaN."""
    if isinstance(v, float) and math.isnan(v):
        return 'NaN'
    if isinstance(v, dict):
        return {k: _norm(x) for k, x in v.items()}
    return v


def _split(case: dict, tmp_path) -> str:
    out = tmp_path / 'split'
    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, ped)) for g, ped in case['projects'].items()]
    vcf_split.split_vcf(os.path.join(REPO, case['vcf']), projects, case['sample_type'], str(out))
    return str(out / 'sites.parquet')


@pytest.fixture(scope='session')
def compacted(tmp_path_factory):
    """The fixtures compacted (refstore.compact) with one row per row group, so lookups cross
    row-group boundaries everywhere."""
    out = tmp_path_factory.mktemp('compacted')
    for name in ('test_tables', 'synthetic'):
        refstore.compact(os.path.join(DATA, name), str(out / name), row_group_rows=1)
    return str(out)


@pytest.mark.parametrize('layout', ['export', 'compacted'])
@pytest.mark.parametrize('case', [c['name'] for c in golden.cases()])
def test_matches_golden(case, layout, tmp_path, request):
    """vcf_split -> refjoin gives the golden run's hgmd, screenRegionType, predictions,
    populations and is_gnomad_gt_5_percent, apart from the known Hail order artifacts, from the
    export as written and compacted."""
    c = next(x for x in golden.cases() if x['name'] == case)
    sites = _split(c, tmp_path)
    out = tmp_path / 'refjoin.parquet'
    root = DATA if layout == 'export' else request.getfixturevalue('compacted')
    # The golden runs join HGMD (ACCESS_PRIVATE_REFERENCE_DATASETS is on in hail_golden.py).
    stats = refjoin.refjoin_file(sites, os.path.join(root, FIXTURE.get(case, 'test_tables')), str(out), True)
    got = {r['variantId']: r for r in pq.read_table(out).to_pylist()}
    gold = golden.golden_refjoin(case)
    assert set(got) == set(gold)
    assert stats['variants'] == len(gold)

    diffs = {}
    for vid, want in gold.items():
        for col, value in want.items():
            if col == 'is_gnomad_gt_5_percent' and value is None:
                continue  # no entries for this variant in the golden run
            if _norm(got[vid][col]) != _norm(value):
                diffs[(vid, col)] = (got[vid][col], value)
    assert diffs == HAIL_ORDER_ARTIFACTS.get(case, {})
    flagged = {v for vs in stats['order_dependent_examples'].values() for v in vs}
    assert {vid for vid, _col in diffs} <= flagged


def test_synthetic_rules(tmp_path):
    """The rules the synthetic tables exist for, spelled out (the golden test covers them too)."""
    c = next(x for x in golden.cases() if x['name'] == 'refjoin_synth')
    out = tmp_path / 'refjoin.parquet'
    stats = refjoin.refjoin_file(_split(c, tmp_path), os.path.join(DATA, 'synthetic'), str(out), True)
    got = {r['variantId']: r for r in pq.read_table(out).to_pylist()}
    pops = got['1-1200300-G-A']['populations']
    # no row: the population is missing as a whole; a row of missing fields: a struct of them
    assert pops['exac'] is None
    assert pops['gnomad_genomes'] == {'ac': None, 'af': None, 'an': None, 'filter_af': None, 'hemi': None, 'hom': None}
    # 5%: float32 0.05 is above 0.05 as a double; missing and NaN are false
    gt5 = {v: r['is_gnomad_gt_5_percent'] for v, r in got.items()}
    assert gt5['1-1200100-A-G'] and gt5['1-1200200-C-T']
    assert not gt5['1-1200300-G-A'] and not gt5['1-1200400-T-C'] and not gt5['1-1200700-AT-A']
    # exact alleles only: multi-allelic reference rows and other alts never match
    assert got['1-1200500-A-C']['predictions']['eigen'] is None
    assert got['1-1201000-T-A']['predictions']['cadd'] is None
    assert got['1-1200600-A-G']['predictions']['cadd'] == 12.0
    assert got['1-1200600-A-T']['predictions']['cadd'] is None
    # dbNSFP's chrM rows were filtered in the export; Eigen's were not
    assert got['M-3000-A-G']['predictions']['cadd'] is None
    assert got['M-3000-A-G']['predictions']['eigen'] == 1.25
    # enum ids missing
    assert got['1-1200800-C-G']['hgmd'] == {'accession': 'CM000003', 'classification': None}
    assert got['1-1200800-C-G']['predictions']['mut_tester'] is None
    # intervals: half-open edges, first non-empty SCREEN match, first defined z_score (NaN is)
    screen = {v: r['screenRegionType'] for v, r in got.items() if v.startswith('2-')}
    z = {v: r['predictions']['gnomad_noncoding'] for v, r in got.items() if v.startswith('2-')}
    assert screen['2-2999-A-G'] is None and screen['2-3601-A-G'] is None
    assert screen['2-3000-A-G'] == 'CTCF-only' and z['2-3000-A-G'] is None
    assert screen['2-3455-A-G'] == 'low-DNase'
    assert screen['2-3600-A-G'] == 'CTCF-bound' and z['2-3600-A-G'] == 0.0
    assert math.isnan(z['2-3055-A-G'])
    assert z['2-3100-A-G'] == 1.5
    assert stats['order_dependent'] == {'screen': 4, 'gnomad_non_coding_constraint': 3}


def test_hgmd_off_by_default(tmp_path):
    """MCRI's runs do not join HGMD: it is missing even where the export has a row."""
    c = next(x for x in golden.cases() if x['name'] == '1kg30_wgs')
    out = tmp_path / 'refjoin.parquet'
    stats = refjoin.refjoin_file(_split(c, tmp_path), os.path.join(DATA, 'test_tables'), str(out))
    rows = pq.read_table(out).to_pylist()
    assert all(r['hgmd'] is None for r in rows)
    assert 'hgmd' not in stats['versions']
    assert next(r for r in rows if r['variantId'] == '1-871269-A-C')['predictions']['cadd'] == 2.0


def _sites(rows):
    return pa.Table.from_pylist(
        [dict(zip(('variantId', 'chrom', 'pos', 'ref', 'alt'), r, strict=True)) for r in rows],
        pa.schema(
            [
                ('variantId', pa.string()),
                ('chrom', pa.string()),
                ('pos', pa.int32()),
                ('ref', pa.string()),
                ('alt', pa.string()),
            ]
        ),
    )


def test_schema_order_and_empty_input():
    export = refjoin.find_export(os.path.join(DATA, 'synthetic'))
    sites = _sites([('2-3000-A-G', '2', 3000, 'A', 'G'), ('1-1200100-A-G', '1', 1200100, 'A', 'G')])
    tbl, _ = refjoin.annotate(sites, export)
    assert tbl.schema == refjoin.columns_schema()
    assert tbl.column('variantId').to_pylist() == ['2-3000-A-G', '1-1200100-A-G']  # input order
    empty, stats = refjoin.annotate(_sites([]), export)
    assert empty.num_rows == 0 and empty.schema == refjoin.columns_schema()
    assert stats['variants'] == 0


def test_find_export_errors(tmp_path):
    root = tmp_path / 'export'
    shutil.copytree(os.path.join(DATA, 'test_tables'), root)
    shutil.rmtree(root / 'topmed')
    with pytest.raises(refjoin.RefJoinError, match='topmed: expected one finished export'):
        refjoin.find_export(str(root))
    shutil.copytree(os.path.join(DATA, 'test_tables', 'topmed'), root / 'topmed')
    shutil.copytree(root / 'topmed' / '1.1', root / 'topmed' / '1.2')
    with pytest.raises(refjoin.RefJoinError, match='found 1.1, 1.2'):
        refjoin.find_export(str(root))
    assert refjoin.find_export(str(root), versions={'topmed': '1.2'})['topmed'][1]['version'] == '1.1'
    # an export left unfinished (no manifest) is not a candidate
    os.remove(root / 'topmed' / '1.2' / 'manifest.json')
    assert refjoin.find_export(str(root))['topmed'][0].endswith('1.1')


def test_duplicate_reference_rows_fail(tmp_path):
    root = tmp_path / 'export'
    shutil.copytree(os.path.join(DATA, 'test_tables'), root)
    part_dir = root / 'eigen' / '1.1' / 'chrom=chr1'
    part = next(p for p in os.listdir(part_dir) if p.endswith('.parquet'))
    shutil.copy(part_dir / part, part_dir / ('copy-' + part))
    sites = _sites([('1-871269-A-C', '1', 871269, 'A', 'C')])
    with pytest.raises(refjoin.RefJoinError, match=r"eigen: more than one row for 1 variants, e.g. \['1-871269-A-C'\]"):
        refjoin.annotate(sites, refjoin.find_export(str(root)))


def test_check_intervals():
    synth = refjoin.check_intervals(os.path.join(DATA, 'synthetic'))
    assert synth['screen'] == {
        'version': '1.0',
        'intervals': 7,
        'missing_interval': 0,
        'empty': 0,
        'overlapping_an_earlier_interval': 4,
    }
    assert synth['gnomad_non_coding_constraint']['overlapping_an_earlier_interval'] == 3
    tt = refjoin.check_intervals(os.path.join(DATA, 'test_tables'))
    assert tt['screen']['overlapping_an_earlier_interval'] == 0
