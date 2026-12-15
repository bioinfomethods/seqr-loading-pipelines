"""The parity harness itself: the committed golden runs, and that a comparison against them
catches a real difference and ignores only the mocked columns."""

from __future__ import annotations

import os
import shutil

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pytest

from seqr_ingest import golden
from seqr_ingest.run_dir import inspect_run, parquet_files


def _rewrite(run_dir: str, table: str, change) -> None:
    """Apply change(pyarrow.Table) -> Table to a run directory's table, in place."""
    for f in parquet_files(os.path.join(run_dir, f'{table}.parquet')):
        pq.write_table(change(pq.read_table(f)), f)


def test_every_case_has_a_golden_run():
    for case in golden.cases():
        assert os.path.isfile(os.path.join(case['golden'], 'metadata.json')), case['name']
        assert os.path.isfile(case['vcf']) or not os.path.isdir('v03_pipeline'), case['vcf']


@pytest.mark.parametrize('case', [c['name'] for c in golden.cases()])
def test_golden_runs_are_consistent(case):
    findings = {f['code']: f['level'] for f in inspect_run(os.path.join(golden.GOLDEN_ROOT, case))['findings']}
    assert findings.get('entries_covered') == 'pass'
    assert 'fail' not in findings.values()


@pytest.mark.parametrize('case', [c['name'] for c in golden.cases()])
def test_a_golden_run_matches_itself(case):
    golden.assert_matches_golden(os.path.join(golden.GOLDEN_ROOT, case), case, ignore=())


def test_a_changed_genotype_is_caught(tmp_path):
    case = golden.cases()[0]['name']
    run = str(tmp_path / 'run')
    shutil.copytree(os.path.join(golden.GOLDEN_ROOT, case), run)

    def bump_first_gq(t: pa.Table) -> pa.Table:
        calls = t.column('calls').to_pylist()
        calls[0][0]['gq'] = (calls[0][0]['gq'] or 0) + 1
        return t.set_column(t.schema.get_field_index('calls'), 'calls',
                            pa.array(calls, type=t.schema.field('calls').type))

    _rewrite(run, 'new_entries', bump_first_gq)
    report = golden.compare_to_golden(run, case)
    assert not report['identical']
    assert report['tables']['new_entries']['column_differences']['calls']['rows'] == 1


def test_a_mocked_column_is_ignored_and_others_are_not(tmp_path):
    case = golden.cases()[0]['name']
    run = str(tmp_path / 'run')
    shutil.copytree(os.path.join(golden.GOLDEN_ROOT, case), run)
    # geneIds comes from (mock) VEP: a golden comparison leaves it out.
    _rewrite(run, 'new_entries', lambda t: t.set_column(
        t.schema.get_field_index('geneIds'), 'geneIds',
        pa.array([['ENSG_OTHER']] * t.num_rows, type=t.schema.field('geneIds').type)))
    golden.assert_matches_golden(run, case)
    # ...but not when nothing is ignored.
    assert not golden.compare_to_golden(run, case, ignore=())['identical']
    # rsid is a real field.
    _rewrite(run, 'new_variants', lambda t: t.set_column(
        t.schema.get_field_index('rsid'), 'rsid', pc.binary_join_element_wise(
            pc.fill_null(t.column('rsid'), ''), pa.scalar('x'), '')))
    with pytest.raises(AssertionError, match='rsid'):
        golden.assert_matches_golden(run, case)
