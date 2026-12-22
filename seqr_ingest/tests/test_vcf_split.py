"""vcf_split against the Hail golden runs, plus the cases a golden cannot show (errors)."""

from __future__ import annotations

import gzip
import os
import shutil

import pytest

from seqr_ingest import golden

vcf_split = pytest.importorskip('seqr_ingest.vcf_split')
pytest.importorskip('cyvcf2')

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
SYNTHETIC = os.path.join(REPO, 'seqr_ingest', 'parity', 'synthetic')
CASES = {c['name']: c for c in golden.cases()}


def _split(case: dict, out_dir, vcf: str | None = None, **kwargs):
    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, p)) for g, p in case['projects'].items()]
    return vcf_split.split_vcf(
        os.path.join(REPO, vcf or case['vcf']), projects, case['sample_type'], str(out_dir), **kwargs
    )


@pytest.mark.parametrize('name', sorted(CASES))
def test_matches_golden(name, tmp_path):
    _split(CASES[name], tmp_path)
    assert golden.split_differences(str(tmp_path), name) == []


def test_small_batches_give_the_same_rows(tmp_path):
    _split(CASES['trio_dragen'], tmp_path, batch_rows=2)
    assert golden.split_differences(str(tmp_path), 'trio_dragen') == []


def test_clair3_af_declaration_is_ignored(tmp_path):
    """Hail cannot read the raw file (FORMAT/AF Number=1 with two values); the split must give
    the golden made from the same file with FORMAT/AF removed."""
    summary = _split(CASES['lrs_clair3'], tmp_path, vcf='seqr_ingest/parity/synthetic/lrs_clair3.raw.vcf')
    assert golden.split_differences(str(tmp_path), 'lrs_clair3') == []
    assert 'AF' in summary.ignored_format_fields


def test_gzipped_vcf(tmp_path):
    src = os.path.join(REPO, CASES['wes_gatk']['vcf'])
    gz = tmp_path / 'wes_gatk.vcf.gz'
    with open(src, 'rb') as f, gzip.open(gz, 'wb') as g:
        shutil.copyfileobj(f, g)
    _split(CASES['wes_gatk'], tmp_path / 'out', vcf=str(gz))
    assert golden.split_differences(str(tmp_path / 'out'), 'wes_gatk') == []


# Expected values are hl.min_rep's output (Hail 0.2.136), evaluated at chr1:100.
@pytest.mark.parametrize(
    ('ref', 'alt', 'want'),
    [
        ('A', 'G', (100, 'A', 'G')),
        ('CA', 'CAA', (100, 'C', 'CA')),
        ('CAG', 'CTG', (101, 'A', 'T')),
        ('GATT', 'GAT', (101, 'AT', 'A')),
        ('AAAC', 'AAGC', (102, 'A', 'G')),
        ('TCC', 'T', (100, 'TCC', 'T')),
        ('CAG', 'CAA', (102, 'G', 'A')),
        ('ATTT', 'ATT', (100, 'AT', 'A')),
        ('AT', 'ATT', (100, 'A', 'AT')),
        ('GAC', 'GC', (100, 'GA', 'G')),
        ('ACGT', 'AGGT', (101, 'C', 'G')),
    ],
)
def test_min_rep(ref, alt, want):
    assert vcf_split.min_rep(100, ref, alt) == want


def _write_vcf(path, body: list[str], formats=('GT', 'AD', 'GQ'), gq_type='Integer', samples=('S1',)):
    decl = {
        'GT': '##FORMAT=<ID=GT,Number=1,Type=String,Description="">',
        'AD': '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">',
        'GQ': f'##FORMAT=<ID=GQ,Number=1,Type={gq_type},Description="">',
    }
    lines = ['##fileformat=VCFv4.2', '##contig=<ID=chr1,length=248956422>', '##contig=<ID=chr2,length=242193529>']
    lines += [decl[f] for f in formats]
    lines.append('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]))
    lines += ['\t'.join(r.split()) for r in body]
    path.write_text('\n'.join(lines) + '\n')
    return str(path)


def _ped(path, rows: list[tuple[str, str]]):
    path.write_text(
        'Project_GUID\tFamily_GUID\tFamily_ID\tIndividual_ID\tPaternal_ID\tMaternal_ID\tSex\n'
        + ''.join(f'P1\t{fam}\t{fam}\t{ind}\t\t\tF\n' for fam, ind in rows)
    )
    return vcf_split.read_pedigree('P1', str(path))


def test_unsorted_vcf_is_rejected(tmp_path):
    vcf = _write_vcf(
        tmp_path / 'u.vcf',
        ['chr1 200 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30', 'chr1 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30'],
    )
    with pytest.raises(vcf_split.VcfSplitError, match='not sorted'):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S1')])], 'WES', str(tmp_path / 'o'))


def test_contig_block_repeated_is_rejected(tmp_path):
    vcf = _write_vcf(
        tmp_path / 'u.vcf',
        [
            'chr1 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30',
            'chr2 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30',
            'chr1 300 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30',
        ],
    )
    with pytest.raises(vcf_split.VcfSplitError, match='not sorted'):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S1')])], 'WES', str(tmp_path / 'o'))


@pytest.mark.parametrize(
    ('kwargs', 'match'),
    [
        ({'formats': ('GT', 'GQ')}, 'missing a required field: AD'),
        ({'formats': ('GT', 'AD')}, 'missing a required field: GQ'),
        ({'gq_type': 'Float'}, 'GQ is declared Float'),
    ],
)
def test_used_fields_must_be_declared_right(tmp_path, kwargs, match):
    vcf = _write_vcf(tmp_path / 'h.vcf', ['chr1 100 . A G 50 PASS . GT 0/1'], **kwargs)
    with pytest.raises(vcf_split.VcfSplitError, match=match):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S1')])], 'WES', str(tmp_path / 'o'))


def test_gq_with_two_values_is_rejected(tmp_path):
    vcf = _write_vcf(tmp_path / 'g.vcf', ['chr1 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30,31'])
    with pytest.raises(vcf_split.VcfSplitError, match='GQ has 2 values'):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S1')])], 'WES', str(tmp_path / 'o'))


def test_short_ad_on_multiallelic_is_rejected(tmp_path):
    vcf = _write_vcf(tmp_path / 'a.vcf', ['chr1 100 . A G,T 50 PASS . GT:AD:GQ 1/2:5,5:30'])
    with pytest.raises(vcf_split.VcfSplitError, match='AD has 2 values for 3 alleles'):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S1')])], 'WES', str(tmp_path / 'o'))


def test_family_with_missing_sample_is_skipped(tmp_path):
    vcf = _write_vcf(
        tmp_path / 'm.vcf', ['chr1 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30 0/1:5,5:30'], samples=('S1', 'S2')
    )
    project = _ped(tmp_path / 'p.tsv', [('f1', 'S1'), ('f2', 'S2'), ('f2', 'S3')])
    summary = vcf_split.split_vcf(vcf, [project], 'WES', str(tmp_path / 'o'))
    assert summary.family_samples == {'f1': ['S1']}
    assert summary.missing_samples == {'P1': {'f2': ['S3']}}
    assert summary.failed_families == {'f2': ['S2', 'S3']}
    _, entries = golden.split_rows(str(tmp_path / 'o'))
    assert [e['family_guid'] for e in entries] == ['f1']


def test_no_loadable_family_is_an_error(tmp_path):
    vcf = _write_vcf(tmp_path / 'n.vcf', ['chr1 100 . A G 50 PASS . GT:AD:GQ 0/1:5,5:30'])
    with pytest.raises(vcf_split.VcfSplitError, match='All families failed'):
        vcf_split.split_vcf(vcf, [_ped(tmp_path / 'p.tsv', [('f1', 'S9')])], 'WES', str(tmp_path / 'o'))


def test_duplicate_vcf_id_in_pedigree_is_rejected(tmp_path):
    p = tmp_path / 'p.tsv'
    p.write_text(
        'Project_GUID\tFamily_GUID\tFamily_ID\tIndividual_ID\tPaternal_ID\tMaternal_ID\tSex\tVCF_ID\n'
        'P1\tf1\tf1\tA\t\t\tF\tV1\nP1\tf1\tf1\tB\t\t\tF\tV1\n'
    )
    with pytest.raises(vcf_split.VcfSplitError, match='more than one individual'):
        vcf_split.read_pedigree('P1', str(p))
