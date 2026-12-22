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


def _indexed(vcf: str, tmp_path, csi: bool = False) -> str:
    """A bgzipped, indexed copy of vcf (needs htslib's bgzip and tabix)."""
    import subprocess

    if not (shutil.which('bgzip') and shutil.which('tabix')):
        pytest.skip('bgzip/tabix not installed')
    out = str(tmp_path / (os.path.basename(vcf) + '.gz'))
    with open(vcf, 'rb') as src, open(out, 'wb') as dst:
        subprocess.run(['bgzip', '-c'], stdin=src, stdout=dst, check=True)
    subprocess.run(['tabix', *(['-C'] if csi else []), '-p', 'vcf', out], check=True)
    return out


# wes_gatk mixes '1' and 'chr1' rows in one block, which no index allows.
@pytest.mark.parametrize('name', sorted(set(CASES) - {'wes_gatk'}))
def test_parallel_split_gives_the_same_files(name, tmp_path):
    import dataclasses

    import pyarrow.parquet as pq

    case = CASES[name]
    vcf = _indexed(os.path.join(REPO, case['vcf']), tmp_path, csi=name == 'edge_ploidy')
    serial = _split(case, tmp_path / 'serial', vcf=vcf)
    parallel = _split(case, tmp_path / 'parallel', vcf=vcf, workers=4, batch_rows=3)
    assert dataclasses.asdict(parallel) == dataclasses.asdict(serial)
    for f in ('sites.parquet', 'entries.parquet'):
        assert pq.read_table(tmp_path / 'parallel' / f).equals(pq.read_table(tmp_path / 'serial' / f)), f
    assert sorted(os.listdir(tmp_path / 'parallel')) == ['entries.parquet', 'sites.parquet']
    assert golden.split_differences(str(tmp_path / 'parallel'), name) == []


def test_parallel_split_without_an_index_reads_in_one_pass(tmp_path):
    case = CASES['wes_gatk']
    _split(case, tmp_path, workers=4)
    assert golden.split_differences(str(tmp_path), 'wes_gatk') == []


def test_parallel_split_reads_1_and_chr1_as_one_contig(tmp_path):
    """Separate '1' and 'chr1' blocks are both chr1: rejected as unsorted, as in one pass."""
    case = CASES['wes_gatk']
    src = os.path.join(REPO, case['vcf'])
    with open(src) as fh:
        lines = fh.read().splitlines()
    header = [x for x in lines if x.startswith('#')]
    body = [x for x in lines if not x.startswith('#') and x.split('\t')[0] in ('1', 'chr1')]
    body.sort(key=lambda x: (x.split('\t')[0] != '1', int(x.split('\t')[1])))
    plain = tmp_path / 'two_blocks.vcf'
    plain.write_text('\n'.join(header + body) + '\n')
    vcf = _indexed(str(plain), tmp_path)
    for workers in (1, 4):
        with pytest.raises(vcf_split.VcfSplitError, match='not sorted'):
            _split(case, tmp_path / str(workers), vcf=vcf, workers=workers)


def test_parallel_split_counts_contigs_seqr_does_not_load(tmp_path):
    """wes_gatk with its one '1' row renamed 'chr1' (so it can be indexed): an alt contig and MT,
    read by one task and dropped, are counted as in one pass."""
    import dataclasses

    import pyarrow.parquet as pq

    case = CASES['wes_gatk']
    with open(os.path.join(REPO, case['vcf'])) as fh:
        text = fh.read().replace('\n1\t1009000\t', '\nchr1\t1009000\t')
    plain = tmp_path / 'wes_gatk_chr.vcf'
    plain.write_text(text)
    vcf = _indexed(str(plain), tmp_path)
    serial = _split(case, tmp_path / 'serial', vcf=vcf)
    parallel = _split(case, tmp_path / 'parallel', vcf=vcf, workers=3)
    assert serial.dropped['contig'] == 2
    assert dataclasses.asdict(parallel) == dataclasses.asdict(serial)
    for f in ('sites.parquet', 'entries.parquet'):
        assert pq.read_table(tmp_path / 'parallel' / f).equals(pq.read_table(tmp_path / 'serial' / f)), f
