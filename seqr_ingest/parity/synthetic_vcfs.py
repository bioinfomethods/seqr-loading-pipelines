#!/usr/bin/env python3
"""Write the synthetic parity VCFs and pedigrees under seqr_ingest/parity/synthetic/.

Each row exists to pin down one behaviour of the Hail pipeline; the comment beside it says
which. The output is committed, so regenerate (and then the goldens) only when a case changes:

    python3 seqr_ingest/parity/synthetic_vcfs.py

The inputs are "bare" in the way MCRI's pre-load cleanup leaves VCFs: no INFO, and only
genotype FORMAT fields. The one exception is lrs_clair3.raw.vcf, which keeps Clair3's broken
FORMAT/AF declaration: Hail cannot read it, so the golden is made from lrs_clair3.vcf (the
same file with FORMAT/AF removed) and the new pipeline must give the same result on both.

All data is invented: no positions, alleles or calls come from real samples.
"""

from __future__ import annotations

import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'synthetic')

CONTIGS = {
    'chr1': 248956422,
    'chr2': 242193529,
    'chr3': 198295559,
    'chrX': 156040895,
    'chrY': 57227415,
    'chrM': 16569,
    'chr1_KI270706v1_random': 175055,
}
FILTERS = {
    'LowQual': 'Low quality',
    'VQSRTrancheSNP99.00to99.90': 'VQSR tranche',
    'DRAGENHardQUAL': 'DRAGEN hard filter',
    'RefCall': 'Clair3 reference call',
}
FORMATS = {
    'GT': ('1', 'String', 'Genotype'),
    'AD': ('R', 'Integer', 'Allelic depths'),
    'DP': ('1', 'Integer', 'Read depth'),
    'GQ': ('1', 'Integer', 'Genotype quality'),
    'PL': ('G', 'Integer', 'Phred-scaled genotype likelihoods'),
    'PS': ('1', 'Integer', 'Phase set'),
    # Clair3 declares AF as Number=1, and bcftools norm -m leaves both values on split rows.
    'AF': ('1', 'Float', 'Allele fraction'),
}
LONG_ALT = 'A' + 'C' * 520  # >= 500 bp: the pipeline drops it (MAX_SNV_INDEL_ALLELE_LENGTH)


def _header(fmt: list[str], samples: list[str], contigs: list[str]) -> list[str]:
    lines = ['##fileformat=VCFv4.2']
    lines += [f'##FILTER=<ID={k},Description="{v}">' for k, v in FILTERS.items()]
    for f in fmt:
        number, typ, desc = FORMATS[f]
        lines.append(f'##FORMAT=<ID={f},Number={number},Type={typ},Description="{desc}">')
    lines += [f'##contig=<ID={c},length={CONTIGS[c]}>' for c in contigs]
    lines.append('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]))
    return lines


def _write_vcf(name: str, fmt: list[str], samples: list[str], rows: list[tuple]) -> None:
    """rows: (chrom, pos, id, ref, alt, filter, [sample values...], comment)."""
    contigs = [c for c in CONTIGS if any(r[0] == c for r in rows)]
    lines = _header(fmt, samples, contigs)
    for chrom, pos, vid, ref, alt, filt, calls, _comment in rows:
        assert len(calls) == len(samples), (name, pos)
        lines.append('\t'.join([chrom, str(pos), vid, ref, alt, '50', filt, '.', ':'.join(fmt), *calls]))
    with open(os.path.join(OUT, name), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def _write_pedigree(name: str, project: str, rows: list[tuple], vcf_ids: bool) -> None:
    """rows: (family_guid, individual, father, mother, sex[, vcf_id])."""
    cols = ['Project_GUID', 'Family_GUID', 'Family_ID', 'Individual_ID', 'Paternal_ID', 'Maternal_ID', 'Sex']
    if vcf_ids:
        cols.append('VCF_ID')
    lines = ['\t'.join(cols)]
    for fam, ind, pat, mat, sex, *vcf_id in rows:
        lines.append('\t'.join([project, fam, fam.split('_')[0], ind, pat, mat, sex, *vcf_id]))
    with open(os.path.join(OUT, name), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def wes_gatk() -> None:
    """GATK-like WES, one male sample, renamed through VCF_ID. Sites, filters and depth fields."""
    fmt = ['GT', 'AD', 'DP', 'GQ', 'PL']
    rows = [
        ('chr1', 1001000, 'rs9000001', 'A', 'G', 'PASS', ['0/1:10,8:18:99:200,0,250'], 'het, PASS, rsid'),
        ('chr1', 1002000, '.', 'C', 'T', 'LowQual', ['1/1:0,12:12:36:400,36,0'], 'hom alt, one filter'),
        ('chr1', 1003000, '.', 'G', 'A', '.', ['0/1:5,5:10:40:90,0,90'], 'FILTER missing'),
        ('chr1', 1004000, '.', 'T', 'C', 'PASS', ['0/0:20,0:20:60:0,60,600'], 'hom ref only: variant, no entry'),
        ('chr1', 1005000, '.', 'A', 'T', 'PASS', ['./.:.:.:.:.'], 'no call: dropped'),
        ('chr1', 1006000, '.', 'AT', 'A', 'PASS', ['0/1:.:15:40:80,0,80'], 'AD missing: dp and ab null'),
        ('chr1', 1007000, '.', 'G', 'GTT', 'PASS', ['0/1:0,0:0:3:3,0,30'], 'AD all zero: dp 0, ab null'),
        ('chr1', 1008000, '.', 'C', 'A', 'PASS', ['0/1:7,3:10:.:30,0,99'], 'GQ missing on a call'),
        ('1', 1009000, '.', 'A', 'C', 'PASS', ['0/1:6,6:12:50:99,0,99'], 'contig without chr: recoded'),
        ('chr1', 1010000, '.', 'A', LONG_ALT, 'PASS', ['0/1:4,4:8:20:40,0,40'], 'alt >= 500bp: dropped'),
        (
            'chr1',
            1011000,
            '.',
            'A',
            'G',
            'VQSRTrancheSNP99.00to99.90;LowQual',
            ['0/1:9,9:18:70:99,0,99'],
            'two filters',
        ),
        ('chr1', 1012000, 'rs9000002;rs9000003', 'T', 'G', 'PASS', ['0/1:8,2:10:25:25,0,99'], 'two IDs'),
        ('chr1', 1013000, '.', 'C', 'G', 'PASS', ['0/1:5,.:5:30:30,0,99'], 'AD with a missing element'),
        ('chr1', 1014000, '.', 'G', 'C', 'PASS', ['0/1:5:5:30:30,0,99'], 'AD with one element: ab null'),
        ('chr1', 1015000, '.', 'A', 'G', 'PASS', ['0/1:20000,20000:40000:99:99,0,99'], 'depth capped at 32000'),
        ('chrX', 100000, '.', 'C', 'T', 'PASS', ['0/1:6,7:13:60:99,0,99'], 'chrX PAR1, diploid het'),
        ('chrX', 5000000, '.', 'A', 'G', 'PASS', ['1/1:0,9:9:27:270,27,0'], 'chrX non-PAR, male diploid hom'),
        ('chrX', 5001000, '.', 'G', 'T', 'PASS', ['0/1:8,8:16:50:99,0,99'], 'chrX non-PAR, male het'),
        ('chrY', 3000000, '.', 'C', 'T', 'PASS', ['1/1:0,10:10:30:300,30,0'], 'chrY'),
        ('chrM', 1000, '.', 'A', 'G', 'PASS', ['1/1:0,500:500:99:999,99,0'], 'chrM in an SNV callset'),
        ('chr1_KI270706v1_random', 1000, '.', 'A', 'G', 'PASS', ['0/1:5,5:10:40:40,0,40'], 'alt contig: dropped'),
        ('MT', 2000, '.', 'A', 'G', 'PASS', ['1/1:0,50:50:99:999,99,0'], 'MT: not a GRCh38 contig'),
    ]
    _write_vcf('wes_gatk.vcf', fmt, ['WES_VCF_1'], rows)
    _write_pedigree('wes_gatk.ped.tsv', 'R0901_parity_wes', [('pw1_1', 'PW1_1', '', '', 'M', 'WES_VCF_1')], True)


def trio_dragen() -> None:
    """DRAGEN-like joint call: a trio plus one unrelated sample. Splitting and family filtering."""
    fmt = ['GT', 'AD', 'DP', 'GQ', 'PL', 'PS']
    samples = ['CHILD', 'FATHER', 'MOTHER', 'OTHER']
    pl3 = '300,200,250,150,0,400'
    rows = [
        (
            'chr2',
            2001000,
            '.',
            'A',
            'C,G',
            'PASS',
            [
                f'1/2:0,5,6:11:50:{pl3}:.',
                '0/1:5,5,0:10:45:99,0,99,99,99,99:.',
                '0/2:6,0,4:10:44:99,99,99,0,99,99:.',
                '0/0:10,0,0:10:30:0,30,300,30,300,300:.',
            ],
            'multi-allelic: 1/2 child, 0/2 mother downcodes to 0/0 on C; GQ is kept: PL is never read',
        ),
        (
            'chr2',
            2002000,
            '.',
            'CA',
            'C,CAA',
            'PASS',
            [
                '0/2:4,0,4:8:30:99,99,99,0,99,99:.',
                '0/1:4,4,0:8:30:99,0,99,99,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
            ],
            'multi-allelic indels: second alt min-reps CA>CAA to C>CA',
        ),
        (
            'chr2',
            2003000,
            '.',
            'G',
            'T,*',
            'PASS',
            [
                '0|1:5,5,0:10:40:99,0,99,99,99,99:2003000',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '1|2:0,5,5:10:40:99,99,99,99,0,99:2003000',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
            ],
            'star allele in a multi-allelic row: dropped, T kept; phased calls',
        ),
        (
            'chr2',
            2004000,
            '.',
            'G',
            '*',
            'PASS',
            ['0/1:5,5:10:40:99,0,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.'],
            'bi-allelic star: dropped',
        ),
        (
            'chr2',
            2005000,
            '.',
            'T',
            'C',
            'PASS',
            ['0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.', '0/1:5,5:10:40:99,0,99:.'],
            'only the unrelated sample is non-ref: one family entry',
        ),
        (
            'chr2',
            2006000,
            '.',
            'A',
            'G',
            'PASS',
            ['0/0:9,0:9:27:0,27,99:.', '0/1:5,5:10:41:99,0,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.'],
            'bi-allelic row that the next multi-allelic row duplicates (father het here)',
        ),
        (
            'chr2',
            2006000,
            '.',
            'A',
            'G,T',
            'DRAGENHardQUAL',
            [
                '0/1:5,5,0:10:42:99,0,99,99,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/2:5,0,5:10:43:99,99,99,0,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
            ],
            'duplicate of A>G after splitting (child het here): which row wins',
        ),
        (
            'chr2',
            2007000,
            '.',
            'C',
            'T',
            'PASS',
            ['0/1:5,5:10:44:99,0,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.'],
            'exact duplicate rows, first copy (child het)',
        ),
        (
            'chr2',
            2007000,
            '.',
            'C',
            'T',
            'LowQual',
            ['0/0:9,0:9:27:0,27,99:.', '0/1:5,5:10:45:99,0,99:.', '0/1:5,5:10:46:99,0,99:.', '0/0:9,0:9:27:0,27,99:.'],
            'exact duplicate rows, second copy (both parents het)',
        ),
        (
            'chr2',
            2008000,
            '.',
            'T',
            'A',
            'PASS',
            [
                '1|0:5,5:10:40:99,0,99:2008000',
                '1|1:0,9:9:27:99,27,0:2008000',
                '0|1:5,5:10:40:99,0,99:2008000',
                '0/0:9,0:9:27:0,27,99:.',
            ],
            'phased 1|0, 1|1, 0|1',
        ),
        (
            'chr2',
            2009000,
            '.',
            'G',
            'A,C,T',
            'PASS',
            [
                '1/3:0,4,0,4:8:30:' + ','.join(['99'] * 10) + ':.',
                '0/0:9,0,0,0:9:27:' + ','.join(['0'] + ['99'] * 9) + ':.',
                '2/2:0,0,8,0:8:24:' + ','.join(['99'] * 10) + ':.',
                './.:.:.:.:.:.',
            ],
            'three alts: AD rewrite, 2/2 hom on C only, no-call sample',
        ),
        (
            'chr2',
            2010000,
            '.',
            'C',
            'G',
            'PASS',
            ['0/1:5,5:10:40:99,0,99:.', './.:3,0:3:35:.:.', '0/0:9,0:9:27:0,27,99:.', './.:.:.:.:.:.'],
            'no-call parent beside a het child: gq 0 although GQ is present',
        ),
        (
            'chr2',
            2011000,
            '.',
            'A',
            'C,G',
            'PASS',
            [
                '1/2:5,.,3:8:30:' + ','.join(['99'] * 6) + ':.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
            ],
            'AD element missing on a split allele: both split AD values missing, dp 0',
        ),
        (
            'chr2',
            2012000,
            '.',
            'CAG',
            'CTG,CAA',
            'PASS',
            [
                '0/1:5,5,0:10:31:' + ','.join(['99'] * 6) + ':.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
                '0/0:9,0,0:9:27:0,27,99,27,99,99:.',
            ],
            'split alts min-rep forward to 2012001 A>T and 2012002 G>A',
        ),
        (
            'chr2',
            2012001,
            '.',
            'A',
            'T',
            'LowQual',
            ['1/1:0,9:9:32:99,27,0:.', '0/1:5,5:10:33:99,0,99:.', '0/0:9,0:9:27:0,27,99:.', '0/0:9,0:9:27:0,27,99:.'],
            'bi-allelic duplicate of a min-rep moved split row: which wins',
        ),
    ]
    _write_vcf('trio_dragen.vcf', fmt, samples, rows)
    _write_pedigree(
        'trio_dragen.ped.tsv',
        'R0902_parity_trio',
        [
            ('pt1_1', 'CHILD', 'FATHER', 'MOTHER', 'F'),
            ('pt1_1', 'FATHER', '', '', 'M'),
            ('pt1_1', 'MOTHER', '', '', 'F'),
            ('pt2_1', 'OTHER', '', '', 'M'),
        ],
        False,
    )


def lrs_clair3() -> None:
    """Clair3-like LRS sample. The raw file has the AF declaration Hail rejects."""
    samples = ['LRS_1']
    rows = [
        ('chr3', 3001000, '.', 'A', 'C', 'PASS', ['1/0:30:40:15,25:0.62'], 'split from 1/2 by bcftools norm'),
        ('chr3', 3001000, '.', 'A', 'G', 'PASS', ['0/1:30:40:15,25:0.62'], 'other half: AF still one value'),
        ('chr3', 3002000, '.', 'T', 'TA', 'PASS', ['0|1:20:30:12,18:0.43,0.36'], 'AF with two values: Hail fails'),
        ('chr3', 3003000, '.', 'C', 'T', 'RefCall', ['0/0:15:25:25,0:0'], 'RefCall, hom ref: variant, no entry'),
        ('chr3', 3004000, '.', 'G', 'A', 'PASS', ['1|1:40:35:0,35:1.0'], 'phased hom alt'),
        ('chrX', 6000000, '.', 'T', 'C', 'PASS', ['1/1:25:20:0,20:1.0'], 'chrX'),
    ]
    raw_fmt = ['GT', 'GQ', 'DP', 'AD', 'AF']
    _write_vcf('lrs_clair3.raw.vcf', raw_fmt, samples, rows)
    stripped = [(*r[:6], [c.rsplit(':', 1)[0] for c in r[6]], r[7]) for r in rows]
    _write_vcf('lrs_clair3.vcf', raw_fmt[:-1], samples, stripped)
    _write_pedigree('lrs_clair3.ped.tsv', 'R0903_parity_lrs', [('pl1_1', 'LRS_1', '', '', 'F')], False)


def edge_ploidy() -> None:
    """Haploid and partial calls: a male and a female sample."""
    fmt = ['GT', 'AD', 'DP', 'GQ']
    samples = ['MALE', 'FEMALE']
    rows = [
        ('chr1', 1100000, '.', 'A', 'G', 'PASS', ['0/1:5,5:10:40', '0/0:9,0:9:27'], 'diploid baseline'),
        ('chr1', 1101000, '.', 'C', 'T', 'PASS', ['./1:0,6:6:20', '0/0:9,0:9:27'], 'partial call ./1'),
        ('chr1', 1102000, '.', 'G', 'A', 'PASS', ['1/.:0,6:6:20', '0/1:4,4:8:30'], 'partial call 1/.'),
        ('chrX', 5100000, '.', 'A', 'C', 'PASS', ['1:0,8:8:30', '0/1:4,4:8:30'], 'haploid alt on male chrX'),
        ('chrX', 5101000, '.', 'G', 'T', 'PASS', ['0:8,0:8:30', '1/1:0,8:8:24'], 'haploid ref on male chrX'),
        ('chrX', 5102000, '.', 'T', 'G', 'PASS', ['.:.:.:.', '0/1:5,3:8:30'], 'haploid no-call'),
        ('chrX', 5103000, '.', 'C', 'A,G', 'PASS', ['2:0,0,7:7:21', '0/1:4,4,0:8:30'], 'haploid multi-allelic'),
        ('chrY', 3100000, '.', 'A', 'T', 'PASS', ['1:0,9:9:27', '.:.:.:.'], 'chrY haploid, female missing'),
        ('chrM', 2000, '.', 'G', 'A', 'PASS', ['1:0,300:300:99', '0:300,0:300:99'], 'chrM haploid'),
    ]
    _write_vcf('edge_ploidy.vcf', fmt, samples, rows)
    _write_pedigree(
        'edge_ploidy.ped.tsv',
        'R0904_parity_edge',
        [('pe1_1', 'MALE', '', '', 'M'), ('pe2_1', 'FEMALE', '', '', 'F')],
        False,
    )


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    wes_gatk()
    trio_dragen()
    lrs_clair3()
    edge_ploidy()


if __name__ == '__main__':
    main()
