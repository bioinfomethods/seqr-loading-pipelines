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

import json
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


def _tc(gene='ENSG00000000001', tx='ENST00000000001', biotype='protein_coding', terms=('missense_variant',), **kw):
    """One VEP transcript consequence, with only the keys VEP would write."""
    return {'gene_id': gene, 'transcript_id': tx, 'biotype': biotype, 'consequence_terms': list(terms), **kw}


UTR_ANNOTATION = {
    'type': 'uAUG_gained',
    'KozakContext': 'GCCATGG',
    'KozakStrength': 'Strong',
    'DistanceToCDS': 41,  # numbers come as JSON integers: Hail makes them strings, then parses
    'CapDistanceToStart': '12',
    'DistanceToStop': 'NA',
    'Evidence': 'True',
    'AltStop': 'True',
    'AltStopDistanceToCDS': '-3',
    'FrameWithCDS': 'outOfFrame',
    'StartDistanceToCDS': '+7',
    'newSTOPDistanceToCDS': '',
    'alt_type': 'uORF',
    'alt_type_length': '33',
    'ref_StartDistanceToCDS': '007',
    'ref_type': 'oORF',
    'ref_type_length': '3.5',
}


def vep_synth() -> None:
    """One sample, het everywhere, and a VEP fixture written to exercise the VEP transform.

    The genotypes are dull on purpose: every variant has an entry, so geneIds is compared for
    each. The fixture is VEP 110 JSON as the production command emits it (5utr already renamed
    fiveutr by its sed).
    """
    fmt = ['GT', 'AD', 'GQ']
    variants = []  # (pos, ref, alt, vep record without input, comment)
    tc = _tc
    variants += [
        (
            4001000,
            'A',
            'G',
            {
                'most_severe_consequence': 'missense_variant',
                'transcript_consequences': [
                    tc(tx='ENST01', biotype='processed_transcript', terms=['non_coding_transcript_exon_variant']),
                    tc(
                        tx='ENST02',
                        terms=['missense_variant', 'splice_region_variant'],
                        canonical=1,
                        mane_select='NM_000001.1',
                        mane_plus_clinical='NM_000002.1',
                        hgvsc='ENST02:c.10A>G',
                        hgvsp='ENSP02:p.Lys4Arg',
                        amino_acids='K/R',
                        codons='aAa/aGa',
                        exon='2/5',
                        am_pathogenicity=0.8731,
                    ),
                    tc(tx='ENST03', terms=['missense_variant'], exon='2/4', am_pathogenicity=1),
                    tc(
                        tx='ENST04',
                        biotype='nonsense_mediated_decay',
                        terms=['missense_variant', 'NMD_transcript_variant'],
                        canonical=1,
                    ),
                    tc(tx='ENST05', terms=['intron_variant'], intron='1/4', canonical=1),
                    tc(tx='ENST06', terms=['intron_variant'], intron='1/3'),
                    tc(tx='ENST07', terms=['upstream_gene_variant']),
                    tc(gene='ENSG00000000002', tx='ENST08', biotype='lncRNA', terms=['intron_variant'], canonical=1),
                ],
            },
            'ranking: coding/most severe/canonical, ties stay in VEP order, upstream dropped, am 1 (integer) is lost',
        ),
        (
            4002000,
            'C',
            'T',
            {
                'most_severe_consequence': 'stop_gained',
                'transcript_consequences': [
                    tc(tx='ENST11', terms=['stop_gained'], canonical=1, lof='HC', lof_flags='NAGNAG_SITE'),
                    tc(tx='ENST12', terms=['stop_gained'], lof='LC', lof_filter='END_TRUNC&INCOMPLETE_CDS'),
                    tc(tx='ENST13', terms=['stop_gained'], lof='LC', lof_filter='5UTR_SPLICE,3UTR_SPLICE'),
                    tc(tx='ENST14', terms=['stop_gained'], lof='LC'),
                    tc(
                        tx='ENST15',
                        terms=['stop_gained'],
                        lof='HC',
                        lof_filter='SMALL_INTRON',
                        lof_flags='PHYLOCSF_WEAK',
                    ),
                ],
            },
            'LoF: NAGNAG flag, LC filters split on & and comma, LC without filter, HC filter ignored',
        ),
        (
            4003000,
            'G',
            'GA',
            {
                'most_severe_consequence': 'frameshift_variant',
                'transcript_consequences': [
                    tc(
                        tx='ENST21',
                        terms=['frameshift_variant', 'splice_region_variant'],
                        exon='2-3/10',
                        canonical=1,
                        spliceregion=['extended_intronic_splice_region_variant', 'splice_donor_region_variant'],
                    ),
                    tc(
                        tx='ENST22',
                        terms=['intron_variant'],
                        intron='4/9',
                        spliceregion=['splice_polypyrimidine_tract_variant'],
                    ),
                ],
            },
            'exon range 2-3/10 (index lost), SpliceRegion plugin values',
        ),
        (
            4004000,
            'T',
            'C',
            {
                'most_severe_consequence': '5_prime_UTR_variant',
                'transcript_consequences': [
                    tc(
                        tx='ENST31',
                        terms=['5_prime_UTR_variant'],
                        canonical=1,
                        existing_uorfs=2,
                        existing_inframe_oorfs=0,
                        existing_outofframe_oorfs=1,
                        fiveutr_consequence='5_prime_UTR_premature_start_codon_gain_variant',
                        fiveutr_annotation={'1': UTR_ANNOTATION, '2': {**UTR_ANNOTATION, 'type': 'second'}},
                    ),
                    tc(
                        tx='ENST32',
                        terms=['5_prime_UTR_variant'],
                        fiveutr_consequence='5_prime_UTR_uORF_frameshift_variant',
                        fiveutr_annotation={'1': {**UTR_ANNOTATION, 'Evidence': 'NA', 'KozakStrength': None}},
                    ),
                ],
            },
            'UTRAnnotator: only annotation "1" is kept, number parsing, Evidence True/NA',
        ),
        (
            4005000,
            'A',
            'T',
            {
                'most_severe_consequence': 'upstream_gene_variant',
                'transcript_consequences': [
                    tc(tx='ENST41', terms=['upstream_gene_variant']),
                    tc(tx='ENST42', terms=['downstream_gene_variant']),
                ],
                'regulatory_feature_consequences': [
                    {
                        'regulatory_feature_id': 'ENSR02',
                        'biotype': 'promoter',
                        'consequence_terms': ['regulatory_region_variant'],
                    },
                    {
                        'regulatory_feature_id': 'ENSR01',
                        'biotype': 'CTCF_binding_site',
                        'consequence_terms': ['regulatory_region_variant', 'regulatory_region_ablation'],
                    },
                    {'regulatory_feature_id': 'ENSR03', 'biotype': 'enhancer', 'consequence_terms': []},
                ],
                'motif_feature_consequences': [
                    {'motif_feature_id': 'ENSM02', 'consequence_terms': ['TF_binding_site_variant']},
                    {'motif_feature_id': 'ENSM01', 'consequence_terms': ['TF_binding_site_variant', 'TFBS_ablation']},
                ],
            },
            'only up/downstream transcripts: empty list; regulatory and motif features sorted by term',
        ),
        (
            4006000,
            'C',
            'G',
            {
                'most_severe_consequence': 'intergenic_variant',
                'intergenic_consequences': [{'consequence_terms': ['intergenic_variant']}],
            },
            'intergenic: no transcript list at all',
        ),
        (
            4007000,
            'G',
            'A',
            {
                'most_severe_consequence': 'synonymous_variant',
                'transcript_consequences': [
                    tc(tx='ENST61', terms=['synonymous_variant'], canonical=1),
                    tc(gene=None, tx='ENST62', biotype='misc_RNA', terms=['non_coding_transcript_exon_variant']),
                    tc(tx='ENST63', terms=['synonymous_variant']),
                ],
            },
            'a transcript without gene_id; duplicate gene IDs in geneIds',
        ),
        (
            4008000,
            'T',
            'A',
            {
                'most_severe_consequence': 'splice_donor_variant',
                'transcript_consequences': [
                    tc(
                        tx='ENST71',
                        biotype='lncRNA',
                        terms=['splice_donor_variant', 'non_coding_transcript_variant'],
                        canonical=1,
                    ),
                    tc(gene='ENSG00000000003', tx='ENST72', terms=['intron_variant']),
                ],
            },
            'most severe on a non-coding transcript (ranks 5 to 8)',
        ),
        (
            4009000,
            'C',
            'A',
            {
                'most_severe_consequence': 'missense_variant',
                'transcript_consequences': [],
                'regulatory_feature_consequences': [],
                'motif_feature_consequences': [],
            },
            'empty lists from VEP',
        ),
    ]
    rows = [('chr1', pos, '.', ref, alt, 'PASS', ['0/1:5,5:40'], c) for pos, ref, alt, _v, c in variants]
    _write_vcf('vep_synth.vcf', fmt, ['VS_1'], rows)
    _write_pedigree('vep_synth.ped.tsv', 'R0905_parity_vep', [('pv1_1', 'VS_1', '', '', 'F')], False)
    with open(os.path.join(OUT, 'vep_synth.vep.jsonl'), 'w') as f:
        for pos, ref, alt, rec, _c in variants:
            f.write(json.dumps({'input': f'chr1\t{pos}\t.\t{ref}\t{alt}', **rec}) + '\n')


def refjoin_synth() -> None:
    """Variants for the reference join, against the synthetic reference tables of
    synthetic_reference.py (which say what each reference row is for)."""
    fmt = ['GT', 'AD', 'GQ']
    het, hom = '0/1:5,5:40', '1/1:0,9:27'
    rows = [
        ('chr1', 1200100, '.', 'A', 'G', 'PASS', [het], 'in every variant table; gnomAD genomes 6%'),
        ('chr1', 1200200, '.', 'C', 'T', 'PASS', [het], 'gnomAD genomes exactly 5% (float32)'),
        ('chr1', 1200300, '.', 'G', 'A', 'PASS', [het], 'gnomAD genomes row all missing; exomes AF NaN'),
        ('chr1', 1200400, '.', 'T', 'C', 'PASS', [het], 'gnomAD genomes NaN'),
        ('chr1', 1200500, '.', 'A', 'C', 'PASS', [het], 'reference rows multi-allelic: no match'),
        ('chr1', 1200600, '.', 'A', 'G,T', 'PASS', ['1/2:0,5,5:40'], 'split: only A>G in the tables'),
        ('chr1', 1200700, '.', 'AT', 'A', 'PASS', [het], 'deletion; gnomAD genomes 4.99%'),
        ('chr1', 1200800, '.', 'C', 'G', 'PASS', [het], 'enum ids missing, NaN scores'),
        ('chr1', 1200900, '.', 'G', 'T', 'PASS', [het], 'in no table'),
        ('chr1', 1201000, '.', 'T', 'A', 'PASS', [het], 'same locus as a dbNSFP row, other alt'),
        ('chr2', 2999, '.', 'A', 'G', 'PASS', [het], 'before every interval'),
        ('chr2', 3000, '.', 'A', 'G', 'PASS', [het], 'closed start; constraint z_score missing'),
        ('chr2', 3055, '.', 'A', 'G', 'PASS', [het], 'two SCREEN, three constraint intervals'),
        ('chr2', 3100, '.', 'A', 'G', 'PASS', [het], 'open end, open start and closed start at 3100'),
        ('chr2', 3101, '.', 'A', 'G', 'PASS', [het], 'three SCREEN intervals, two with the same start'),
        ('chr2', 3200, '.', 'A', 'G', 'PASS', [het], 'closed end'),
        ('chr2', 3250, '.', 'A', 'G', 'PASS', [het], 'one interval of each'),
        ('chr2', 3300, '.', 'A', 'G', 'PASS', [het], 'closed end after an open start'),
        ('chr2', 3455, '.', 'A', 'G', 'PASS', [het], 'first SCREEN match has no region types'),
        ('chr2', 3600, '.', 'A', 'G', 'PASS', [het], 'one-position intervals'),
        ('chr2', 3601, '.', 'A', 'G', 'PASS', [het], 'after every interval'),
        ('chrX', 6000000, '.', 'G', 'C', 'PASS', [hom], 'chrX: hemizygous counts, HGMD'),
        ('chrM', 3000, '.', 'A', 'G', 'PASS', ['1/1:0,50:99'], 'chrM: dbNSFP filtered, Eigen kept'),
    ]
    _write_vcf('refjoin_synth.vcf', fmt, ['RJ_1'], rows)
    _write_pedigree('refjoin_synth.ped.tsv', 'R0906_parity_refjoin', [('pr1_1', 'RJ_1', '', '', 'F')], False)


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    wes_gatk()
    trio_dragen()
    lrs_clair3()
    edge_ploidy()
    vep_synth()
    refjoin_synth()


if __name__ == '__main__':
    main()
