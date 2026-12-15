import gzip
import json

from seqr_ingest.vcf_profile import main_profile, profile_vcf, summarize, summary_markdown

HEADER = """##fileformat=VCFv4.2
##source=DeepVariant-1.5.0
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=RefCall,Description="Genotyping model thinks this site is reference.">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred likelihoods">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSON\tMOTHER
"""

RECORDS = [
    # plain het SNV
    'chr1\t100\t.\tA\tG\t50\tPASS\tDP=30\tGT:GQ:DP:AD:PL\t0/1:99:30:15,15:0,0,0\t0/0:60:25:25,0:0,0,0',
    # multi-allelic with a star allele
    'chr1\t200\t.\tC\tT,*\t50\tPASS\tDP=30\tGT:GQ:DP:AD:PL\t1/2:50:30:10,10,10:0,0,0,0,0,0\t0/1:40:20:10,10,0:0,0,0,0,0,0',
    # AD missing on a non-ref call, GQ written as a float (type violation)
    'chr1\t300\t.\tG\tA\t50\tPASS\tDP=30\tGT:GQ:DP:AD:PL\t1/1:99.5:30:.:0,0,0\t0/0:60:25:25,0:0,0,0',
    # AD with the wrong length for Number=R, undeclared FORMAT key XX
    'chr1\t400\t.\tCAGAG\tCAG\t50\tRefCall\tDP=30\tGT:GQ:DP:AD:XX\t0/1:30:30:15:7\t0/0:60:25:25,0:1',
    # duplicate of the record at 400
    'chr1\t400\t.\tCAGAG\tCAG\t50\tPASS\tDP=30\tGT:GQ:DP:AD\t0/1:30:30:15,15\t0/0:60:25:25,0',
    # phased and partial calls
    'chr1\t500\t.\tT\tC\t50\tPASS\tDP=30\tGT:GQ:DP:AD:PS\t0|1:40:30:15,15:500\t./1:10:5:3,2:.',
    # out of order
    'chr1\t450\t.\tT\tC\t50\tPASS\tDP=30\tGT:GQ:DP:AD\t0/1:40:30:15,15\t0/0:40:30:30,0',
    # haploid non-ref call on chrX (male), diploid ref call for the mother
    'chrX\t1000\t.\tA\tT\t50\tPASS\tDP=30\tGT:GQ:DP:AD:PL\t1:99:30:0,30:900,0\t0/0:60:25:25,0:0,0,0',
]


def write_vcf(path, records=RECORDS, header=HEADER, gz=True):
    data = header + '\n'.join(records) + '\n'
    if gz:
        with gzip.open(path, 'wt') as fh:
            fh.write(data)
    else:
        with open(path, 'w') as fh:
            fh.write(data)
    return str(path)


def finding_codes(rep):
    return {f['code'] for f in rep['findings']}


def test_profile_counts_patterns(tmp_path):
    rep = profile_vcf(write_vcf(tmp_path / 'a.vcf.gz'))
    assert rep['header']['primary_caller'] == 'deepvariant'
    assert rep['header']['samples'] == ['SON', 'MOTHER']
    r = rep['records']
    assert r['n'] == 8
    assert r['unsorted'] == 1
    assert r['patterns']['multiallelic'] == 1
    assert r['patterns']['star_allele'] == 1
    assert r['patterns']['duplicate_variant'] == 1
    assert r['patterns']['biallelic_trimmable_padding'] == 2
    assert r['filters']['RefCall'] == 1
    v = rep['violations']
    assert v['format_type'] == {'GQ': 1}
    assert v['format_number'] == {'AD': 1}
    assert v['format_undeclared'] == {'XX': 1}
    son = rep['calls']['by_sample']['SON']
    assert son['nonref'] == 8
    assert son['nonref_ad_missing'] == 1
    assert son['phased'] == 1
    assert son['nonref_ploidy']['X'] == {'1': 1}
    mother = rep['calls']['by_sample']['MOTHER']
    assert mother['partial_call'] == 1
    codes = finding_codes(rep)
    assert {'unsorted', 'multiallelic', 'star_allele', 'duplicate_variant', 'haploid_X',
            'header_format_type', 'header_format_number', 'format_undeclared', 'nonref_ad_missing',
            'partial_calls'} <= codes
    sig = rep['signature']
    assert sig['nonref_ploidy_X'] == [1]
    assert sig['multiallelic'] and sig['phased'] and sig['partial_calls'] and sig['header_violations']


def test_clean_vcf_has_no_warnings(tmp_path):
    rep = profile_vcf(write_vcf(tmp_path / 'clean.vcf', records=RECORDS[:1], gz=False))
    assert not [f for f in rep['findings'] if f['level'] in ('warn', 'fail')]


def test_max_records(tmp_path):
    rep = profile_vcf(write_vcf(tmp_path / 'a.vcf.gz'), max_records=2)
    assert rep['records']['n'] == 2 and rep['truncated']


def test_summary_groups_by_signature(tmp_path):
    out = tmp_path / 'profiles'
    a = write_vcf(tmp_path / 'a.vcf.gz')
    b = write_vcf(tmp_path / 'b.vcf.gz')
    c = write_vcf(tmp_path / 'c.vcf.gz', records=RECORDS[:1])
    bad = tmp_path / 'missing.vcf.gz'
    assert main_profile([a, b, c, str(bad)], str(out), 0) == 1  # the missing file is reported
    profiles = sorted(str(p) for p in out.glob('*.profile.json'))
    assert len(profiles) == 4
    s = summarize(profiles)
    assert s['n_groups'] == 2
    assert s['groups'][0]['n_vcfs'] == 2
    assert len(s['errors']) == 1
    md = summary_markdown(s)
    assert '| 1 | 2 | deepvariant |' in md
    json.dumps(s)  # serialisable


def test_anonymise(tmp_path):
    out = tmp_path / 'p'
    main_profile([write_vcf(tmp_path / 'a.vcf.gz')], str(out), 0, anonymise_output=True)
    text = next(out.glob('*.profile.json')).read_text()
    assert 'SON' not in text and 'MOTHER' not in text and 'chr1:100' not in text
    rep = json.loads(text)
    assert rep['header']['samples'] == ['S1', 'S2'] and rep['anonymised']
