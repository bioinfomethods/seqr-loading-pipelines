"""VEP runner and transform: parity with the vep_synth golden, plus Hail's rules and failures."""

from __future__ import annotations

import gzip
import json
import os
import sys

import pytest

from seqr_ingest import golden, vep_enums, vep_runner, vep_transform

pq = pytest.importorskip('pyarrow.parquet')

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
CONFIG = os.path.join(REPO, 'v03_pipeline', 'var', 'vep', 'GRCh38', 'vep-GRCh38.json')
FAKE_VEP = os.path.join(REPO, 'seqr_ingest', 'parity', 'fake_vep.py')
SCHEMA = vep_transform.parse_hail_type(vep_runner.VepConfig.load(CONFIG).schema)
TC_TYPE = dict(dict(SCHEMA[1])['transcript_consequences'][1][1])


def _fake_config(fixture: str) -> vep_runner.VepConfig:
    cfg = vep_runner.VepConfig.load(CONFIG)
    cfg.command = [sys.executable, FAKE_VEP, fixture]
    cfg.env = {}
    return cfg


def test_enums_match_the_pipeline():
    ns: dict = {}
    with open(os.path.join(REPO, 'v03_pipeline', 'lib', 'annotations', 'enums.py')) as fh:
        exec(fh.read(), ns)  # plain lists; importing the package would pull in Hail
    for name in (n for n in dir(vep_enums) if n.isupper()):
        assert getattr(vep_enums, name) == ns[name], name


def test_vep_synth_matches_golden(tmp_path):
    pytest.importorskip('cyvcf2')
    from seqr_ingest import vcf_split

    case = next(c for c in golden.cases() if c['name'] == 'vep_synth')
    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, p)) for g, p in case['projects'].items()]
    vcf_split.split_vcf(os.path.join(REPO, case['vcf']), projects, case['sample_type'], str(tmp_path))
    cfg = _fake_config(os.path.join(REPO, case['vep_fixture']))
    sites = pq.read_table(tmp_path / 'sites.parquet').to_pylist()
    summary = vep_runner.run_vep(cfg, sites, str(tmp_path / 'vep.jsonl.gz'), chunk_size=4)
    assert (summary.variants, summary.with_record, summary.chunks) == (9, 9, 3)
    vep_transform.transform_file(str(tmp_path / 'vep.jsonl.gz'), cfg.schema, str(tmp_path / 'vep.parquet'))
    assert golden.vep_differences(str(tmp_path / 'vep.parquet'), 'vep_synth') == []


# Hail 0.2.136's JSON import, observed by running hl.vep on these values.
@pytest.mark.parametrize(
    ('field', 'value', 'want'),
    [
        ('canonical', '1', 1),
        ('canonical', '+3', 3),
        ('canonical', 3.0, None),
        ('canonical', True, None),
        ('canonical', 3000000000, -1294967296),
        ('canonical', -2, -2),
        ('am_pathogenicity', 1, None),
        ('am_pathogenicity', '0.5', None),
        ('am_pathogenicity', True, None),
        ('am_pathogenicity', 0.001, 0.0010000000474974513),
        ('am_pathogenicity', 1e40, float('inf')),
        ('exon', 2, '2'),
        ('exon', 12345678901234, '12345678901234'),
        ('exon', 1.5, None),
        ('exon', 1.0, None),
        ('exon', [1], None),
        ('hgvsc', True, None),
        ('lof_info', {'a': 1}, None),
        ('consequence_terms', 'missense_variant', None),
        ('spliceregion', ['x', 5], ['x', '5']),
    ],
)
def test_coerce_like_hail(field, value, want):
    assert vep_transform.coerce(value, TC_TYPE[field]) == want


@pytest.mark.parametrize('value', [' 3', 'abc', '3.0', '99999999999'])
def test_quoted_non_integer_in_integer_field_fails_like_hail(value):
    with pytest.raises(vep_transform.VepTransformError, match='NumberFormatException'):
        vep_transform.coerce(value, 'Int32')


def test_coerce_struct_drops_unknown_keys_and_fills_missing():
    got = vep_transform.coerce({'input': 'x', 'not_in_schema': 1}, SCHEMA)
    assert got['input'] == 'x'
    assert 'not_in_schema' not in got
    assert got['transcript_consequences'] is None


def _tc(**kw):
    return {
        'gene_id': 'G1',
        'transcript_id': 'T1',
        'biotype': 'protein_coding',
        'consequence_terms': ['missense_variant'],
        **kw,
    }


def _vep(*tcs, msc='missense_variant'):
    return vep_transform.coerce({'most_severe_consequence': msc, 'transcript_consequences': list(tcs)}, SCHEMA)


@pytest.mark.parametrize(
    ('vep', 'match'),
    [
        (_vep(_tc(consequence_terms=['made_up_variant'])), 'consequence term'),
        (_vep(_tc(biotype='made_up_biotype')), 'biotype'),
        (_vep(_tc(biotype=None)), 'biotype'),
        (_vep(_tc(lof='LC', lof_filter='MADE_UP')), 'LoF filter'),
        (_vep(_tc(fiveutr_consequence='made_up')), "5'UTR consequence"),
        (_vep(_tc(fiveutr_annotation={'2': {'type': 'x'}})), 'without key "1"'),
        (_vep(_tc(exon='5')), 'no total'),
        (_vep(_tc(), msc='made_up'), 'most_severe_consequence'),
    ],
)
def test_records_hail_fails_on(vep, match):
    with pytest.raises(vep_transform.VepTransformError, match=match):
        vep_transform.transform(vep)


def test_refseq_map_is_applied():
    out = vep_transform.transform(_vep(_tc()), {'T1': 'NM_1.2'})
    assert out['transcripts'][0]['refseqTranscriptId'] == 'NM_1.2'


def test_no_vep_record_gives_missing_columns():
    assert set(vep_transform.transform(None).values()) == {None}


def test_lof_filter_split_drops_trailing_empty_like_java():
    out = vep_transform.transform(_vep(_tc(lof='LC', lof_filter='END_TRUNC&')))
    assert out['transcripts'][0]['loftee']['lofFilters'] == ['END_TRUNC']


# --- runner ----------------------------------------------------------------------------------------


def _sites():
    return [
        {'variantId': '1-100-A-G', 'chrom': '1', 'pos': 100, 'ref': 'A', 'alt': 'G'},
        {'variantId': 'M-5-C-T', 'chrom': 'M', 'pos': 5, 'ref': 'C', 'alt': 'T'},
    ]


def _script(tmp_path, body: str) -> vep_runner.VepConfig:
    p = tmp_path / 'vep.sh'
    p.write_text('#!/bin/bash\n' + body)
    p.chmod(0o755)
    cfg = vep_runner.VepConfig.load(CONFIG)
    cfg.command, cfg.env = [str(p)], {}
    return cfg


def test_input_is_written_as_hail_writes_it(tmp_path):
    cfg = _script(tmp_path, f'cat > {tmp_path}/stdin.txt\n')
    with pytest.raises(vep_runner.VepRunError, match='no annotations'):
        vep_runner.run_vep(cfg, _sites(), str(tmp_path / 'v.jsonl.gz'))
    # As captured from Hail's own hl.vep (parity/fake_vep.py CAPTURE_FILE).
    assert (tmp_path / 'stdin.txt').read_text() == (
        '##fileformat=VCFv4.1\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n'
        'chr1\t100\t.\tA\tG\t.\t.\tGT\n'
        'chrM\t5\t.\tC\tT\t.\t.\tGT\n'
    )
    assert not (tmp_path / 'v.jsonl.gz').exists()


def test_plugin_compile_failure_is_fatal(tmp_path):
    cfg = _script(tmp_path, 'cat >/dev/null\necho "WARNING: Failed to compile plugin LoF: blah" >&2\n')
    with pytest.raises(vep_runner.VepRunError, match='Failed to compile plugin'):
        vep_runner.run_vep(cfg, _sites(), str(tmp_path / 'v.jsonl.gz'))


def test_nonzero_exit_is_fatal(tmp_path):
    cfg = _script(tmp_path, 'cat >/dev/null\necho boom >&2\nexit 3\n')
    with pytest.raises(vep_runner.VepRunError, match='exited 3'):
        vep_runner.run_vep(cfg, _sites(), str(tmp_path / 'v.jsonl.gz'))


def test_non_json_lines_skipped_and_missing_variants_kept(tmp_path):
    rec = json.dumps({'input': 'chr1\t100\t.\tA\tG\t.\t.\tGT', 'most_severe_consequence': 'intergenic_variant'})
    other = json.dumps({'input': 'chr9\t1\t.\tA\tG\t.\t.\tGT'})
    cfg = _script(tmp_path, f"cat >/dev/null\necho 'not json'\necho '{rec}'\necho '{other}'\n")
    s = vep_runner.run_vep(cfg, _sites(), str(tmp_path / 'v.jsonl.gz'))
    assert (s.variants, s.with_record, s.unparsed_lines, s.unmatched_records) == (2, 1, 1, 1)
    with gzip.open(tmp_path / 'v.jsonl.gz', 'rt') as fh:
        rows = [json.loads(x) for x in fh]
    assert [r['variantId'] for r in rows] == ['1-100-A-G', 'M-5-C-T']
    assert rows[1]['vep'] is None


# Echoes each input line as a record; the chunk holding position 1 sleeps, so that later chunks
# finish first. Exits 5 if the chunk holds position 13.
_ECHO = r"""
in=$(grep -v '^#')
echo "$in" | grep -qP '^chr1\t13\t' && { echo bad >&2; exit 5; }
echo "$in" | grep -qP '^chr1\t1\t' && sleep 0.5
echo "$in" | while IFS=$'\t' read -r c p _ r a _; do
  printf '{"input": "%s\\t%s\\t.\\t%s\\t%s\\t.\\t.\\tGT", "most_severe_consequence": "x%s"}\n' "$c" "$p" "$r" "$a" "$p"
done
"""


def _many(n):
    return [{'variantId': f'1-{i}-A-G', 'chrom': '1', 'pos': i, 'ref': 'A', 'alt': 'G'} for i in range(1, n + 1)]


def test_parallel_output_is_in_input_order_and_matches_serial(tmp_path):
    cfg = _script(tmp_path, _ECHO)
    serial = vep_runner.run_vep(cfg, _many(12), str(tmp_path / 's.jsonl.gz'), chunk_size=3)
    par = vep_runner.run_vep(cfg, _many(12), str(tmp_path / 'p.jsonl.gz'), chunk_size=3, workers=4)
    with gzip.open(tmp_path / 's.jsonl.gz', 'rt') as a, gzip.open(tmp_path / 'p.jsonl.gz', 'rt') as b:
        assert a.read() == b.read()
    assert (
        (par.variants, par.with_record, par.chunks)
        == (serial.variants, serial.with_record, serial.chunks)
        == (
            12,
            12,
            4,
        )
    )


def test_a_failing_chunk_fails_a_parallel_run(tmp_path):
    cfg = _script(tmp_path, _ECHO)
    with pytest.raises(vep_runner.VepRunError, match='exited 5'):
        vep_runner.run_vep(cfg, _many(16), str(tmp_path / 'v.jsonl.gz'), chunk_size=3, workers=4)
    assert not (tmp_path / 'v.jsonl.gz').exists()
    assert not (tmp_path / 'v.jsonl.gz.tmp').exists()


def test_chunks_shrink_to_give_every_worker_one():
    f = vep_runner.chunk_size_for
    assert f(540_000, 20_000, 16) == 20_000
    assert f(100_000, 20_000, 16) == 6_250
    assert f(1_000, 20_000, 16) == 2_000
    assert f(1_000, 500, 16) == 500
    assert f(100_000, 20_000, 1) == 20_000
    assert f(None, 20_000, 16) == 20_000


def test_slots_limit_vep_processes_across_calls(tmp_path):
    import threading

    log = tmp_path / 'log'
    cfg = _script(tmp_path, f'echo start >> {log}\nsleep 0.2\necho end >> {log}\n' + _ECHO)
    slots = threading.BoundedSemaphore(2)
    calls = [
        threading.Thread(
            target=vep_runner.run_vep,
            args=(cfg, _many(8), str(tmp_path / f'{i}.jsonl.gz')),
            kwargs={'chunk_size': 2, 'workers': 4, 'slots': slots},
        )
        for i in range(2)
    ]
    for t in calls:
        t.start()
    for t in calls:
        t.join()
    running = most = 0
    for line in log.read_text().split():
        running += 1 if line == 'start' else -1
        most = max(most, running)
    assert most == 2
    assert log.read_text().split().count('start') == 8
