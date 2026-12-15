"""Shared fixtures: synthetic run directories built with the pinned Hail schemas."""

from __future__ import annotations

import copy
import json
import os

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from seqr_ingest import schemas

CHROM_NUM = {'X': 23, 'Y': 24, 'M': 25}


def xpos(chrom: str, pos: int) -> int:
    c = chrom.replace('chr', '')
    return (CHROM_NUM.get(c) or int(c)) * 1_000_000_000 + pos


def variant(chrom: str, pos: int, ref: str, alt: str, cadd: float = 1.5) -> dict:
    vid = f"{chrom.replace('chr', '')}-{pos}-{ref}-{alt}"
    return {
        'xpos': xpos(chrom, pos), 'chrom': chrom.replace('chr', ''), 'pos': pos, 'ref': ref, 'alt': alt,
        'variantId': vid,
        'predictions': {'cadd': cadd, 'revel': 0.25},
        'populations': {'gnomad_genomes': {'ac': 3, 'af': 0.01, 'an': 300, 'filter_af': 0.02, 'hemi': 0, 'hom': 0}},
        'sortedTranscriptConsequences': [
            {'canonical': 1, 'consequenceTerms': ['missense_variant'], 'geneId': 'ENSG00000000001'}],
    }


def default_variants() -> list[dict]:
    return [
        variant('1', 1000, 'A', 'G'),
        variant('1', 2000, 'CAG', 'C'),
        variant('X', 5000, 'T', 'TA'),
    ]


def default_entries(variants: list[dict]) -> list[dict]:
    rows = []
    for v in variants:
        rows.append({
            'variantId': v['variantId'], 'project_guid': 'R0001_test', 'family_guid': 'F000001_fam',
            'sample_type': 'WES', 'xpos': v['xpos'], 'is_gnomad_gt_5_percent': False,
            'geneIds': ['ENSG00000000001', 'ENSG00000000002'], 'filters': [],
            'calls': [
                {'sampleId': 'S1', 'gt': 1, 'gq': 99, 'ab': 0.5, 'dp': 30},
                {'sampleId': 'S2', 'gt': 0, 'gq': 60, 'ab': 0.0, 'dp': 25},
            ],
            'sign': 1,
        })
    return rows


def write_run(path: str, variants: list[dict], entries: list[dict], contract: int = 1,
              key_offset: int = 0, metadata_extra: dict | None = None, markers=('_SUCCESS', '_CLICKHOUSE_LOAD_SUCCESS'),
              run_id: str | None = None, entry_keys: dict | None = None) -> str:
    """Write a run directory in Spark layout. contract 1 gets keys key_offset+0..n-1."""
    os.makedirs(path, exist_ok=True)
    keys = {v['variantId']: key_offset + i for i, v in enumerate(variants)}
    if entry_keys:
        keys.update(entry_keys)
    tables = {}
    vrows = copy.deepcopy(variants)
    trows = [{'variantId': v['variantId'], 'transcripts': [
        {'transcriptId': 'ENST00000000001', 'geneId': 'ENSG00000000001', 'transcriptRank': 0,
         'consequenceTerms': ['missense_variant']}]} for v in variants]
    erows = copy.deepcopy(entries)
    if contract == 1:
        for r in vrows:
            r['key'] = keys[r['variantId']]
        for r in trows + erows:
            r['key'] = keys[r.pop('variantId')]
    for name, rows in (('new_variants', vrows), ('new_transcripts', trows), ('new_entries', erows)):
        schema = schemas.LEGACY[name] if contract == 1 else schemas.contract2(name)
        tables[name] = pa.Table.from_pylist(rows, schema=schema)
        d = os.path.join(path, f'{name}.parquet')
        os.makedirs(d, exist_ok=True)
        pq.write_table(tables[name], os.path.join(d, 'part-00000-test.snappy.parquet'))
    families = sorted({e['family_guid'] for e in entries})
    samples = sorted({c['sampleId'] for e in entries for c in e['calls']})
    meta = {
        'callsets': ['/data/test.vcf.gz'], 'run_id': run_id or os.path.basename(path),
        'sample_type': entries[0]['sample_type'] if entries else 'WES',
        'project_guids': sorted({e['project_guid'] for e in entries}) or ['R0001_test'],
        'family_samples': dict.fromkeys(families, samples),
        'failed_family_samples': {},
    }
    if contract == 2:
        meta['run_contract'] = 2
    meta.update(metadata_extra or {})
    with open(os.path.join(path, 'metadata.json'), 'w') as fh:
        json.dump(meta, fh)
    for m in markers:
        open(os.path.join(path, m), 'w').close()
    return path


@pytest.fixture
def make_run(tmp_path):
    def _make(name='run', variants=None, entries=None, **kw):
        variants = default_variants() if variants is None else variants
        entries = default_entries(variants) if entries is None else entries
        return write_run(str(tmp_path / name), variants, entries, **kw)
    return _make
