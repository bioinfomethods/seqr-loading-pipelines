"""variant_cache and annotation_version: both cache levels end to end on the vep_synth golden
(split -> VEP -> transform / refjoin / liftover -> annotation rows), duplicate publishes,
compaction with retirement and grace, lookups racing a deletion, and the version hashes."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import sys

import pytest

from seqr_ingest import annotation_version as av
from seqr_ingest import golden, liftover, refjoin, variant_cache, vep_runner, vep_transform
from seqr_ingest.variant_cache import VariantCache

pa = pytest.importorskip('pyarrow')
pc = pytest.importorskip('pyarrow.compute')
pq = pytest.importorskip('pyarrow.parquet')

HERE = os.path.dirname(__file__)
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
CONFIG = os.path.join(REPO, 'v03_pipeline', 'var', 'vep', 'GRCh38', 'vep-GRCh38.json')
FAKE_VEP = os.path.join(REPO, 'seqr_ingest', 'parity', 'fake_vep.py')
REF = os.path.join(HERE, 'data', 'refjoin')

# sha256 of the annotation rows built for vep_synth and the refjoin/liftover rows for refjoin_synth
# (see _fingerprint). When this test fails, the code changed what a cache row holds: bump
# annotation_version.TRANSFORM_VERSION, then set FINGERPRINT to the new value.
FINGERPRINT = (1, '857cae73a5c6d75823474c76953eebdc0b5e25e84dbbaadc')


def _split(case_name, tmp_path):
    pytest.importorskip('cyvcf2')
    from seqr_ingest import vcf_split

    case = next(c for c in golden.cases() if c['name'] == case_name)
    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, p)) for g, p in case['projects'].items()]
    out = tmp_path / f'split_{case_name}'
    vcf_split.split_vcf(os.path.join(REPO, case['vcf']), projects, case['sample_type'], str(out))
    return case, str(out / 'sites.parquet')


def _vep(case, sites, out):
    cfg = vep_runner.VepConfig.load(CONFIG)
    cfg.command = [sys.executable, FAKE_VEP, os.path.join(REPO, case['vep_fixture'])]
    cfg.env = {}
    vep_runner.run_vep(cfg, pq.read_table(sites).to_pylist(), out, chunk_size=4)
    return cfg


def _annotation_rows(case, sites, tmp_path, vep_jsonl, cfg):
    tmp_path.mkdir(parents=True, exist_ok=True)
    vt = str(tmp_path / 'vep_columns.parquet')
    vep_transform.transform_file(vep_jsonl, cfg.schema, vt)
    rj = str(tmp_path / 'refjoin.parquet')
    refjoin.refjoin_file(sites, os.path.join(REF, 'test_tables'), rj, True)
    lo = str(tmp_path / 'liftover.parquet')
    liftover.liftover_file(sites, lo)
    return variant_cache.annotation_rows(pq.read_table(vt), pq.read_table(rj), pq.read_table(lo))


def _sorted(t):
    return t.take(pc.sort_indices(t['variantId']))


def test_vep_synth_through_both_levels(tmp_path):
    case, sites = _split('vep_synth', tmp_path)
    ids = pq.read_table(sites)['variantId']
    root = str(tmp_path / 'cache')
    vep_cache = VariantCache(root, 'vep', 'v1', local_tmp=str(tmp_path / 'local'))
    ann_cache = VariantCache(root, 'annotation', 'a1', local_tmp=str(tmp_path / 'local'))

    # first run: nothing cached
    hits, st = ann_cache.lookup(ids)
    assert hits.num_rows == 0 and st['requested'] == ids.length() and st['files'] == 0
    vep_out = str(tmp_path / 'vep.jsonl.gz')
    cfg = _vep(case, sites, vep_out)
    vep_cache.publish(variant_cache.vep_rows(vep_out))
    rows = _annotation_rows(case, sites, tmp_path, vep_out, cfg)
    ann_cache.publish(rows)

    # second run: all hits, identical rows, and the VEP level gives back VEP's records exactly
    got, st = ann_cache.lookup(ids)
    assert st['found'] == ids.length()
    assert _sorted(got).equals(_sorted(rows))
    vep_hits, _ = vep_cache.lookup(ids)
    variant_cache.write_vep_jsonl(vep_hits, str(tmp_path / 'hits.jsonl.gz'))
    with gzip.open(vep_out, 'rt') as a, gzip.open(tmp_path / 'hits.jsonl.gz', 'rt') as b:
        want = {r['variantId']: r['vep'] for r in map(json.loads, a)}
        assert {r['variantId']: r['vep'] for r in map(json.loads, b)} == want
    # the transform of cached VEP output is the transform of VEP's output
    again = _annotation_rows(case, sites, tmp_path / 'again', str(tmp_path / 'hits.jsonl.gz'), cfg)
    assert _sorted(again).equals(_sorted(rows))
    # the cached VEP columns are the golden's
    vt = tmp_path / 'from_cache.parquet'
    pq.write_table(got.select(vep_transform.columns_schema().names), vt)
    assert golden.vep_differences(str(vt), 'vep_synth') == []


@pytest.fixture
def vep_synth_rows(tmp_path):
    case, sites = _split('vep_synth', tmp_path)
    vep_out = str(tmp_path / 'vep.jsonl.gz')
    cfg = _vep(case, sites, vep_out)
    return _annotation_rows(case, sites, tmp_path / 'rows', vep_out, cfg)


def _shards(cache, contig):
    return sorted(os.listdir(os.path.join(cache.dir, f'chrom={contig}', 'shards')))


def test_duplicates_and_partial_lookups(tmp_path, vep_synth_rows):
    cache = VariantCache(str(tmp_path / 'c'), 'annotation', 'a1')
    rows = vep_synth_rows
    cache.publish(rows)
    cache.publish(rows.slice(0, 3))  # a second run published some of the same variants
    ids = rows['variantId'].to_pylist()
    got, st = cache.lookup(pa.array([*ids[:4], 'X-5-A-G', '22-1-C-T']))
    assert sorted(got['variantId'].to_pylist()) == sorted(ids[:4])
    assert st['requested'] == 6 and st['found'] == 4
    assert cache.lookup(pa.array([], pa.string()))[0].num_rows == 0


def test_compaction_retires_then_deletes(tmp_path, vep_synth_rows):
    cache = VariantCache(str(tmp_path / 'c'), 'annotation', 'a1', local_tmp=str(tmp_path / 'local'))
    rows = vep_synth_rows
    for i in range(rows.num_rows):  # one shard per row per contig, plus a duplicate
        cache.publish(rows.slice(i, 1))
    cache.publish(rows.slice(0, 2))
    contigs = cache.contigs()
    before = {c: _shards(cache, c) for c in contigs}
    report = cache.compact(min_shards=2, grace_s=3600)
    merged = [c for c in contigs if len(before[c]) >= 2]
    assert sorted(report) == merged
    for c in merged:
        assert len(cache.live_files(c)) == 1  # the merged shard only
        assert len(_shards(cache, c)) == len(before[c]) + 1  # originals kept for the grace period
        t = pq.read_table(cache.live_files(c)[0])
        assert t['variantId'].to_pylist() == sorted(
            set(t['variantId'].to_pylist()), key=lambda v: (int(v.split('-')[1]), v)
        )
    got, _ = cache.lookup(rows['variantId'])
    assert _sorted(got).equals(_sorted(rows))
    # after the grace period the originals go
    report = cache.compact(min_shards=2, grace_s=0)
    for c in merged:
        assert _shards(cache, c) == [os.path.basename(cache.live_files(c)[0])]
    assert _sorted(cache.lookup(rows['variantId'])[0]).equals(_sorted(rows))
    assert sum(v['rows'] for v in cache.summary().values()) == rows.num_rows


def test_lookup_relists_when_a_listed_shard_vanishes(tmp_path, vep_synth_rows, monkeypatch):
    cache = VariantCache(str(tmp_path / 'c'), 'annotation', 'a1')
    cache.publish(vep_synth_rows)
    real = cache.live_files
    calls = []

    def stale_once(contig):
        calls.append(contig)
        files = real(contig)
        return [*files, files[0] + '.gone.parquet'] if len(calls) == 1 else files

    monkeypatch.setattr(cache, 'live_files', stale_once)
    got, _ = cache.lookup(vep_synth_rows['variantId'])
    assert got.num_rows == vep_synth_rows.num_rows


def test_publish_checks(tmp_path, vep_synth_rows):
    cache = VariantCache(str(tmp_path / 'c'), 'annotation', 'a1')
    with pytest.raises(variant_cache.CacheError, match='lack columns'):
        cache.publish(vep_synth_rows.drop_columns(['predictions']))
    bad = vep_synth_rows.set_column(1, 'pos', pa.array([1] * vep_synth_rows.num_rows, pa.int32()))
    with pytest.raises(variant_cache.CacheError, match='pos does not match'):
        cache.publish(bad)
    with pytest.raises(variant_cache.CacheError, match='unknown cache level'):
        VariantCache(str(tmp_path / 'c'), 'other', 'x')


def test_annotation_rows_needs_the_same_variants(vep_synth_rows):
    t = vep_synth_rows
    vt = t.select(vep_transform.columns_schema().names)
    rj = t.select(refjoin.columns_schema().names)
    lo = t.select(liftover.columns_schema().names)
    assert _sorted(variant_cache.annotation_rows(vt, rj, lo)).equals(_sorted(t))
    with pytest.raises(variant_cache.CacheError, match='cover different variants'):
        variant_cache.annotation_rows(vt, rj.slice(1), lo)
    with pytest.raises(variant_cache.CacheError, match='more than once'):
        variant_cache.annotation_rows(vt, pa.concat_tables([rj, rj.slice(0, 1)]), lo)


def test_versions(tmp_path):
    export = refjoin.find_export(os.path.join(REF, 'test_tables'))
    vep_dir = tmp_path / 'vepdata' / 'GRCh38'
    vep_dir.mkdir(parents=True)
    (vep_dir / 'a.txt').write_text('x' * 10)
    v1, d1 = av.vep_version(CONFIG, [], [str(vep_dir)])
    # the same data elsewhere (a copy, new mtimes) is the same version
    copy = tmp_path / 'elsewhere' / 'GRCh38'
    shutil.copytree(vep_dir, copy)
    os.utime(copy / 'a.txt', (1, 1))
    assert av.vep_version(CONFIG, [], [str(copy)])[0] == v1
    (copy / 'b.txt').write_text('y')
    assert av.vep_version(CONFIG, [], [str(copy)])[0] != v1
    assert d1['dirs']['GRCh38']['files'] == 1

    a1, _ = av.annotation_version(v1, export, False, None, liftover.DEFAULT_CHAIN)
    assert av.annotation_version(v1, export, False, None, liftover.DEFAULT_CHAIN)[0] == a1
    assert av.annotation_version(v1, export, True, None, liftover.DEFAULT_CHAIN)[0] != a1
    assert av.annotation_version('other', export, False, None, liftover.DEFAULT_CHAIN)[0] != a1
    changed = {**export, 'topmed': (export['topmed'][0], {**export['topmed'][1], 'version': '9.9'})}
    assert av.annotation_version(v1, changed, False, None, liftover.DEFAULT_CHAIN)[0] != a1
    # compaction and export bookkeeping do not change it
    moved = {k: (p, {**m, 'compacted': {'rows': 1}, 'exported_at': 'now'}) for k, (p, m) in export.items()}
    assert av.annotation_version(v1, moved, False, None, liftover.DEFAULT_CHAIN)[0] == a1


def _digest_rows(t) -> str:
    rows = sorted(_sorted(t).to_pylist(), key=lambda r: r['variantId'])
    return hashlib.sha256(json.dumps(rows, sort_keys=True, default=repr).encode()).hexdigest()[:16]


def test_transform_fingerprint(tmp_path, vep_synth_rows):
    """Fails when the code changes what a cache row holds: see FINGERPRINT."""
    _case, sites = _split('refjoin_synth', tmp_path)
    rj = tmp_path / 'rj.parquet'
    refjoin.refjoin_file(sites, os.path.join(REF, 'synthetic'), str(rj), True)
    lo = tmp_path / 'lo.parquet'
    liftover.liftover_file(sites, str(lo))
    got = (
        av.TRANSFORM_VERSION,
        _digest_rows(vep_synth_rows) + _digest_rows(pq.read_table(rj)) + _digest_rows(pq.read_table(lo)),
    )
    assert got == FINGERPRINT, (
        f'annotation rows changed (fingerprint {got}): bump annotation_version.TRANSFORM_VERSION '
        'if the change is intended, then set FINGERPRINT in this test'
    )
