import os

import pyarrow as pa

from seqr_ingest.cache import ShardCache, dedupe
from seqr_ingest.cache_stress import run_local


def table(ids, value='v'):
    return pa.table({'variantId': ids, 'value': [f'{value}-{i}' for i in ids]})


def test_publish_read_dedupe(tmp_path):
    c = ShardCache(str(tmp_path / 'cache'), local_tmp=str(tmp_path))
    c.publish(table(['a', 'b']))
    c.publish(table(['b', 'c']))  # 'b' computed twice: identical rows
    t = c.read_all()
    assert sorted(t['variantId'].to_pylist()) == ['a', 'b', 'c']
    assert os.listdir(c.tmp) == []  # nothing left half-published


def test_compaction_merges_then_deletes_after_grace(tmp_path):
    c = ShardCache(str(tmp_path / 'cache'))
    for i in range(10):
        c.publish(table([f'id{i}', 'shared']))
    r = c.compact(min_shards=8, grace_s=3600)
    assert r['merged'] == 10 and r['deleted'] == 0
    assert len(c.list_shards()) == 11  # merged shard plus the retired ones, still readable
    assert len(c.read_all()) == 11
    r2 = c.compact(min_shards=8, grace_s=3600)
    assert r2['merged'] == 0  # retired shards are never merged twice
    r3 = c.compact(min_shards=8, grace_s=0)
    assert r3['deleted'] == 10
    assert len(c.list_shards()) == 1
    assert sorted(c.read_all()['variantId'].to_pylist()) == sorted([f'id{i}' for i in range(10)] + ['shared'])


def test_reader_survives_shard_vanishing(tmp_path, monkeypatch):
    c = ShardCache(str(tmp_path / 'cache'))
    for i in range(3):
        c.publish(table([f'id{i}']))
    names = c.list_shards()
    merged = c.publish(table([f'id{i}' for i in range(3)]))
    real_list = c.list_shards
    calls = {'n': 0}

    def stale_then_fresh():
        calls['n'] += 1
        if calls['n'] == 1:
            for n in names:  # compacted away after the first listing
                os.unlink(os.path.join(c.shards, n))
            return names + [merged]
        return real_list()

    monkeypatch.setattr(c, 'list_shards', stale_then_fresh)
    t = c.read_all()
    assert sorted(t['variantId'].to_pylist()) == ['id0', 'id1', 'id2']
    assert c.stats['vanished'] == 3


def test_dedupe_keeps_first():
    t = pa.table({'variantId': ['x', 'y', 'x'], 'v': [1, 2, 3]})
    d = dedupe(t)
    assert d.to_pylist() == [{'variantId': 'x', 'v': 1}, {'variantId': 'y', 'v': 2}]


def test_local_stress(tmp_path):
    res = run_local(str(tmp_path / 'stress'), writers=3, readers=2, duration=8, rows=200,
                    interval=0.2, grace=1.0, min_shards=4)
    assert res['passed'], res
    assert res['compactions'] >= 1
    assert res['missing_rows'] == 0 and res['reader_lost_rows'] == 0
