"""Stress test of the shard cache on a shared filesystem.

Writers, readers and one compactor run at the same time, ideally on different nodes, against
one cache root. Afterwards `verify` checks the invariants the design depends on:

- the cache equals the union of everything written (nothing lost, nothing extra);
- no reader ever saw a corrupt row, or lost sight of a row it had already seen;
- how long a shard published on one node takes to appear on another (NFS caching).

Run every role with the same --root. Results go under <root>/stress/.
"""

from __future__ import annotations

import glob
import hashlib
import json
import os
import random
import socket
import statistics
import subprocess
import sys
import time

import pyarrow as pa

from seqr_ingest.cache import ShardCache

SHARED_IDS = 50       # ids every writer also writes, to exercise duplicate rows across writers
SHARED_PER_SHARD = 5


def _payload(variant_id: str) -> str:
    return hashlib.sha256(variant_id.encode()).hexdigest()


def _shard_ids(writer: int, seq: int, rows: int) -> list[str]:
    own = [f'w{writer:03d}-s{seq:06d}-r{j:05d}' for j in range(rows)]
    shared = [f'shared-{(seq * SHARED_PER_SHARD + j) % SHARED_IDS:03d}' for j in range(SHARED_PER_SHARD)]
    return own + shared


def _table(ids: list[str]) -> pa.Table:
    payloads = [_payload(i) for i in ids]
    return pa.table({
        'variantId': ids,
        'payload': payloads,
        'blob': [p * 8 for p in payloads],  # ~0.5 KB per row so shards are not trivially small
    })


def _stress_dir(root: str, sub: str) -> str:
    d = os.path.join(root, 'stress', sub)
    os.makedirs(d, exist_ok=True)
    return d


def run_writer(root: str, wid: int, duration: float, interval: float, rows: int, local_tmp: str | None) -> dict:
    cache = ShardCache(os.path.join(root, 'cache'), local_tmp=local_tmp)
    log_path = os.path.join(_stress_dir(root, 'writes'), f'{wid:03d}.jsonl')
    host = socket.gethostname()
    deadline = time.time() + duration
    seq = 0
    with open(log_path, 'a') as log:
        while time.time() < deadline:
            ids = _shard_ids(wid, seq, rows)
            name = cache.publish(_table(ids))
            log.write(json.dumps({'writer': wid, 'seq': seq, 'rows': rows, 'shard': name,
                                  't_publish': time.time(), 'host': host}) + '\n')
            log.flush()
            seq += 1
            time.sleep(random.uniform(0, interval))
    return {'writer': wid, 'host': host, 'shards': seq}


def run_reader(root: str, rid: int, duration: float, interval: float) -> dict:
    cache = ShardCache(os.path.join(root, 'cache'))
    host = socket.gethostname()
    deadline = time.time() + duration
    seen: set[str] = set()
    first_seen: dict[str, float] = {}
    out = {'reader': rid, 'host': host, 'passes': 0, 'corrupt_rows': 0, 'lost_rows': 0,
           'errors': [], 'read_s': []}
    while time.time() < deadline:
        t0 = time.time()
        try:
            tbl = cache.read_all(columns=['variantId', 'payload'])
        except Exception as e:
            out['errors'].append(f'{type(e).__name__}: {str(e)[:200]}')
            time.sleep(interval)
            continue
        now = time.time()
        out['passes'] += 1
        out['read_s'].append(round(now - t0, 3))
        if tbl is None:
            current = set()
        else:
            ids = tbl['variantId'].to_pylist()
            payloads = tbl['payload'].to_pylist()
            current = set(ids)
            for i, p in zip(ids, payloads, strict=False):
                if i not in seen:
                    if p != _payload(i):
                        out['corrupt_rows'] += 1
                    if i.startswith('w'):
                        shard_key = i.rsplit('-r', 1)[0]
                        first_seen.setdefault(shard_key, now)
        lost = seen - current
        out['lost_rows'] += len(lost)
        if lost and len(out['errors']) < 20:
            out['errors'].append(f'lost {len(lost)} rows, e.g. {sorted(lost)[:3]}')
        seen |= current
        time.sleep(random.uniform(0, interval))
    out['cache_stats'] = cache.stats
    out['rows_seen'] = len(seen)
    out['first_seen'] = first_seen
    with open(os.path.join(_stress_dir(root, 'readers'), f'{rid:03d}.json'), 'w') as fh:
        json.dump(out, fh)
    return {k: v for k, v in out.items() if k not in ('first_seen', 'read_s')}


def run_compactor(root: str, duration: float, interval: float, grace: float, min_shards: int) -> dict:
    cache = ShardCache(os.path.join(root, 'cache'))
    host = socket.gethostname()
    deadline = time.time() + duration
    out = {'host': host, 'compactions': 0, 'merged': 0, 'deleted': 0, 'errors': []}
    while time.time() < deadline:
        try:
            r = cache.compact(min_shards=min_shards, grace_s=grace)
            if r['merged']:
                out['compactions'] += 1
            out['merged'] += r['merged']
            out['deleted'] += r['deleted']
        except Exception as e:
            out['errors'].append(f'{type(e).__name__}: {str(e)[:200]}')
        time.sleep(interval)
    out['cache_stats'] = cache.stats
    with open(os.path.join(_stress_dir(root, 'compactor'), f'{host}-{os.getpid()}.json'), 'w') as fh:
        json.dump(out, fh)
    return out


def _pct(values: list[float], q: float) -> float | None:
    if not values:
        return None
    values = sorted(values)
    k = min(len(values) - 1, max(0, int(round(q * (len(values) - 1)))))
    return round(values[k], 3)


def verify(root: str) -> dict:
    writes = []
    for p in glob.glob(os.path.join(root, 'stress', 'writes', '*.jsonl')):
        with open(p) as fh:
            writes += [json.loads(line) for line in fh if line.strip()]
    expected: set[str] = set()
    for w in writes:
        expected.update(_shard_ids(w['writer'], w['seq'], w['rows']))
    cache = ShardCache(os.path.join(root, 'cache'))
    tbl = cache.read_all(columns=['variantId', 'payload'])
    actual = set(tbl['variantId'].to_pylist()) if tbl is not None else set()
    corrupt_final = 0
    if tbl is not None:
        for i, p in zip(tbl['variantId'].to_pylist(), tbl['payload'].to_pylist(), strict=False):
            if p != _payload(i):
                corrupt_final += 1

    readers = []
    for p in glob.glob(os.path.join(root, 'stress', 'readers', '*.json')):
        with open(p) as fh:
            readers.append(json.load(fh))
    compactors = []
    for p in glob.glob(os.path.join(root, 'stress', 'compactor', '*.json')):
        with open(p) as fh:
            compactors.append(json.load(fh))

    publish = {f"w{w['writer']:03d}-s{w['seq']:06d}": (w['t_publish'], w['host']) for w in writes}
    lag_any, lag_cross = [], []
    for r in readers:
        for shard_key, t_seen in r['first_seen'].items():
            if shard_key not in publish:
                continue
            t_pub, w_host = publish[shard_key]
            lag = t_seen - t_pub
            lag_any.append(lag)
            if w_host != r['host']:
                lag_cross.append(lag)

    hosts = {
        'writers': sorted({w['host'] for w in writes}),
        'readers': sorted({r['host'] for r in readers}),
        'compactor': sorted({c['host'] for c in compactors}),
    }
    leftovers = os.listdir(os.path.join(root, 'cache', 'tmp'))
    result = {
        'writes': len(writes),
        'expected_rows': len(expected),
        'actual_rows': len(actual),
        'missing_rows': len(expected - actual),
        'missing_examples': sorted(expected - actual)[:5],
        'unexpected_rows': len(actual - expected),
        'corrupt_rows_final': corrupt_final,
        'readers': [{k: v for k, v in r.items() if k not in ('first_seen', 'read_s')} for r in readers],
        'reader_corrupt_rows': sum(r['corrupt_rows'] for r in readers),
        'reader_lost_rows': sum(r['lost_rows'] for r in readers),
        'reader_errors': sum(len(r['errors']) for r in readers),
        'reader_read_s_p95': _pct([x for r in readers for x in r['read_s']], 0.95),
        'compactors': compactors,
        'compactions': sum(c['compactions'] for c in compactors),
        'shards_now': len(cache.list_shards()),
        'tmp_leftovers': len(leftovers),
        'hosts': hosts,
        'distinct_hosts': len(set(hosts['writers']) | set(hosts['readers']) | set(hosts['compactor'])),
        'visibility_lag_s': {
            'all': {'n': len(lag_any), 'p50': _pct(lag_any, 0.5), 'p95': _pct(lag_any, 0.95), 'max': _pct(lag_any, 1.0)},
            'cross_host': {'n': len(lag_cross), 'p50': _pct(lag_cross, 0.5), 'p95': _pct(lag_cross, 0.95),
                           'max': _pct(lag_cross, 1.0),
                           'mean': round(statistics.mean(lag_cross), 3) if lag_cross else None},
        },
    }
    problems = []
    if not writes:
        problems.append('no writes recorded')
    if result['missing_rows'] or result['unexpected_rows']:
        problems.append('cache differs from the union of writes')
    if result['corrupt_rows_final'] or result['reader_corrupt_rows']:
        problems.append('corrupt rows')
    if result['reader_lost_rows']:
        problems.append('a reader lost sight of rows it had seen')
    if result['reader_errors']:
        problems.append('reader errors')
    if any(c['errors'] for c in compactors):
        problems.append('compactor errors')
    if not compactors or not result['compactions']:
        problems.append('no compaction happened: the test did not exercise merging')
    result['problems'] = problems
    result['passed'] = not problems
    result['note'] = ('cross-host lag assumes node clocks are in sync (NTP); a negative or large '
                      'value can be clock skew, not NFS')
    with open(os.path.join(root, 'stress', 'verify.json'), 'w') as fh:
        json.dump(result, fh, indent=1)
    return result


def run_local(root: str, writers: int, readers: int, duration: float, rows: int, interval: float,
              grace: float, min_shards: int) -> dict:
    """All roles as local processes: for a quick check on one host (a VM, a login node)."""
    os.makedirs(root, exist_ok=True)
    cmd = [sys.executable, '-m', 'seqr_ingest.cli', 'cache-stress']
    common = ['--root', root, '--duration', str(duration)]
    logs = _stress_dir(root, 'logs')
    roles = [(f'writer-{w}', ['writer', '--id', str(w), '--rows', str(rows), '--interval', str(interval)])
             for w in range(writers)]
    roles += [(f'reader-{r}', ['reader', '--id', str(r), '--interval', str(interval)]) for r in range(readers)]
    roles.append(('compactor', ['compactor', '--interval', str(max(interval, 0.5)), '--grace', str(grace),
                                '--min-shards', str(min_shards)]))
    procs, log_files = [], []
    try:
        for name, args in roles:
            log = open(os.path.join(logs, f'{name}.log'), 'w')  # noqa: SIM115 - held open while the role runs
            log_files.append(log)
            procs.append(subprocess.Popen(cmd + args + common, stdout=log, stderr=subprocess.STDOUT))
        codes = [p.wait() for p in procs]
    finally:
        for log in log_files:
            log.close()
    if any(codes):
        return {'passed': False, 'problems': [f'role exit codes {codes}']}
    return verify(root)
