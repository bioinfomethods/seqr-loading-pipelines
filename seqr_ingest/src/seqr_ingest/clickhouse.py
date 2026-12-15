"""ClickHouse access for phase 0: read-only baseline export and the K2 assumption checks.

Connects exactly as the loader does (clickhouse_driver, native protocol, the loader's
CLICKHOUSE_* environment variables), so it runs through the same SSH tunnel. Every session is
opened with readonly=2: queries can change settings but cannot write, create or drop anything.
"""

from __future__ import annotations

import contextlib
import json
import os
import socket
import sys
import threading
import time
import uuid
from datetime import datetime, timezone

import pyarrow as pa
import pyarrow.parquet as pq
from clickhouse_driver import Client
from clickhouse_driver.errors import ServerException

QUERY_WITH_SAME_ID_IS_ALREADY_RUNNING = 216
GENOME = 'GRCh38'
DATASET = 'SNV_INDEL'


def env_config() -> dict:
    return {
        'host': os.environ.get('CLICKHOUSE_SERVICE_HOSTNAME', 'localhost'),
        'port': int(os.environ.get('CLICKHOUSE_SERVICE_PORT', '9000')),
        'user': os.environ.get('CLICKHOUSE_WRITER_USER', 'default'),
        'password': os.environ.get('CLICKHOUSE_WRITER_PASSWORD', ''),
        'database': os.environ.get('CLICKHOUSE_DATABASE', 'seqr'),
    }


def connect(cfg: dict, readonly: bool = True, timeout: int = 600) -> Client:
    settings = {'readonly': 2} if readonly else {}
    return Client(
        host=cfg['host'], port=cfg['port'], user=cfg['user'], password=cfg['password'],
        database=cfg['database'], send_receive_timeout=timeout, settings=settings,
        client_name='seqr-ingest-phase0',
    )


def t(name: str, genome: str = GENOME, dataset: str = DATASET) -> str:
    """Backquoted table name as the loader builds it, e.g. `GRCh38/SNV_INDEL/entries`."""
    return f'`{genome}/{dataset}/{name}`'


def _exists(client: Client, table: str, genome: str = GENOME, dataset: str = DATASET) -> bool:
    return bool(client.execute(
        'SELECT count() FROM system.tables WHERE database = currentDatabase() AND name = %(n)s',
        {'n': f'{genome}/{dataset}/{table}'})[0][0])


def _log(msg: str) -> None:
    print(f'[{datetime.now().strftime("%H:%M:%S")}] {msg}', file=sys.stderr, flush=True)


def _write_parquet_stream(client: Client, sql: str, columns: list[str], path: str, batch: int = 200_000,
                          settings: dict | None = None) -> int:
    """Stream a query into a parquet file without holding the result in memory."""
    tmp = path + '.tmp'
    writer = None
    n = 0
    rows: list = []

    def flush():
        nonlocal writer
        if not rows:
            return
        cols = list(zip(*rows, strict=False))
        tbl = pa.table({c: list(v) for c, v in zip(columns, cols, strict=False)})
        if writer is None:
            writer = pq.ParquetWriter(tmp, tbl.schema, compression='zstd')
        writer.write_table(tbl)
        rows.clear()

    for row in client.execute_iter(sql, settings={'max_block_size': 65536, **(settings or {})}):
        rows.append(row)
        n += 1
        if len(rows) >= batch:
            flush()
            if n % 1_000_000 == 0:
                _log(f'  {os.path.basename(path)}: {n:,} rows')
    flush()
    if writer is None:  # empty result: still write a file with the right columns
        pq.write_table(pa.table({c: pa.array([], pa.string()) for c in columns}), tmp)
    else:
        writer.close()
    os.replace(tmp, path)
    return n


def baseline_export(cfg: dict, out_dir: str, genome: str = GENOME, dataset: str = DATASET) -> dict:
    """Save what only ClickHouse holds, before the first wipe. Read-only."""
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(os.path.join(out_dir, 'ddl'), exist_ok=True)
    client = connect(cfg)
    findings = []
    add = lambda level, code, msg: findings.append({'level': level, 'code': code, 'message': msg})
    manifest: dict = {
        'exported_at': datetime.now(timezone.utc).isoformat(),
        'exported_from_host': socket.gethostname(),
        'clickhouse': {'host': cfg['host'], 'port': cfg['port'], 'database': cfg['database'], 'user': cfg['user']},
        'genome': genome, 'dataset': dataset,
    }
    manifest['server_version'] = client.execute('SELECT version()')[0][0]
    manifest['grants'] = [r[0] for r in client.execute('SHOW GRANTS')]

    # 1. Every table: engine, size, DESCRIBE and CREATE statement (pins the real contract)
    tables = client.execute(
        'SELECT name, engine, total_rows, total_bytes FROM system.tables '
        'WHERE database = currentDatabase() ORDER BY name')
    manifest['tables'] = [
        {'name': n, 'engine': e, 'total_rows': r, 'total_bytes': b} for n, e, r, b in tables]
    _log('1/6 schema and DDL; table sizes:')
    for n_, _e, r_, b_ in tables:
        if n_.startswith(f'{genome}/{dataset}/') and r_ is not None:
            _log(f'  {n_}: {r_:,} rows, {(b_ or 0) / 2**30:.1f} GiB')
    schema = {}
    for name, engine, *_ in tables:
        if engine in ('View', 'MaterializedView', 'Dictionary') and not name.startswith(f'{genome}/{dataset}/'):
            continue
        try:
            schema[name] = [
                {'name': r[0], 'type': r[1], 'default_type': r[2], 'default_expression': r[3]}
                for r in client.execute(f'DESCRIBE TABLE `{name}`')]
            ddl = client.execute(f'SHOW CREATE TABLE `{name}`')[0][0]
            ddl = _redact(ddl)
            with open(os.path.join(out_dir, 'ddl', name.replace('/', '__') + '.sql'), 'w') as fh:
                fh.write(ddl + '\n')
        except ServerException as e:
            schema[name] = {'error': str(e).splitlines()[0]}
    with open(os.path.join(out_dir, 'schema.json'), 'w') as fh:
        json.dump(schema, fh, indent=1)

    _log('2/6 dictionaries')
    # 2. Dictionaries: status and memory (answers the gt_stats_dict RAM question)
    manifest['dictionaries'] = [
        dict(zip(('name', 'status', 'type', 'element_count', 'bytes_allocated', 'last_exception'), r, strict=False))
        for r in client.execute(
            'SELECT name, toString(status), type, element_count, bytes_allocated, last_exception '
            'FROM system.dictionaries WHERE database = currentDatabase() ORDER BY name')]
    for d in manifest['dictionaries']:
        if d['last_exception']:
            add('warn', 'dictionary_exception', f"{d['name']}: {d['last_exception'][:200]}")

    _log('3/6 loaded families (one GROUP BY over entries)')
    # 3. Loaded families
    entries = t('entries', genome, dataset)
    n = _write_parquet_stream(
        client,
        f'SELECT project_guid, family_guid, toString(sample_type) AS sample_type, sum(sign) AS rows '
        f'FROM {entries} GROUP BY project_guid, family_guid, sample_type HAVING rows > 0 '
        f'ORDER BY project_guid, family_guid, sample_type',
        ['project_guid', 'family_guid', 'sample_type', 'rows'],
        os.path.join(out_dir, 'loaded_families.parquet'))
    manifest['loaded_families'] = n
    manifest['loaded_projects'] = client.execute(
        f'SELECT count(DISTINCT project_guid) FROM (SELECT project_guid, family_guid, sample_type FROM {entries} '
        f'GROUP BY ALL HAVING sum(sign) > 0)')[0][0]

    _log(f'  {n:,} loaded families')
    _log('4/6 gt_stats by variantId (the server sums and joins before the first row arrives; '
         'then one row per variant comes through the tunnel)')
    # 4. gt_stats by variantId (SummingMergeTree: sum per key, as a merge would)
    key_lookup = t('key_lookup', genome, dataset)
    gt_stats = t('gt_stats', genome, dataset)
    gt_cols = [r[0] for r in client.execute(f'DESCRIBE TABLE {gt_stats}') if r[0] != 'key']
    sums = ', '.join(f'sum(`{c}`) AS `{c}`' for c in gt_cols)
    n = _write_parquet_stream(
        client,
        f'SELECT k.variantId, g.key, {", ".join("g.`" + c + "`" for c in gt_cols)} '
        f'FROM (SELECT key, {sums} FROM {gt_stats} GROUP BY key) g '
        f'LEFT JOIN (SELECT key, variantId FROM {key_lookup}) k ON k.key = g.key ORDER BY g.key',
        ['variantId', 'key', *gt_cols],
        os.path.join(out_dir, 'gt_stats_by_variant.parquet'))
    manifest['gt_stats_rows'] = n
    manifest['gt_stats_columns'] = gt_cols

    _log(f'  {n:,} gt_stats rows')
    _log('5/6 key consistency checks (several full scans of key_lookup)')
    # 5. Key consistency: the facts K2 and the re-key rely on
    kc: dict = {}
    kc['key_lookup_rows'], kc['key_lookup_distinct_keys'], kc['key_min'], kc['key_max'] = client.execute(
        f'SELECT count(), uniqExact(key), min(key), max(key) FROM {key_lookup}')[0]
    kc['keys_mapping_several_variantIds'] = client.execute(
        f'SELECT count() FROM (SELECT key FROM {key_lookup} GROUP BY key HAVING count() > 1)')[0][0]
    kc['key_examples_several_variantIds'] = [list(r) for r in client.execute(
        f'SELECT key, groupArray(variantId) FROM {key_lookup} GROUP BY key HAVING count() > 1 LIMIT 10')]
    kc['annotations_memory_rows'] = client.execute(f'SELECT count() FROM {t("annotations_memory", genome, dataset)}')[0][0]
    kc['key_lookup_keys_without_annotations'] = client.execute(
        f'SELECT count() FROM {key_lookup} WHERE key NOT IN (SELECT key FROM {t("annotations_memory", genome, dataset)})')[0][0]
    kc['entries_keys_without_key_lookup'] = client.execute(
        f'SELECT uniqExact(key) FROM {entries} WHERE key NOT IN (SELECT key FROM {key_lookup})')[0][0]
    kc['gt_stats_keys_without_key_lookup'] = client.execute(
        f'SELECT uniqExact(key) FROM {gt_stats} WHERE key NOT IN (SELECT key FROM {key_lookup})')[0][0]
    kc['density'] = (kc['key_lookup_distinct_keys'] / (kc['key_max'] - kc['key_min'] + 1)) if kc['key_lookup_rows'] else None
    manifest['key_checks'] = kc
    if kc['keys_mapping_several_variantIds']:
        add('fail', 'key_maps_several_variants', f"{kc['keys_mapping_several_variantIds']} keys map to more than one variantId")
    for k in ('key_lookup_keys_without_annotations', 'entries_keys_without_key_lookup', 'gt_stats_keys_without_key_lookup'):
        if kc[k]:
            add('warn', k, f'{kc[k]} ({k.replace("_", " ")})')

    _log('6/6 project assays')
    # 6. Project assays (the LRS rule)
    try:
        manifest['project_assays'] = [
            {'project_guid': p, 'assay': a} for p, a in client.execute('SELECT project_guid, assay FROM seqrdb_project_assay_dict')]
        if not any(r['assay'] == 'LRS' for r in manifest['project_assays']):
            add('info', 'no_lrs_projects', 'no project is marked LRS in seqrdb_project_assay_dict')
    except ServerException as e:
        manifest['project_assays'] = {'error': str(e).splitlines()[0]}
        add('warn', 'no_assay_dict', 'seqrdb_project_assay_dict not readable: migration 0026 not applied?')

    manifest['findings'] = findings
    with open(os.path.join(out_dir, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1, default=str)
    return manifest


def _redact(ddl: str) -> str:
    """Dictionary DDL can embed source credentials."""
    import re
    return re.sub(r"PASSWORD\s+'[^']*'", "PASSWORD '[REDACTED]'", ddl, flags=re.I)


# ------------------------------------------------------------------ K2 assumption checks
def _long_query(seconds: float) -> str:
    # sleepEachRow is capped at 3 s per block, so one row per block keeps any duration legal.
    rows = max(1, int(seconds / 0.25))
    return f'SELECT sum(sleepEachRow(0.25)) FROM numbers({rows}) SETTINGS max_block_size = 1'


def check_query_id_guard(cfg: dict, seconds: float = 8.0) -> dict:
    """K2 relies on ClickHouse refusing a second query with the same query_id while the first
    still runs (replace_running_query = 0). Check that, and that system.processes shows it."""
    qid = f'seqr-ingest-guard-{uuid.uuid4().hex[:12]}'
    result: dict = {'query_id': qid}
    first_error: list = []

    def run_first():
        try:
            connect(cfg).execute(_long_query(seconds), query_id=qid)
        except Exception as e:
            first_error.append(str(e).splitlines()[0])

    th = threading.Thread(target=run_first)
    th.start()
    time.sleep(1.5)
    probe = connect(cfg)
    result['visible_in_system_processes'] = bool(probe.execute(
        'SELECT count() FROM system.processes WHERE query_id = %(q)s', {'q': qid})[0][0])
    replace = probe.execute("SELECT value FROM system.settings WHERE name = 'replace_running_query'")
    result['replace_running_query'] = replace[0][0] if replace else None
    try:
        probe.execute('SELECT 1', query_id=qid)
        result['second_query_refused'] = False
        result['second_query_error'] = None
    except ServerException as e:
        result['second_query_refused'] = e.code == QUERY_WITH_SAME_ID_IS_ALREADY_RUNNING
        result['second_query_error'] = f'code {e.code}: {(e.message or str(e)).strip().splitlines()[0][:200]}'
    th.join()
    result['first_query_error'] = first_error[0] if first_error else None
    result['passed'] = bool(result['second_query_refused'] and result['visible_in_system_processes']
                            and not first_error)
    return result


def hold_query(cfg: dict, seconds: float) -> dict:
    """Run one long query with a printed query_id, for the tunnel-drop experiment: kill the
    tunnel while it runs, reconnect, then run find_query with the same id."""
    qid = f'seqr-ingest-hold-{uuid.uuid4().hex[:12]}'
    print(f'query_id={qid}  started={datetime.now(timezone.utc).isoformat()}  seconds={seconds}', flush=True)
    print('Kill the SSH tunnel now, reopen it, then run:\n'
          f'  seqr-ingest ch find-query {qid}', flush=True)
    try:
        connect(cfg, timeout=int(seconds) + 60).execute(_long_query(seconds), query_id=qid)
        return {'query_id': qid, 'client_saw': 'completed'}
    except Exception as e:
        return {'query_id': qid, 'client_saw': f'{type(e).__name__}: {str(e).splitlines()[0][:200]}'}


def find_query(cfg: dict, query_id: str) -> dict:
    """Is the query still running on the server, and how did it end?"""
    client = connect(cfg)
    running = client.execute(
        'SELECT elapsed, read_rows FROM system.processes WHERE query_id = %(q)s', {'q': query_id})
    # SYSTEM FLUSH LOGS needs a privilege; the log is flushed every few seconds anyway.
    with contextlib.suppress(ServerException):
        client.execute('SYSTEM FLUSH LOGS')
    try:
        log = [
            {'type': str(r[0]), 'event_time': str(r[1]), 'duration_ms': r[2], 'exception_code': r[3], 'exception': r[4]}
            for r in client.execute(
                'SELECT type, event_time, query_duration_ms, exception_code, substring(exception, 1, 200) '
                'FROM system.query_log WHERE query_id = %(q)s ORDER BY event_time_microseconds', {'q': query_id})]
    except ServerException as e:
        log = {'unavailable': f'code {e.code}: {(e.message or str(e)).strip().splitlines()[0][:160]}'}
    return {
        'query_id': query_id,
        'running_now': bool(running),
        'running_elapsed_s': running[0][0] if running else None,
        'query_log': log,
        'how_to_read': ('running_now true after the tunnel dropped: the server kept going, so the K2 '
                        'wait-before-retry guard is needed. A QueryFinish entry: it completed anyway. '
                        'An ExceptionWhileProcessing entry: the server cancelled it on disconnect.'),
    }


def running_queries(cfg: dict, all_clients: bool = False) -> list[dict]:
    """Queries running now: by default only this tool's (what is baseline-export doing?)."""
    client = connect(cfg)
    where = '' if all_clients else "WHERE client_name LIKE '%seqr-ingest%'"
    return [
        dict(zip(('query_id', 'user', 'elapsed_s', 'read_rows', 'total_rows_approx', 'percent', 'memory',
                  'written_rows', 'query'), r, strict=False))
        for r in client.execute(
            'SELECT query_id, user, round(elapsed), read_rows, total_rows_approx, '
            'if(total_rows_approx > 0, round(100 * read_rows / total_rows_approx, 1), NULL), '
            'formatReadableSize(memory_usage), written_rows, substring(query, 1, 160) '
            f'FROM system.processes {where} ORDER BY elapsed DESC')
        if not r[8].startswith('SELECT query_id, user, round(elapsed)')]


def _xpos_of(expr: str) -> str:
    """SQL: the seqr xpos of a variantId 'chrom-pos-ref-alt' (chr prefix optional)."""
    c = f"replaceRegexpOne(splitByChar('-', {expr})[1], '^chr', '')"
    idx = f"multiIf({c} = 'X', 23, {c} = 'Y', 24, {c} IN ('M', 'MT'), 25, toUInt64OrZero({c}))"
    return f"({idx} * 1000000000 + toUInt64OrZero(splitByChar('-', {expr})[2]))"


def key_diagnose(cfg: dict, out_dir: str, genome: str = GENOME, dataset: str = DATASET,
                 bucket: int = 1_000_000) -> dict:
    """Why do keys map to several variants, or to none, and which families does it touch? Read-only.

    Two causes leave different fingerprints:
    - keys handed out twice from a stale high-water mark (overlapping runs, or the HPC
      annotations table out of step with ClickHouse): the variants sharing a key are unrelated
      (different positions) and the colliding keys sit in bands. A variant re-keyed this way
      overwrites its key_lookup row (the primary key is variantId), which leaves its old key
      orphaned in entries and gt_stats.
    - one variant spelled two ways (e.g. with and without a chr prefix): the variants sharing a
      key are at the same position.
    Positions are compared through xpos, which entries and annotations carry, against the
    position spelled in each variantId.
    """
    os.makedirs(out_dir, exist_ok=True)
    client = connect(cfg)
    kl, am, en = (t(x, genome, dataset) for x in ('key_lookup', 'annotations_memory', 'entries'))

    def cols(table):
        return {r[0] for r in client.execute(f'DESCRIBE TABLE {table}')}

    am_xpos, en_xpos = 'xpos' in cols(am), 'xpos' in cols(en)
    big = {'max_execution_time': 0, 'join_algorithm': 'direct,parallel_hash,hash'}
    out: dict = {'genome': genome, 'dataset': dataset, 'bucket_size': bucket}
    colliding = f'(SELECT key, groupArray(variantId) AS v FROM {kl} GROUP BY key HAVING count() > 1)'
    xl = _xpos_of('l.variantId')
    xx = _xpos_of('x')

    _log('1/5 keys shared by several variantIds: what the variants have in common')
    r = client.execute(
        'SELECT count(), sum(length(v)), max(length(v)), '
        f'countIf(arrayUniq(arrayMap(x -> {xx}, v)) = 1), '
        "countIf(arrayUniq(arrayMap(x -> replaceRegexpOne(splitByChar('-', x)[1], '^chr', ''), v)) = 1), "
        "countIf(arrayUniq(arrayMap(x -> replaceRegexpOne(x, '^chr', ''), v)) < length(v)), "
        f'min(key), max(key) FROM {colliding}', settings=big)[0]
    out['collisions'] = dict(zip(
        ('keys', 'variantIds', 'max_variantIds_per_key', 'same_position', 'same_chromosome',
         'same_variant_up_to_chr_prefix', 'min_key', 'max_key'), r, strict=False))

    _log('2/5 where in the key range shared and orphan keys sit')
    hist: dict = {}
    for name, sql in (
            ('all_keys', f'SELECT intDiv(key, {bucket}) AS b, count() FROM {kl} GROUP BY b'),
            ('shared_keys', f'SELECT intDiv(key, {bucket}) AS b, count() FROM {colliding} GROUP BY b'),
            ('orphan_entry_keys', f'SELECT intDiv(key, {bucket}) AS b, uniqExact(key) FROM {en} '
                                  f'WHERE key NOT IN (SELECT key FROM {kl}) GROUP BY b')):
        for b, n in client.execute(sql, settings=big):
            hist.setdefault(b, {'bucket_start': b * bucket})[name] = n
    out['key_histogram'] = [hist[b] for b in sorted(hist)]

    if am_xpos:
        _log('3/5 does each key_lookup row agree with the position of its annotation?')
        r = client.execute(
            f'SELECT count(), countIf(a.key = 0), countIf(a.key != 0 AND a.xpos = {xl}), '
            f'countIf(a.key != 0 AND a.xpos != {xl}) '
            f'FROM {kl} AS l LEFT JOIN {am} AS a ON l.key = a.key', settings=big)[0]
        out['key_lookup_vs_annotations'] = dict(zip(
            ('rows', 'no_annotation', 'position_matches', 'position_differs'), r, strict=False))
        m = f'arrayCount(x -> {xx} = a.xpos, c.v)'
        r = client.execute(
            f'SELECT count(), countIf({m} = 1), countIf({m} = 0), countIf({m} > 1) '
            f'FROM {colliding} AS c LEFT JOIN {am} AS a ON c.key = a.key', settings=big)[0]
        out['shared_keys_vs_annotations'] = dict(zip(
            ('keys', 'annotation_matches_one_variant', 'annotation_matches_none',
             'annotation_matches_several'), r, strict=False))
    else:
        out['key_lookup_vs_annotations'] = {'skipped': 'annotations_memory has no xpos column'}

    if en_xpos and am_xpos:
        _log('4/5 per family: live genotype rows on bad keys (one pass over entries)')
        columns = ['project_guid', 'family_guid', 'sample_type', 'live_rows', 'rows_on_shared_keys',
                   'rows_on_orphan_keys', 'rows_without_annotation', 'rows_annotation_at_other_position']
        n = _write_parquet_stream(
            client,
            'SELECT e.project_guid, e.family_guid, toString(e.sample_type) AS sample_type, '
            'sum(e.sign) AS live_rows, '
            f'sumIf(e.sign, e.key IN (SELECT key FROM {colliding})) AS rows_on_shared_keys, '
            f'sumIf(e.sign, e.key NOT IN (SELECT key FROM {kl})) AS rows_on_orphan_keys, '
            'sumIf(e.sign, a.key = 0) AS rows_without_annotation, '
            'sumIf(e.sign, a.key != 0 AND a.xpos != e.xpos) AS rows_annotation_at_other_position '
            f'FROM {en} AS e LEFT JOIN {am} AS a ON e.key = a.key '
            'GROUP BY e.project_guid, e.family_guid, e.sample_type HAVING live_rows > 0 '
            'ORDER BY e.project_guid, e.family_guid, sample_type',
            columns, os.path.join(out_dir, 'affected_families.parquet'), settings=big)
        fams = pq.read_table(os.path.join(out_dir, 'affected_families.parquet')).to_pylist() if n else []
        bad = [f for f in fams if f['rows_on_shared_keys'] or f['rows_on_orphan_keys']
               or f['rows_annotation_at_other_position']]
        out['families'] = {
            'loaded': len(fams), 'affected': len(bad),
            'live_rows': sum(f['live_rows'] for f in fams),
            **{k: sum(f[k] for f in fams) for k in columns[4:]},
            'by_project': _by_project(bad),
        }
    else:
        out['families'] = {'skipped': 'entries or annotations_memory has no xpos column'}

    _log('5/5 reading the results')
    out['reading'] = _key_verdict(out)
    with open(os.path.join(out_dir, 'key_diagnose.json'), 'w') as fh:
        json.dump(out, fh, indent=1, default=str)
    return out


def _by_project(fams: list[dict]) -> list[dict]:
    agg: dict = {}
    for f in fams:
        p = agg.setdefault(f['project_guid'], {'project_guid': f['project_guid'], 'families': 0, 'bad_rows': 0})
        p['families'] += 1
        p['bad_rows'] += (f['rows_on_shared_keys'] + f['rows_on_orphan_keys']
                          + f['rows_annotation_at_other_position'])
    return sorted(agg.values(), key=lambda p: -p['bad_rows'])


def _key_verdict(o: dict) -> list[str]:
    c = o['collisions']
    if not c['keys']:
        return ['No key is shared by several variantIds.']
    notes = []
    same = c['same_position'] / c['keys']
    if same > 0.9:
        notes.append('Variants sharing a key are at the same position: one variant spelled two ways '
                     '(see same_variant_up_to_chr_prefix), not keys handed out twice.')
    elif same < 0.1:
        notes.append('Variants sharing a key are at unrelated positions: keys were handed out twice from a '
                     'stale high-water mark (overlapping runs, or the HPC annotations table out of step with '
                     'ClickHouse). key_histogram shows which key ranges.')
    else:
        notes.append(f'{same:.0%} of shared keys join variants at the same position, the rest unrelated '
                     'variants: more than one cause.')
    sk = o.get('shared_keys_vs_annotations') or {}
    if sk.get('keys'):
        notes.append(f"For {sk['annotation_matches_one_variant']:,} of {sk['keys']:,} shared keys the annotation "
                     'belongs to exactly one of the variants; the others are shown with that annotation.')
    f = o.get('families') or {}
    if f.get('loaded'):
        notes.append(f"{f['affected']} of {f['loaded']} loaded families have genotype rows on a shared, orphan "
                     'or mis-positioned key (affected_families.parquet).')
    return notes


def ch_check(cfg: dict) -> dict:
    client = connect(cfg)
    out = {
        'server_version': client.execute('SELECT version()')[0][0],
        'database': client.execute('SELECT currentDatabase()')[0][0],
        'user': client.execute('SELECT currentUser()')[0][0],
        'tables_present': {},
    }
    for name in ('entries', 'key_lookup', 'annotations_memory', 'annotations_disk', 'transcripts', 'gt_stats', 'project_gt_stats'):
        out['tables_present'][name] = _exists(client, name)
    out['query_id_guard'] = check_query_id_guard(cfg)
    out['passed'] = out['query_id_guard']['passed'] and all(out['tables_present'].values())
    return out
