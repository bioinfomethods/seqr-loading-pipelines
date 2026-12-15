"""Key assignment inside the loader (K2) for key-free runs (run contract 2).

A contract 2 run carries variantIds but no keys. Before the normal load, `assign_keys` gives
every variant that `key_lookup` does not know yet the next keys, in (xpos, variantId) order,
and builds keyed copies of the run's three parquet files in the persistent keying database.
`TableNameBuilder.src_table` then points the unchanged load at those copies.

Everything runs as server-side SQL: no variantIds or keys cross the client connection.

Safety, in the order it is applied:
- a lease row per dataset, so two different runs do not key at the same time (a check, not a
  lock: the SLURM singleton load queue is the primary guard);
- a wait until no keying statement of any run is still running on the server, which covers a
  statement left running behind a half-open SSH tunnel;
- every keying statement carries a deterministic query_id with replace_running_query=0, so the
  server refuses a duplicate of a statement that is still running;
- new keys start above max(key) of key_lookup, the one record of keys. A crash part-way through
  the key_lookup insert is safe: the retry skips variants that already have keys and starts
  above the highest key written, so at worst it leaves a gap;
- row-count and key checks after keying, and again after the load.
"""

from __future__ import annotations

import os
import socket
import time

from v03_pipeline.lib.core import DatasetType
from v03_pipeline.lib.core.environment import Env
from v03_pipeline.lib.logger import get_logger
from v03_pipeline.lib.misc.clickhouse import (
    ClickHouseTable,
    TableNameBuilder,
    keying_database,
    logged_query,
)

logger = get_logger(__name__)

RUN_CONTRACT_KEYED = 1
RUN_CONTRACT_KEY_FREE = 2
MAX_KEY = 2**32 - 1
LEASE_S = int(os.environ.get('CLICKHOUSE_KEYING_LEASE_S', str(12 * 3600)))
WAIT_FOR_KEYING_S = int(os.environ.get('CLICKHOUSE_KEYING_WAIT_S', '1800'))
KEYING_QUERY_MARK = '-keying-'
# Direct joins read key_lookup by its primary key (RocksDB point reads) instead of building a
# hash table of the whole table. 'direct' alone: fail rather than silently fall back to a
# 35M-row hash join.
DIRECT_JOIN = {'join_algorithm': 'direct', 'join_use_nulls': 1}

RUN_FILES = {
    'new_variants': ClickHouseTable.KEY_LOOKUP,
    'new_transcripts': ClickHouseTable.TRANSCRIPTS,
    'new_entries': ClickHouseTable.ENTRIES,
}
# The destination tables that read each file: their column types become the keyed copy's.
READERS = {
    'new_variants': [
        ClickHouseTable.KEY_LOOKUP,
        ClickHouseTable.ANNOTATIONS_MEMORY,
        ClickHouseTable.ANNOTATIONS_DISK,
    ],
    'new_transcripts': [ClickHouseTable.TRANSCRIPTS],
    'new_entries': [ClickHouseTable.ENTRIES],
}


class KeyingError(Exception):
    pass


def dataset_label(table_name_builder: TableNameBuilder) -> str:
    return f'{table_name_builder.reference_genome.value}/{table_name_builder.dataset_type.value}'


def keying_query_id(table_name_builder: TableNameBuilder, step: str) -> str:
    return f'{table_name_builder.run_id_hash}{KEYING_QUERY_MARK}{step}'


def keying_query(
    table_name_builder: TableNameBuilder,
    step: str,
    query: str,
    params=None,
    settings=None,
):
    return logged_query(
        query,
        params,
        query_id=keying_query_id(table_name_builder, step),
        settings={'replace_running_query': 0, **(settings or {})},
    )


def _columns(table: str) -> list[str]:
    return [r[0] for r in logged_query(f'DESCRIBE TABLE {table}')]


def run_contract(table_name_builder: TableNameBuilder) -> int:
    """2 when the run's new_variants file has no key column. Read through ClickHouse, which is
    the side that can reach the run directory (HPC cannot reach S3)."""
    if table_name_builder.dataset_type != DatasetType.SNV_INDEL:
        return RUN_CONTRACT_KEYED
    unkeyed = TableNameBuilder(
        table_name_builder.reference_genome,
        table_name_builder.dataset_type,
        table_name_builder.run_id,
    )
    cols = _columns(unkeyed.src_table(ClickHouseTable.KEY_LOOKUP))
    return RUN_CONTRACT_KEYED if 'key' in cols else RUN_CONTRACT_KEY_FREE


def ensure_keying_tables() -> None:
    db = keying_database()
    logged_query(f'CREATE DATABASE IF NOT EXISTS {db}')
    logged_query(
        f"""
        CREATE TABLE IF NOT EXISTS {db}.lease (
            dataset String,
            owner String,
            run_id String,
            host String,
            ts DateTime64(3) DEFAULT now64(3),
            expires DateTime64(3),
            released UInt8
        ) ENGINE = MergeTree ORDER BY (dataset, owner, ts)
        """,
    )


def keyed_run_conflicts(table_name_builder: TableNameBuilder) -> int:
    """For a run that carries its own keys (from Hail): how many of its (key, variantId) pairs
    disagree with key_lookup. A pair is safe when key_lookup maps it the same way, or knows
    neither the variant nor the key. Anything else would give a key two variants, or a variant
    two keys. Scans key_lookup once, which is fine for the rare legacy SNV/indel load."""
    src = table_name_builder.src_table(ClickHouseTable.KEY_LOOKUP)
    key_lookup = table_name_builder.dst_table(ClickHouseTable.KEY_LOOKUP)
    return logged_query(
        f"""
        SELECT count()
        FROM {src} AS src
        LEFT JOIN {key_lookup} AS k ON assumeNotNull(src.variantId) = k.variantId
        WHERE (k.key IS NOT NULL AND k.key != toUInt32(src.key))
           OR (k.key IS NULL AND toUInt32(src.key) IN (SELECT key FROM {key_lookup}))
        """,
        settings=DIRECT_JOIN,
    )[0][0]


def active_lease_owners(
    table_name_builder: TableNameBuilder,
) -> list[tuple[str, str, str]]:
    return logged_query(
        f"""
        SELECT owner, argMax(run_id, ts), argMax(host, ts)
        FROM {keying_database()}.lease
        WHERE dataset = %(d)s
        GROUP BY owner
        HAVING argMax(released, ts) = 0 AND argMax(expires, ts) > now64(3)
        """,
        {'d': dataset_label(table_name_builder)},
    )


def _lease_row(table_name_builder: TableNameBuilder, released: int) -> None:
    logged_query(
        f"""
        INSERT INTO {keying_database()}.lease (dataset, owner, run_id, host, expires, released)
        VALUES (%(d)s, %(o)s, %(r)s, %(h)s, now64(3) + toIntervalSecond(%(s)s), %(rel)s)
        """,
        {
            'd': dataset_label(table_name_builder),
            'o': table_name_builder.run_id_hash,
            'r': table_name_builder.run_id,
            'h': socket.gethostname(),
            's': LEASE_S,
            'rel': released,
        },
    )


def take_lease(table_name_builder: TableNameBuilder) -> None:
    others = [
        o
        for o in active_lease_owners(table_name_builder)
        if o[0] != table_name_builder.run_id_hash
    ]
    if others:
        msg = (
            f'Another load holds the keying lease for {dataset_label(table_name_builder)}: '
            f'{others}. If that load is dead, release it with '
            f'release_lease(TableNameBuilder(..., run_id=<its run_id>)) or wait for it to expire.'
        )
        raise KeyingError(msg)
    _lease_row(table_name_builder, released=0)
    # Insert-then-check narrows the race between two loads checking at the same moment.
    others = [
        o
        for o in active_lease_owners(table_name_builder)
        if o[0] != table_name_builder.run_id_hash
    ]
    if others:
        _lease_row(table_name_builder, released=1)
        msg = f'Lost the keying lease race for {dataset_label(table_name_builder)} to {others}'
        raise KeyingError(msg)


def release_lease(table_name_builder: TableNameBuilder) -> None:
    _lease_row(table_name_builder, released=1)


def running_keying_queries() -> list[tuple[str, float]]:
    return logged_query(
        'SELECT query_id, elapsed FROM system.processes WHERE query_id LIKE %(m)s',
        {'m': f'%{KEYING_QUERY_MARK}%'},
    )


def wait_for_running_keying(
    timeout_s: int = WAIT_FOR_KEYING_S,
    poll_s: float = 5.0,
) -> None:
    """Wait until no keying statement of any run is running. A statement left behind a dead
    tunnel can still be writing key_lookup; keying again before it ends could give a variant
    two keys."""
    deadline = time.monotonic() + timeout_s
    while True:
        running = running_keying_queries()
        if not running:
            return
        if time.monotonic() > deadline:
            msg = (
                f'Keying statements still running after {timeout_s}s: {running}. '
                'Check them with system.processes; KILL QUERY only if they are known to be orphans.'
            )
            raise KeyingError(msg)
        logger.warning(f'Waiting for running keying statements: {running}')
        time.sleep(poll_s)


def read_structure(
    table_name_builder: TableNameBuilder,
    table_name: str,
    src: str,
) -> str:
    """Explicit structure for reading a run file: each column the destination tables have
    takes their type, the rest keep the inferred type. With it the parquet reader matches
    columns and nested struct fields by name, exactly as a load straight from the file does
    (there the structure comes from the insertion table). A MergeTree copy made with inferred
    types would keep the file's struct field order, and a later positional cast could swap
    fields."""
    dst_types: dict[str, str] = {}
    for clickhouse_table in READERS[table_name]:
        dst = table_name_builder.dst_table(clickhouse_table)
        for name, col_type, *_ in logged_query(f'DESCRIBE TABLE {dst}'):
            if name in dst_types and dst_types[name] != col_type:
                logger.warning(
                    f'{name} is {dst_types[name]} in one destination and {col_type} in '
                    f'{dst}: the keyed copy keeps {dst_types[name]}',
                )
            dst_types.setdefault(name, col_type)
    return ', '.join(
        f'`{name}` {dst_types.get(name, col_type)}'
        for name, col_type, *_ in logged_query(f'DESCRIBE TABLE {src}')
    )


def keyed_select(src_cols: list[str], table_name: str) -> str:
    """The legacy column order: new_variants gains key first; transcripts and entries put key
    where variantId was."""
    if table_name == 'new_variants':
        return 'k.key AS key, ' + ', '.join(f'src.`{c}`' for c in src_cols)
    return ', '.join(
        'k.key AS key' if c == 'variantId' else f'src.`{c}`' for c in src_cols
    )


def assign_keys(table_name_builder: TableNameBuilder) -> dict:
    """Key a contract 2 run. Returns counts; leaves table_name_builder pointing at the keyed
    copies. Safe to re-run: variants keyed by an earlier attempt are found again, not re-keyed."""
    tnb = table_name_builder
    unkeyed = TableNameBuilder(tnb.reference_genome, tnb.dataset_type, tnb.run_id)
    key_lookup = tnb.dst_table(ClickHouseTable.KEY_LOOKUP)
    src_variants = unkeyed.src_table(ClickHouseTable.KEY_LOOKUP)
    new_ids = tnb.keyed_table('new_ids')
    variant_cols = _columns(src_variants)
    xpos = 'ifNull(xpos, 0)' if 'xpos' in variant_cols else '0'

    # 1. Variants key_lookup does not know yet.
    keying_query(
        tnb,
        'new_ids',
        f"""
        CREATE OR REPLACE TABLE {new_ids} ENGINE = MergeTree ORDER BY (xpos, variantId) AS
        SELECT DISTINCT assumeNotNull(src.variantId) AS variantId, toUInt64({xpos}) AS xpos
        FROM {src_variants} AS src
        LEFT JOIN {key_lookup} AS k ON assumeNotNull(src.variantId) = k.variantId
        WHERE k.key IS NULL AND src.variantId IS NOT NULL
        """,
        settings=DIRECT_JOIN,
    )
    n_new = logged_query(f'SELECT count() FROM {new_ids}')[0][0]
    out = {'new_keys': n_new}

    if n_new:
        # 2. New keys in (xpos, variantId) order, above every key key_lookup holds. The lease
        #    and the wait above mean nothing else is writing key_lookup now.
        hw = logged_query(f'SELECT max(key) FROM {key_lookup}')[0][0] or 0
        if hw + n_new > MAX_KEY:
            msg = f'Key space exhausted: max key {hw} + {n_new} new keys exceeds UInt32'
            raise KeyingError(msg)
        keying_query(
            tnb,
            'key_lookup',
            f"""
            INSERT INTO {key_lookup} (variantId, key)
            SELECT variantId, toUInt32({hw} + row_number() OVER (ORDER BY xpos, variantId))
            FROM {new_ids}
            """,
        )
        out.update({'first_key': hw + 1, 'last_key': hw + n_new})

    # 3. Keyed copies of the three files, in the legacy column order.
    for table_name, clickhouse_table in RUN_FILES.items():
        src = unkeyed.src_table(clickhouse_table)
        cols = _columns(src)
        if 'variantId' not in cols:
            msg = f'{table_name} of run {tnb.run_id} has no variantId column; is it a contract 2 run?'
            raise KeyingError(msg)
        dst = tnb.keyed_table(table_name)
        typed_src = unkeyed.src_table(
            clickhouse_table,
            structure=read_structure(tnb, table_name, src),
        )
        keying_query(
            tnb,
            table_name,
            f"""
            CREATE OR REPLACE TABLE {dst} ENGINE = MergeTree ORDER BY tuple() AS
            SELECT {keyed_select(cols, table_name)}
            FROM {typed_src} AS src
            LEFT JOIN {key_lookup} AS k ON assumeNotNull(src.variantId) = k.variantId
            """,
            settings=DIRECT_JOIN,
        )
        n_src = logged_query(f'SELECT count() FROM {src}')[0][0]
        n_dst, n_null = logged_query(
            f'SELECT count(), countIf(key IS NULL) FROM {dst}',
        )[0]
        if n_src != n_dst or n_null:
            msg = (
                f'Keying {table_name} of run {tnb.run_id}: {n_src} source rows, {n_dst} keyed rows, '
                f'{n_null} without a key'
            )
            raise KeyingError(msg)
        out[f'{table_name}_rows'] = n_dst

    # 4. One key per variantId within the run, and no key shared by two of the run's variants.
    n_ids, n_keys = logged_query(
        f'SELECT uniqExact(variantId), uniqExact(key) FROM {tnb.keyed_table("new_variants")}',
    )[0]
    if n_ids != n_keys:
        msg = f'Run {tnb.run_id}: {n_ids} variantIds but {n_keys} keys after keying'
        raise KeyingError(msg)
    logger.info(f'Keyed run {tnb.run_id}: {out}')
    return out


def verify_keys_unchanged(table_name_builder: TableNameBuilder) -> None:
    """After the load: key_lookup still maps each of the run's variants to the key its entries
    were loaded with. A mismatch means something re-keyed a variant during the load."""
    tnb = table_name_builder
    n = logged_query(
        f"""
        SELECT count()
        FROM {tnb.keyed_table('new_variants')} AS v
        LEFT JOIN {tnb.dst_table(ClickHouseTable.KEY_LOOKUP)} AS k ON assumeNotNull(v.variantId) = k.variantId
        WHERE k.key IS NULL OR k.key != v.key
        """,
        settings=DIRECT_JOIN,
    )[0][0]
    if n:
        msg = f'Run {tnb.run_id}: {n} variants changed key during the load'
        raise KeyingError(msg)


def drop_keyed_tables(table_name_builder: TableNameBuilder) -> None:
    for table_name in ('new_ids', *RUN_FILES):
        logged_query(
            f'DROP TABLE IF EXISTS {table_name_builder.keyed_table(table_name)}',
        )


def check_project_assay(project_guids: list[str], assay: str) -> None:
    """A run's assay must match its projects' assay: LRS and short-read WGS both load as
    sample_type WGS and are told apart only by project (seqrdb_project_assay_dict)."""
    rows = logged_query(
        f"""
        SELECT p, dictGetOrDefault('{Env.CLICKHOUSE_DATABASE}.seqrdb_project_assay_dict', 'assay', p, '')
        FROM (SELECT arrayJoin(%(p)s) AS p)
        """,
        {'p': project_guids},
    )
    wrong = [(p, a) for p, a in rows if a != assay]
    if wrong:
        msg = f"Run assay '{assay}' does not match the project assay of {wrong}"
        raise KeyingError(msg)
