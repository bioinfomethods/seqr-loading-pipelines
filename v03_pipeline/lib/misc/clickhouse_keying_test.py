import os
from unittest.mock import patch

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from v03_pipeline.lib.core import DatasetType, ReferenceGenome
from v03_pipeline.lib.core.environment import Env
from v03_pipeline.lib.misc import clickhouse_keying as keying
from v03_pipeline.lib.misc import clickhouse_test
from v03_pipeline.lib.misc.clickhouse import (
    ClickhouseReferenceDataset,
    TableNameBuilder,
    get_clickhouse_client,
    keying_database,
    load_complete_run,
)
from v03_pipeline.lib.paths import (
    new_entries_parquet_path,
    new_transcripts_parquet_path,
    new_variants_parquet_path,
)

TEST_RUN_ID = clickhouse_test.TEST_RUN_ID
V2_RUN = 'v2_run_a'
V2_RUN_B = 'v2_run_b'
DB = Env.CLICKHOUSE_DATABASE

ENTRIES_SCHEMA = pa.schema(
    [
        ('variantId', pa.string()),
        ('project_guid', pa.string()),
        ('family_guid', pa.string()),
        ('xpos', pa.int64()),
        ('sample_type', pa.string()),
        ('geneIds', pa.list_(pa.string())),
        # Struct fields in the opposite order to the table's tuple: they must be matched by
        # name, as a load straight from the file does.
        ('calls', pa.list_(pa.struct([('gt', pa.int64()), ('sampleId', pa.string())]))),
        ('sign', pa.int64()),
    ],
)


def write_parquet(df: pd.DataFrame, path: str, schema=None) -> None:
    os.makedirs(path, exist_ok=True)
    table = pa.Table.from_pandas(df, schema=schema, preserve_index=False)
    pq.write_table(table, os.path.join(path, 'part-0.parquet'))


def write_v2_run(
    run_id: str,
    variants: list[tuple[str, int]],
    family: str,
    project: str = 'project_d',
    keys: dict[str, int] | None = None,
):
    """A key-free run: (variantId, xpos) per variant, one entries row per variant for family.
    With keys, the same run in the legacy (Hail) form: key first in new_variants, and in place
    of variantId in transcripts and entries."""
    g, d = ReferenceGenome.GRCh38, DatasetType.SNV_INDEL
    ids = [v for v, _ in variants]
    variants_df = pd.DataFrame(
        {
            'xpos': [x for _, x in variants],
            'variantId': ids,
            'populations': [{'gnomad_genomes': {'filter_af': 0.1}} for _ in variants],
        },
    )
    transcripts_df = pd.DataFrame(
        {'variantId': ids, 'transcripts': [f't-{v}' for v in ids]},
    )
    entries_df = pd.DataFrame(
        {
            'variantId': ids,
            'project_guid': [project] * len(variants),
            'family_guid': [family] * len(variants),
            'xpos': [x for _, x in variants],
            'sample_type': ['WES'] * len(variants),
            'geneIds': [['GENE1'] for _ in variants],
            'calls': [[(1, f'{family}_s1')] for _ in variants],
            'sign': [1] * len(variants),
        },
    )
    entries_schema = ENTRIES_SCHEMA
    if keys is not None:
        variants_df.insert(0, 'key', [keys[v] for v in ids])
        for df in (transcripts_df, entries_df):
            df['variantId'] = [keys[v] for v in ids]
            df.rename(columns={'variantId': 'key'}, inplace=True)
        entries_schema = pa.schema(
            [
                pa.field('key', pa.int64()) if f.name == 'variantId' else f
                for f in ENTRIES_SCHEMA
            ],
        )
    write_parquet(variants_df, new_variants_parquet_path(g, d, run_id))
    write_parquet(transcripts_df, new_transcripts_parquet_path(g, d, run_id))
    write_parquet(entries_df, new_entries_parquet_path(g, d, run_id), entries_schema)


VARIANTS_A = [('2-4-A-T', 2000000004), ('1-3-A-C', 1000000003), ('1-1-G-A', 1000000001)]
VARIANTS_B = [('1-3-A-C', 1000000003), ('X-7-C-T', 23000000007)]


class ClickhouseKeyingTest(clickhouse_test.ClickhouseTest):
    # The loader suite's tables and fixtures; its own tests are switched off below.
    # Patches start here rather than as class decorators: a class-level patch also appends
    # itself to the parent's already-patched test functions.
    def setUp(self):
        super().setUp()
        for patcher in (
            patch('v03_pipeline.lib.misc.retry.time.sleep'),
            patch.object(
                ClickhouseReferenceDataset,
                'for_reference_genome_dataset_type',
                return_value=[],
            ),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def tearDown(self):
        super().tearDown()
        get_clickhouse_client().execute(f'DROP DATABASE IF EXISTS {keying_database()}')

    def q(self, sql, params=None):
        return get_clickhouse_client().execute(sql, params)

    def key_lookup(self) -> dict[str, int]:
        return dict(
            self.q(f'SELECT variantId, key FROM {DB}.`GRCh38/SNV_INDEL/key_lookup`'),
        )

    def load(self, run_id, families, **kw):
        load_complete_run(
            ReferenceGenome.GRCh38,
            DatasetType.SNV_INDEL,
            run_id,
            ['project_d'],
            families,
            **kw,
        )

    def test_contract_detection(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')

        def tnb(run_id):
            return TableNameBuilder(
                ReferenceGenome.GRCh38,
                DatasetType.SNV_INDEL,
                run_id,
            )

        self.assertEqual(keying.run_contract(tnb(V2_RUN)), keying.RUN_CONTRACT_KEY_FREE)
        self.assertEqual(
            keying.run_contract(tnb(TEST_RUN_ID)),
            keying.RUN_CONTRACT_KEYED,
        )

    def test_v2_load_keys_in_position_order(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        # Keys from 1, ordered by xpos within the run.
        self.assertEqual(self.key_lookup(), {'1-1-G-A': 1, '1-3-A-C': 2, '2-4-A-T': 3})
        self.assertCountEqual(
            self.q(
                f'SELECT key, variantId FROM {DB}.`GRCh38/SNV_INDEL/annotations_memory`',
            ),
            [(1, '1-1-G-A'), (2, '1-3-A-C'), (3, '2-4-A-T')],
        )
        self.assertCountEqual(
            self.q(f'SELECT key, transcripts FROM {DB}.`GRCh38/SNV_INDEL/transcripts`'),
            [(1, 't-1-1-G-A'), (2, 't-1-3-A-C'), (3, 't-2-4-A-T')],
        )
        # Entries carry each variant's key, xpos agrees, and calls were matched by field name.
        self.assertCountEqual(
            self.q(
                f'SELECT key, xpos, geneId_ids, calls FROM {DB}.`GRCh38/SNV_INDEL/entries` FINAL '
                "WHERE family_guid = 'family_v1'",
            ),
            [
                (1, 1000000001, [123], [('family_v1_s1', 'HET')]),
                (2, 1000000003, [123], [('family_v1_s1', 'HET')]),
                (3, 2000000004, [123], [('family_v1_s1', 'HET')]),
            ],
        )
        self.assertCountEqual(
            self.q(
                f'SELECT key, ac_wes FROM {DB}.`GRCh38/SNV_INDEL/gt_stats` FINAL WHERE ac_wes > 0',
            ),
            [(1, 1), (2, 1), (3, 1)],
        )
        # Keyed copies dropped; lease released.
        self.assertEqual(
            self.q(
                'SELECT count() FROM system.tables WHERE database = %(d)s AND name LIKE %(p)s',
                {'d': keying_database(), 'p': '%/new_%'},
            ),
            [(0,)],
        )
        tnb = TableNameBuilder(ReferenceGenome.GRCh38, DatasetType.SNV_INDEL, V2_RUN)
        self.assertEqual(keying.active_lease_owners(tnb), [])

    def test_rerun_allocates_no_keys(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        before = self.key_lookup()
        self.load(V2_RUN, ['family_v1'])
        self.assertEqual(self.key_lookup(), before)
        self.assertEqual(
            self.q(
                f"SELECT count() FROM {DB}.`GRCh38/SNV_INDEL/entries` FINAL WHERE family_guid = 'family_v1'",
            ),
            [(3,)],
        )

    def test_second_run_reuses_shared_variants(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        write_v2_run(V2_RUN_B, VARIANTS_B, 'family_v2')
        self.load(V2_RUN, ['family_v1'])
        self.load(V2_RUN_B, ['family_v2'])
        self.assertEqual(
            self.key_lookup(),
            {'1-1-G-A': 1, '1-3-A-C': 2, '2-4-A-T': 3, 'X-7-C-T': 4},
        )
        self.assertCountEqual(
            self.q(
                f'SELECT key, ac_wes FROM {DB}.`GRCh38/SNV_INDEL/gt_stats` FINAL WHERE ac_wes > 0',
            ),
            [(1, 1), (2, 2), (3, 1), (4, 1)],
        )

    def test_keys_continue_above_existing_keys(self):
        # A database first loaded by Hail runs: the loader continues above their keys.
        self.q(
            f"INSERT INTO {DB}.`GRCh38/SNV_INDEL/key_lookup` VALUES ('1-3-A-C', 100)",
        )
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        self.assertEqual(
            self.key_lookup(),
            {'1-1-G-A': 101, '1-3-A-C': 100, '2-4-A-T': 102},
        )

    def crash_once_at(self, failing_step):
        real = keying.keying_query
        calls = {'n': 0}

        def crash_once(tnb, step, *a, **kw):
            if step == failing_step and not calls['n']:
                calls['n'] += 1
                msg = 'connection lost'
                raise ConnectionError(msg)
            return real(tnb, step, *a, **kw)

        return patch.object(keying, 'keying_query', side_effect=crash_once)

    def test_crash_before_key_lookup_insert_changes_nothing(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        with self.crash_once_at('key_lookup'):
            self.load(V2_RUN, ['family_v1'])  # the retry decorator re-runs it
        self.assertEqual(self.key_lookup(), {'1-1-G-A': 1, '1-3-A-C': 2, '2-4-A-T': 3})
        self.assertCountEqual(
            self.q(
                f"SELECT key FROM {DB}.`GRCh38/SNV_INDEL/entries` FINAL WHERE family_guid = 'family_v1'",
            ),
            [(1,), (2,), (3,)],
        )

    def test_partial_key_lookup_insert_leaves_a_gap_not_a_collision(self):
        # A key_lookup insert cut off part-way: only the variant given key 3 was written.
        self.q(f"INSERT INTO {DB}.`GRCh38/SNV_INDEL/key_lookup` VALUES ('2-4-A-T', 3)")
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        # The retry keeps the written key and continues above it: keys 1 and 2 are a gap.
        self.assertEqual(self.key_lookup(), {'1-1-G-A': 4, '1-3-A-C': 5, '2-4-A-T': 3})
        self.assertCountEqual(
            self.q(
                f"SELECT key FROM {DB}.`GRCh38/SNV_INDEL/entries` FINAL WHERE family_guid = 'family_v1'",
            ),
            [(3,), (4,), (5,)],
        )

    def test_crash_after_key_lookup_is_idempotent(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        with self.crash_once_at('new_entries'):
            self.load(V2_RUN, ['family_v1'])
        self.assertEqual(self.key_lookup(), {'1-1-G-A': 1, '1-3-A-C': 2, '2-4-A-T': 3})

    def test_keyed_run_refused_when_its_keys_disagree(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])  # 1-1-G-A=1, 1-3-A-C=2, 2-4-A-T=3
        # Key 2 already belongs to 1-3-A-C.
        write_v2_run(
            'hail_clash',
            [('X-7-C-T', 23000000007)],
            'family_v2',
            keys={'X-7-C-T': 2},
        )
        with self.assertRaises(keying.KeyingError):
            self.load('hail_clash', ['family_v2'])
        # 1-1-G-A is already key 1.
        write_v2_run(
            'hail_rekey',
            [('1-1-G-A', 1000000001)],
            'family_v2',
            keys={'1-1-G-A': 9},
        )
        with self.assertRaises(keying.KeyingError):
            self.load('hail_rekey', ['family_v2'])
        self.assertEqual(len(self.key_lookup()), 3)

    def test_keyed_run_accepted_when_its_keys_agree(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        # Same mapping for a known variant, and a new variant on an unused key.
        write_v2_run(
            'hail_ok',
            [('1-1-G-A', 1000000001), ('X-7-C-T', 23000000007)],
            'family_v2',
            keys={'1-1-G-A': 1, 'X-7-C-T': 10},
        )
        self.load('hail_ok', ['family_v2'])
        self.assertEqual(self.key_lookup()['X-7-C-T'], 10)

    def test_lease_held_by_another_run(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        keying.ensure_keying_tables()
        other = TableNameBuilder(
            ReferenceGenome.GRCh38,
            DatasetType.SNV_INDEL,
            'someone_else',
        )
        keying.take_lease(other)
        with self.assertRaises(keying.KeyingError):
            self.load(V2_RUN, ['family_v1'])
        self.assertEqual(self.key_lookup(), {})
        keying.release_lease(other)
        self.load(V2_RUN, ['family_v1'])
        self.assertEqual(len(self.key_lookup()), 3)

    def test_waits_for_running_keying_statements(self):
        with patch.object(
            keying,
            'running_keying_queries',
            side_effect=[[('abc-keying-key_lookup', 12.0)], []],
        ) as running:
            keying.wait_for_running_keying(timeout_s=60, poll_s=0)
        self.assertEqual(running.call_count, 2)
        with (
            patch.object(
                keying,
                'running_keying_queries',
                return_value=[('abc-keying-key_lookup', 1.0)],
            ),
            self.assertRaises(keying.KeyingError),
        ):
            keying.wait_for_running_keying(timeout_s=0, poll_s=0)

    def test_keying_statements_carry_query_ids(self):
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        seen = []
        real = keying.logged_query

        def spy(query, params=None, **kw):
            if kw.get('query_id'):
                seen.append(
                    (kw['query_id'], kw['settings'].get('replace_running_query')),
                )
            return real(query, params, **kw)

        with patch.object(keying, 'logged_query', side_effect=spy):
            self.load(V2_RUN, ['family_v1'])
        h = TableNameBuilder(
            ReferenceGenome.GRCh38,
            DatasetType.SNV_INDEL,
            V2_RUN,
        ).run_id_hash
        self.assertEqual(
            [q for q, _ in seen],
            [
                f'{h}-keying-{s}'
                for s in (
                    'new_ids',
                    'key_lookup',
                    'new_variants',
                    'new_transcripts',
                    'new_entries',
                )
            ],
        )
        self.assertTrue(all(r == 0 for _, r in seen))

    def snapshot(self) -> dict:
        """Every row of every SNV_INDEL table, collapsed tables after FINAL."""
        tables = self.q(
            'SELECT name, engine FROM system.tables WHERE database = %(d)s '
            "AND name LIKE 'GRCh38/SNV_INDEL/%%' "
            "AND engine NOT IN ('MaterializedView', 'View', 'Dictionary')",
            {'d': DB},
        )
        return {
            name: sorted(
                map(
                    repr,
                    self.q(
                        f'SELECT * FROM {DB}.`{name}`'
                        + (
                            ' FINAL'
                            if engine in ('CollapsingMergeTree', 'SummingMergeTree')
                            else ''
                        ),
                    ),
                ),
            )
            for name, engine in tables
        }

    def test_key_free_run_loads_like_the_keyed_run(self):
        # Phase 4 exit criterion: a key-free run loads exactly as the same run with keys
        # does, when the loader picks the keys the legacy run carried.
        keys = {'1-1-G-A': 1, '1-3-A-C': 2, '2-4-A-T': 3}
        write_v2_run('legacy_form', VARIANTS_A, 'family_v1', keys=keys)
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load('legacy_form', ['family_v1'])
        legacy = self.snapshot()
        self.tearDown()
        self.setUp()
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        self.load(V2_RUN, ['family_v1'])
        self.assertEqual(self.snapshot(), legacy)
        self.assertTrue(any(legacy.values()))

    def test_project_assay_must_match(self):
        self.q(
            f'CREATE TABLE {DB}.assay_src (project_guid String, assay String) ENGINE = Memory',
        )
        self.q(f"INSERT INTO {DB}.assay_src VALUES ('project_d', 'LRS')")
        self.q(
            f"""
            CREATE DICTIONARY {DB}.seqrdb_project_assay_dict (project_guid String, assay String)
            PRIMARY KEY project_guid
            SOURCE(CLICKHOUSE(USER {Env.CLICKHOUSE_WRITER_USER} PASSWORD {Env.CLICKHOUSE_WRITER_PASSWORD}
                              DB {DB} TABLE assay_src))
            LAYOUT(COMPLEX_KEY_HASHED()) LIFETIME(0)
            """,
        )
        write_v2_run(V2_RUN, VARIANTS_A, 'family_v1')
        with self.assertRaises(keying.KeyingError):
            self.load(V2_RUN, ['family_v1'], assay='')
        self.assertEqual(self.key_lookup(), {})
        self.load(V2_RUN, ['family_v1'], assay='LRS')
        self.assertEqual(len(self.key_lookup()), 3)
        self.q(f'DROP DICTIONARY {DB}.seqrdb_project_assay_dict')


for _name in dir(clickhouse_test.ClickhouseTest):
    if _name.startswith('test_'):
        setattr(ClickhouseKeyingTest, _name, None)
