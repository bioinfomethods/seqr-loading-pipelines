"""Read-only ClickHouse checks against a real server.

Set SEQR_INGEST_TEST_CLICKHOUSE=host:port (default port 9000) to run these. The fixture creates a
throwaway database with tables named and engined like seqr's GRCh38/SNV_INDEL tables.
"""

import os
import uuid

import pyarrow.parquet as pq
import pytest
from clickhouse_driver import Client

from seqr_ingest import clickhouse as ch

pytestmark = pytest.mark.clickhouse

TARGET = os.environ.get('SEQR_INGEST_TEST_CLICKHOUSE')


@pytest.fixture(scope='module')
def cfg():
    if not TARGET:
        pytest.skip('SEQR_INGEST_TEST_CLICKHOUSE not set')
    host, _, port = TARGET.partition(':')
    db = f'seqr_ingest_test_{uuid.uuid4().hex[:8]}'
    admin = Client(host=host, port=int(port or 9000))
    admin.execute(f'CREATE DATABASE {db}')
    q = lambda sql: admin.execute(sql.replace('DB.', f'{db}.'))  # noqa: E731
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/key_lookup` (variantId String, key UInt32)
         ENGINE = EmbeddedRocksDB PRIMARY KEY variantId""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/annotations_memory` (key UInt32, xpos UInt64)
         ENGINE = EmbeddedRocksDB PRIMARY KEY key""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/annotations_disk` (key UInt32, xpos UInt64)
         ENGINE = EmbeddedRocksDB PRIMARY KEY key""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/transcripts` (key UInt32, transcripts String)
         ENGINE = EmbeddedRocksDB PRIMARY KEY key""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/entries` (
           key UInt32, project_guid LowCardinality(String), family_guid String,
           sample_type Enum8('WES' = 1, 'WGS' = 2), xpos UInt64, sign Int8)
         ENGINE = CollapsingMergeTree(sign) PARTITION BY project_guid
         ORDER BY (project_guid, family_guid, sample_type, key)""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/project_gt_stats` (
           project_guid LowCardinality(String), key UInt32, sample_type Enum8('WES' = 1, 'WGS' = 2),
           affected Enum8('A' = 1, 'N' = 2, 'U' = 3), ref_samples UInt32, het_samples UInt32, hom_samples UInt32)
         ENGINE = SummingMergeTree ORDER BY (project_guid, key, sample_type, affected)""")
    q("""CREATE TABLE DB.`GRCh38/SNV_INDEL/gt_stats` (
           key UInt32, ac_wes UInt32, ac_wgs UInt32, ac_lrs UInt32, ac_affected UInt32,
           hom_wes UInt32, hom_wgs UInt32, hom_lrs UInt32, hom_affected UInt32)
         ENGINE = SummingMergeTree ORDER BY key""")
    q("""INSERT INTO DB.`GRCh38/SNV_INDEL/key_lookup` VALUES
         ('1-100-A-G', 1), ('1-200-C-T', 2), ('1-300-G-A', 3), ('1-400-T-C', 3)""")  # key 3 twice: a fault
    q("INSERT INTO DB.`GRCh38/SNV_INDEL/annotations_memory` VALUES (1, 1000000100), (2, 1000000200)")
    q("""INSERT INTO DB.`GRCh38/SNV_INDEL/entries` VALUES
         (1, 'R0001_a', 'F000001_x', 'WES', 1000000100, 1), (2, 'R0001_a', 'F000001_x', 'WES', 1000000200, 1),
         (1, 'R0001_a', 'F000002_y', 'WGS', 1000000100, 1),
         (2, 'R0002_b', 'F000003_z', 'WES', 1000000200, 1), (2, 'R0002_b', 'F000003_z', 'WES', 1000000200, -1),
         (9, 'R0002_b', 'F000004_w', 'WES', 1000000900, 1)""")  # F000003_z deleted; key 9 orphan
    # gt_stats in two parts for one key, as unmerged SummingMergeTree parts would be
    q("INSERT INTO DB.`GRCh38/SNV_INDEL/gt_stats` VALUES (1, 1, 2, 0, 1, 0, 0, 0, 0), (2, 2, 0, 0, 0, 1, 0, 0, 0)")
    q("INSERT INTO DB.`GRCh38/SNV_INDEL/gt_stats` VALUES (1, 1, 0, 0, 0, 0, 0, 0, 0)")
    yield {'host': host, 'port': int(port or 9000), 'user': 'default', 'password': '', 'database': db}
    admin.execute(f'DROP DATABASE {db}')


def test_baseline_export(cfg, tmp_path):
    m = ch.baseline_export(cfg, str(tmp_path))
    fams = pq.read_table(tmp_path / 'loaded_families.parquet').to_pylist()
    assert {(f['project_guid'], f['family_guid'], f['sample_type']) for f in fams} == {
        ('R0001_a', 'F000001_x', 'WES'), ('R0001_a', 'F000002_y', 'WGS'), ('R0002_b', 'F000004_w', 'WES')}
    gt = {r['variantId']: r for r in pq.read_table(tmp_path / 'gt_stats_by_variant.parquet').to_pylist()}
    assert gt['1-100-A-G']['ac_wes'] == 2 and gt['1-100-A-G']['ac_wgs'] == 2  # summed across parts
    kc = m['key_checks']
    assert kc['keys_mapping_several_variantIds'] == 1
    assert kc['entries_keys_without_key_lookup'] == 1
    assert kc['key_lookup_keys_without_annotations'] == 2
    codes = {f['code'] for f in m['findings']}
    assert 'key_maps_several_variants' in codes and 'no_assay_dict' in codes
    assert (tmp_path / 'schema.json').exists()
    assert any(p.name.startswith('GRCh38__SNV_INDEL__entries') for p in (tmp_path / 'ddl').iterdir())


def test_session_is_read_only(cfg):
    from clickhouse_driver.errors import ServerException
    with pytest.raises(ServerException):
        ch.connect(cfg).execute(f"INSERT INTO `{cfg['database']}`.`GRCh38/SNV_INDEL/key_lookup` VALUES ('x', 99)")


def test_query_id_guard(cfg):
    r = ch.check_query_id_guard(cfg, seconds=4)
    assert r['passed'], r
    assert r['second_query_error'].startswith('code 216')


def test_ch_check(cfg):
    assert ch.ch_check(cfg)['passed']


def test_running_queries_shows_this_tools_queries(cfg):
    import threading
    import time
    t = threading.Thread(target=ch.hold_query, args=(cfg, 4), daemon=True)
    t.start()
    time.sleep(1.5)
    running = ch.running_queries(cfg)
    t.join()
    assert any('sleep' in q['query'].lower() or q['elapsed_s'] >= 1 for q in running), running
    assert not any(q['query'].startswith('SELECT query_id, user, round(elapsed)') for q in running)


def test_key_diagnose(cfg, tmp_path):
    d = ch.key_diagnose(cfg, str(tmp_path))
    c = d['collisions']
    # key 3 is shared by 1-300-G-A and 1-400-T-C: unrelated positions, so a stale allocation
    assert c['keys'] == 1 and c['variantIds'] == 2 and c['same_position'] == 0
    assert 'stale high-water mark' in d['reading'][0]
    assert d['key_lookup_vs_annotations'] == {'rows': 4, 'no_annotation': 2, 'position_matches': 2,
                                              'position_differs': 0}
    assert sum(h.get('orphan_entry_keys', 0) for h in d['key_histogram']) == 1  # key 9
    fams = {(f['family_guid']): f for f in pq.read_table(tmp_path / 'affected_families.parquet').to_pylist()}
    assert set(fams) == {'F000001_x', 'F000002_y', 'F000004_w'}  # F000003_z collapsed away
    assert fams['F000004_w']['rows_on_orphan_keys'] == 1
    assert d['families']['affected'] == 1
    assert (tmp_path / 'key_diagnose.json').exists()
