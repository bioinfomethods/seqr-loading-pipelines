import copy

from conftest import default_entries, default_variants

from seqr_ingest.run_dir import index_runs, inspect_run, match_baseline


def codes(rep, level=None):
    return {f['code'] for f in rep['findings'] if level is None or f['level'] == level}


def test_current_hail_run_passes(make_run):
    rep = inspect_run(make_run())
    assert rep['worst'] in ('pass', 'info')
    assert 'entries_covered' in codes(rep, 'pass')
    s = rep['stats']
    assert s['new_variants']['rows'] == 3
    assert s['new_variants']['xpos_mismatch'] == 0
    assert s['new_variants']['bad_variantId'] == 0
    assert s['new_entries']['not_in_new_variants'] == 0
    assert s['metadata']['run_contract'] == 1


def test_key_free_run_passes(make_run):
    rep = inspect_run(make_run(contract=2))
    assert rep['worst'] in ('pass', 'info')
    assert rep['stats']['metadata']['run_contract'] == 2
    cols = [c['name'] for c in rep['stats']['schema']['new_entries']['columns']]
    assert cols[0] == 'variantId' and 'key' not in cols


def test_old_run_entries_outside_new_variants(make_run):
    # Before every callset variant was exported, entries referred to keys from the Hail cache.
    vs = default_variants()
    entries = default_entries(vs)
    rep = inspect_run(make_run(variants=vs[:1], entries=entries,
                               entry_keys={vs[1]['variantId']: 500, vs[2]['variantId']: 501}))
    assert 'entries_orphans' in codes(rep, 'warn')
    assert rep['stats']['new_entries']['not_in_new_variants'] == 2


def test_duplicate_keys_and_bad_xpos(make_run):
    vs = default_variants()
    vs[2]['xpos'] += 1
    run = make_run(variants=vs, entry_keys={vs[1]['variantId']: 0})  # two variants share key 0
    rep = inspect_run(run)
    assert 'variants_duplicate_key' in codes(rep, 'fail')
    assert 'key_maps_two_variants' in codes(rep, 'fail')
    assert 'xpos_mismatch' in codes(rep, 'warn')


def test_entries_family_and_sample_checks(make_run):
    vs = default_variants()
    entries = default_entries(vs)
    entries[0] = copy.deepcopy(entries[0])
    entries[0]['calls'][0]['gt'] = 0  # a row with no non-ref call
    run = make_run(variants=vs, entries=entries,
                   metadata_extra={'family_samples': {'F000001_fam': ['S1'], 'F000009_other': ['S9']}})
    rep = inspect_run(run)
    assert 'entries_without_nonref' in codes(rep, 'warn')
    assert 'unknown_call_samples' in codes(rep, 'warn')  # S2 is not in metadata
    assert 'family_without_entries' in codes(rep, 'info')


def test_runs_index_and_baseline_match(tmp_path, make_run):
    make_run('runs/R0001_test-F000001-20261001-010101-000001', run_id='R0001_test-F000001-20261001-010101-000001')
    make_run('runs/R0001_test-F000001-20261101-010101-000001', run_id='R0001_test-F000001-20261101-010101-000001')
    make_run('runs/R0001_test-F000001-20261201-010101-000001', run_id='R0001_test-F000001-20261201-010101-000001',
             markers=('_SUCCESS',))  # newest, but never loaded
    runs = index_runs(str(tmp_path / 'runs'))
    assert len(runs) == 3
    loaded = [
        {'project_guid': 'R0001_test', 'family_guid': 'F000001_fam', 'sample_type': 'WES', 'rows': 3},
        {'project_guid': 'R0001_test', 'family_guid': 'F000404_gone', 'sample_type': 'WES', 'rows': 9},
    ]
    m = match_baseline(runs, loaded)
    assert m['counts']['matched'] == 1 and m['counts']['no_run'] == 1
    assert m['counts']['several_loaded_runs'] == 1
    fam = next(f for f in m['families'] if f['family_guid'] == 'F000001_fam')
    assert fam['run_id'].endswith('20261101-010101-000001')  # latest run that was loaded


def test_schema_compared_to_pinned(make_run):
    rep = inspect_run(make_run())
    assert {'new_variants_schema_pinned', 'new_entries_schema_pinned'} <= codes(rep, 'pass')


def test_schema_drift_is_reported(tmp_path, make_run):
    import glob

    import pyarrow.parquet as pq
    run = make_run()
    f = glob.glob(f'{run}/new_variants.parquet/*.parquet')[0]
    t = pq.read_table(f)
    pq.write_table(t.append_column('newField', t['chrom']), f)
    rep = inspect_run(run)
    msg = next(x['message'] for x in rep['findings'] if x['code'] == 'new_variants_schema_differs')
    assert "extra columns ['newField']" in msg
