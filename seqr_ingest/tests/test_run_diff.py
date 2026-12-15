import copy

from conftest import default_entries, default_variants, variant

from seqr_ingest.run_diff import diff_runs


def test_same_content_different_keys_is_identical(make_run):
    a = make_run('a', key_offset=0)
    b = make_run('b', key_offset=1000)
    rep = diff_runs(a, b)
    assert rep['identical'], rep


def test_hail_run_vs_key_free_run_is_identical(make_run):
    a = make_run('a', contract=1, key_offset=7)
    b = make_run('b', contract=2)
    rep = diff_runs(a, b)
    assert rep['identical'], rep
    assert rep['tables']['new_entries']['rows'] == {'a': 3, 'b': 3}


def test_nested_value_difference_is_reported(make_run):
    vs = default_variants()
    vs2 = copy.deepcopy(vs)
    vs2[1]['predictions']['cadd'] = 9.0
    rep = diff_runs(make_run('a', variants=vs), make_run('b', variants=vs2, contract=2))
    assert not rep['identical']
    d = rep['tables']['new_variants']['column_differences']
    assert set(d) == {'predictions'}
    assert d['predictions']['rows'] == 1
    assert d['predictions']['examples'][0]['key'] == [vs[1]['variantId']]


def test_call_order_ignored_unless_strict(make_run):
    vs = default_variants()
    ea = default_entries(vs)
    eb = copy.deepcopy(ea)
    for e in eb:
        e['calls'] = list(reversed(e['calls']))
        e['geneIds'] = list(reversed(e['geneIds']))
    a, b = make_run('a', variants=vs, entries=ea), make_run('b', variants=vs, entries=eb)
    assert diff_runs(a, b)['identical']
    strict = diff_runs(a, b, strict_order=True)
    assert set(strict['tables']['new_entries']['column_differences']) == {'calls', 'geneIds'}


def test_missing_and_extra_variants(make_run):
    vs = default_variants()
    vs_b = vs[:2] + [variant('2', 777, 'G', 'T')]
    rep = diff_runs(make_run('a', variants=vs), make_run('b', variants=vs_b))
    tv = rep['tables']['new_variants']
    assert tv['only_in_a'] == 1 and tv['only_in_b'] == 1
    assert tv['only_in_a_examples'] == [[vs[2]['variantId']]]
    assert rep['tables']['new_entries']['only_in_b'] == 1


def test_genotype_difference(make_run):
    vs = default_variants()
    ea = default_entries(vs)
    eb = copy.deepcopy(ea)
    eb[2]['calls'][0]['gq'] = 12
    rep = diff_runs(make_run('a', variants=vs, entries=ea), make_run('b', variants=vs, entries=eb))
    assert set(rep['tables']['new_entries']['column_differences']) == {'calls'}
