"""Field-by-field diff of two run directories, by variantId.

Either side may be a Hail run (contract 1, keyed) or a Hail-free run (contract 2, key-free).
Keys are run-specific, so every table is first re-expressed by variantId, using the run's own
new_variants to translate keys. This is the parity harness: the Hail-free pipeline must give no
differences against the Hail run for the same VCF.
"""

from __future__ import annotations

import json
import os

import duckdb

from seqr_ingest.run_dir import RunDir

JOIN_KEYS = {
    'new_variants': ['variantId'],
    'new_transcripts': ['variantId'],
    'new_entries': ['variantId', 'project_guid', 'family_guid', 'sample_type'],
}
# Columns that only carry the run-specific key, never compared.
KEY_COLUMNS = {'key', 'key_'}
# Set-valued in Hail: order is not meaningful unless --strict-order.
UNORDERED = {
    'new_entries': {'geneIds', 'filters', 'calls'},
}


def _columns(con, view: str) -> dict[str, str]:
    return {r[0]: r[1] for r in con.execute(f'DESCRIBE "{view}"').fetchall()}


def _normalised_views(con, rd: RunDir, side: str) -> dict:
    """Create <side>_<table> views keyed by variantId. Returns per-table info."""
    raw = f'{side}_raw_'
    present = rd.register(con, prefix=raw)
    info = {'present': present, 'unmapped': {}}
    if 'new_variants' not in present:
        return info
    vcols = _columns(con, f'{raw}new_variants')
    keyed = 'key' in vcols
    excl = ', '.join(sorted(KEY_COLUMNS & set(vcols)))
    con.execute(
        f'CREATE OR REPLACE VIEW "{side}_new_variants" AS SELECT * '
        f'{"EXCLUDE (" + excl + ")" if excl else ""} FROM "{raw}new_variants"')
    for t in ('new_transcripts', 'new_entries'):
        if t not in present:
            continue
        cols = _columns(con, f'{raw}{t}')
        if 'variantId' in cols:
            excl = ', '.join(sorted(KEY_COLUMNS & set(cols)))
            con.execute(
                f'CREATE OR REPLACE VIEW "{side}_{t}" AS SELECT * '
                f'{"EXCLUDE (" + excl + ")" if excl else ""} FROM "{raw}{t}"')
            info['unmapped'][t] = 0
            continue
        if not keyed or 'key' not in cols:
            info['unmapped'][t] = None
            continue
        excl = ', '.join(sorted(KEY_COLUMNS & set(cols)))
        con.execute(
            f'CREATE OR REPLACE VIEW "{side}_{t}" AS '
            f'SELECT m.variantId, t.* EXCLUDE ({excl}) FROM "{raw}{t}" t '
            f'JOIN (SELECT key AS _k, variantId FROM "{raw}new_variants") m ON m._k = t.key')
        info['unmapped'][t] = con.execute(
            f'SELECT count(*) FROM "{raw}{t}" WHERE key NOT IN (SELECT key FROM "{raw}new_variants")').fetchone()[0]
    return info


def _norm(table: str, col: str, strict: bool, alias: str) -> str:
    ref = f'{alias}."{col}"'
    if not strict and col in UNORDERED.get(table, set()):
        return f'list_sort({ref})'
    return ref


# Columns a golden run from parity/hail_golden.py takes from its mocks (VEP, the test reference
# tables, no CAIDs): not a parity reference until real VEP and reference data are in place.
# Columns that come from each thing a golden run mocks (golden.json 'mocked'). The GENCODE to
# RefSeq map is mocked empty, which the new code is given too, so it hides nothing.
MOCKED_COLUMNS = {
    'vep': (
        'new_variants.sortedMotifFeatureConsequences',
        'new_variants.sortedRegulatoryFeatureConsequences',
        'new_variants.sortedTranscriptConsequences',
        'new_transcripts.transcripts',
        'new_entries.geneIds',
    ),
    'reference_datasets': (
        'new_variants.hgmd',
        'new_variants.screenRegionType',
        'new_variants.predictions',
        'new_variants.populations',
        'new_entries.is_gnomad_gt_5_percent',
    ),
    'caids': ('new_variants.CAID',),
    'gencode_refseq': (),
}
GOLDEN_MOCKED_COLUMNS = tuple(c for cols in MOCKED_COLUMNS.values() for c in cols)


def golden_mocked_columns(run_dir: str) -> tuple[str, ...]:
    """The mocked columns of a golden run, from its golden.json; all of them if it has none."""
    path = os.path.join(run_dir, 'golden.json')
    if not os.path.exists(path):
        return GOLDEN_MOCKED_COLUMNS
    with open(path) as fh:
        mocked = json.load(fh).get('mocked', list(MOCKED_COLUMNS))
    return tuple(c for m in mocked for c in MOCKED_COLUMNS.get(m, ()))


def _ignore_set(ignore, golden_dir: str | None = None) -> set[str]:
    out = set()
    for item in ignore or ():
        if item == 'golden-mocks':
            out.update(golden_mocked_columns(golden_dir) if golden_dir else GOLDEN_MOCKED_COLUMNS)
        else:
            out.add(item)
    return out


def diff_runs(path_a: str, path_b: str, strict_order: bool = False, max_examples: int = 5,
              ignore=()) -> dict:
    """ignore: 'table.column' or 'column' (every table) to leave out; 'golden-mocks' stands for
    the columns path_a's golden.json says were mocked (all of GOLDEN_MOCKED_COLUMNS without one)."""
    ign = _ignore_set(ignore, path_a)
    con = duckdb.connect()
    ra, rb = RunDir.open(path_a), RunDir.open(path_b)
    ia = _normalised_views(con, ra, 'a')
    ib = _normalised_views(con, rb, 'b')
    report = {'a': ra.path, 'b': rb.path, 'strict_order': strict_order, 'ignored': sorted(ign), 'tables': {},
              'identical': True}

    for t, keys in JOIN_KEYS.items():
        tr: dict = {}
        report['tables'][t] = tr
        have_a = con.execute(
            f"SELECT count(*) FROM duckdb_views() WHERE view_name = 'a_{t}'").fetchone()[0]
        have_b = con.execute(
            f"SELECT count(*) FROM duckdb_views() WHERE view_name = 'b_{t}'").fetchone()[0]
        if not have_a or not have_b:
            tr['error'] = f"table missing or not mappable to variantId (a: {bool(have_a)}, b: {bool(have_b)})"
            report['identical'] = False
            continue
        tr['unmapped_rows'] = {'a': ia['unmapped'].get(t, 0), 'b': ib['unmapped'].get(t, 0)}
        if any(tr['unmapped_rows'].values()):
            report['identical'] = False
        ca, cb = _columns(con, f'a_{t}'), _columns(con, f'b_{t}')
        ca = {c: v for c, v in ca.items() if c not in ign and f'{t}.{c}' not in ign}
        cb = {c: v for c, v in cb.items() if c not in ign and f'{t}.{c}' not in ign}
        tr['only_in_a_columns'] = sorted(set(ca) - set(cb))
        tr['only_in_b_columns'] = sorted(set(cb) - set(ca))
        tr['type_differences'] = {c: {'a': ca[c], 'b': cb[c]} for c in sorted(set(ca) & set(cb)) if ca[c] != cb[c]}
        if tr['only_in_a_columns'] or tr['only_in_b_columns'] or tr['type_differences']:
            report['identical'] = False
        on = ' AND '.join(f'a."{k}" IS NOT DISTINCT FROM b."{k}"' for k in keys)
        kl = ', '.join(f'"{k}"' for k in keys)
        tr['rows'] = {
            'a': con.execute(f'SELECT count(*) FROM a_{t}').fetchone()[0],
            'b': con.execute(f'SELECT count(*) FROM b_{t}').fetchone()[0],
        }
        tr['duplicate_keys'] = {
            s: con.execute(f'SELECT count(*) FROM (SELECT {kl} FROM {s}_{t} GROUP BY ALL HAVING count(*) > 1)').fetchone()[0]
            for s in ('a', 'b')
        }
        tr['only_in_a'] = con.execute(f'SELECT count(*) FROM a_{t} a ANTI JOIN b_{t} b ON {on}').fetchone()[0]
        tr['only_in_b'] = con.execute(f'SELECT count(*) FROM b_{t} b ANTI JOIN a_{t} a ON {on}').fetchone()[0]
        tr['only_in_a_examples'] = [list(r) for r in con.execute(
            f'SELECT {", ".join("a." + chr(34) + k + chr(34) for k in keys)} FROM a_{t} a ANTI JOIN b_{t} b ON {on} LIMIT {max_examples}').fetchall()]
        tr['only_in_b_examples'] = [list(r) for r in con.execute(
            f'SELECT {", ".join("b." + chr(34) + k + chr(34) for k in keys)} FROM b_{t} b ANTI JOIN a_{t} a ON {on} LIMIT {max_examples}').fetchall()]
        if tr['only_in_a'] or tr['only_in_b'] or any(tr['duplicate_keys'].values()):
            report['identical'] = False
        diffs = {}
        for c in sorted((set(ca) & set(cb)) - set(keys)):
            na, nb = _norm(t, c, strict_order, 'a'), _norm(t, c, strict_order, 'b')
            try:
                n = con.execute(
                    f'SELECT count(*) FROM a_{t} a JOIN b_{t} b ON {on} WHERE {na} IS DISTINCT FROM {nb}').fetchone()[0]
            except duckdb.Error as e:
                diffs[c] = {'error': f'not comparable: {e}'.splitlines()[0]}
                report['identical'] = False
                continue
            if n:
                ex = con.execute(
                    f'SELECT {", ".join("a." + chr(34) + k + chr(34) for k in keys)}, '
                    f'CAST(to_json({na}) AS VARCHAR), CAST(to_json({nb}) AS VARCHAR) '
                    f'FROM a_{t} a JOIN b_{t} b ON {on} WHERE {na} IS DISTINCT FROM {nb} LIMIT {max_examples}').fetchall()
                diffs[c] = {
                    'rows': n,
                    'examples': [{'key': list(r[:len(keys)]), 'a': r[-2], 'b': r[-1]} for r in ex],
                }
                report['identical'] = False
        tr['column_differences'] = diffs
    return report


def diff_text(report: dict) -> str:
    lines = [f"a: {report['a']}", f"b: {report['b']}",
             f"result: {'IDENTICAL' if report['identical'] else 'DIFFERENT'}"]
    for t, tr in report['tables'].items():
        if 'error' in tr:
            lines.append(f'  {t}: {tr["error"]}')
            continue
        lines.append(
            f"  {t}: rows a={tr['rows']['a']} b={tr['rows']['b']}, only in a={tr['only_in_a']}, "
            f"only in b={tr['only_in_b']}, unmapped a={tr['unmapped_rows']['a']} b={tr['unmapped_rows']['b']}")
        for k in ('only_in_a_columns', 'only_in_b_columns', 'type_differences'):
            if tr[k]:
                lines.append(f'    {k}: {tr[k]}')
        for c, d in tr['column_differences'].items():
            if 'error' in d:
                lines.append(f"    {c}: {d['error']}")
            else:
                lines.append(f"    {c}: {d['rows']} rows differ, e.g. {d['examples'][0]['key']}")
    return '\n'.join(lines)


# Fields that identify a list element (a transcript), used to line up the elements of two lists.
ELEMENT_IDS = ('transcriptId', 'featureId', 'id')


def field_differences(path_a: str, path_b: str, column: str, max_examples: int = 3, limit: int | None = None) -> dict:
    """Break the differences in one column ('table.column') down to its fields: for every field
    path (nested structs and list elements, lined up by transcriptId where they have one), the
    number of rows where it differs, and examples. limit: look at only this many differing rows."""
    table, col = column.split('.', 1)
    con = duckdb.connect()
    _normalised_views(con, RunDir.open(path_a), 'a')
    _normalised_views(con, RunDir.open(path_b), 'b')
    keys = JOIN_KEYS[table]
    on = ' AND '.join(f'a."{k}" IS NOT DISTINCT FROM b."{k}"' for k in keys)
    na, nb = _norm(table, col, False, 'a'), _norm(table, col, False, 'b')
    q = (
        f'SELECT {", ".join("a." + chr(34) + k + chr(34) for k in keys)}, '
        f'CAST(to_json({na}) AS VARCHAR), CAST(to_json({nb}) AS VARCHAR) '
        f'FROM a_{table} a JOIN b_{table} b ON {on} WHERE {na} IS DISTINCT FROM {nb}'
        + (f' LIMIT {int(limit)}' if limit else '')
    )
    fields: dict[str, dict] = {}
    rows = 0
    for r in con.execute(q).fetchall():
        rows += 1
        key = r[0] if len(keys) == 1 else list(r[: len(keys)])
        fa, fb = (_flatten(None if v is None else json.loads(v), col) for v in r[-2:])
        seen = set()
        for p in sorted(set(fa) | set(fb)):
            va, vb = fa.get(p, _ABSENT), fb.get(p, _ABSENT)
            if va == vb:
                continue
            field = _ELEMENT.sub('[]', p)
            f = fields.setdefault(field, {'rows': 0, 'values': 0, 'examples': []})
            f['values'] += 1
            if field not in seen:
                seen.add(field)
                f['rows'] += 1
            if len(f['examples']) < max_examples:
                f['examples'].append({'key': key, 'path': p, 'a': _show(va), 'b': _show(vb)})
    return {'a': path_a, 'b': path_b, 'column': column, 'rows_examined': rows,
            'fields': dict(sorted(fields.items(), key=lambda kv: -kv[1]['rows']))}


_ABSENT = object()
_ELEMENT = __import__('re').compile(r'\[[^\]]*\]')


def _show(v):
    return '(absent)' if v is _ABSENT else v


def _flatten(v, path: str) -> dict:
    """{path: leaf value}; list elements are [id] when they carry one of ELEMENT_IDS, else [i]."""
    out: dict = {}
    if isinstance(v, dict):
        if not v:
            out[path] = v
        for k, x in v.items():
            out.update(_flatten(x, f'{path}.{k}'))
    elif isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
        idf = next((f for f in ELEMENT_IDS if all(f in x for x in v) and len({x[f] for x in v}) == len(v)), None)
        out[f'{path}.length'] = len(v)
        for i, x in enumerate(v):
            out.update(_flatten(x, f'{path}[{x[idf] if idf else i}]'))
    else:
        out[path] = v
    return out


def field_text(report: dict) -> str:
    lines = [f"{report['column']}: {report['rows_examined']} differing rows examined"]
    if not report['fields']:
        lines.append('  no differences')
    for field, f in report['fields'].items():
        lines.append(f"  {field}: {f['rows']} rows ({f['values']} values)")
        for e in f['examples']:
            lines.append(f"      {e['key']} {e['path']}: a={json.dumps(e['a'])} b={json.dumps(e['b'])}")
    return '\n'.join(lines)
