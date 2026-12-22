"""Golden runs: run directories written by the real Hail pipeline (parity/hail_golden.py), kept
under tests/golden/<case>/. Phase 1 code is right when its run directory for the same case
matches the golden one, column by column, apart from the columns the golden run took from mocks.
"""

from __future__ import annotations

import os

from seqr_ingest.run_diff import diff_runs, diff_text

# Paths into the source tree: golden runs are a development and test aid, not installed data.
GOLDEN_ROOT = os.path.join(os.path.dirname(__file__), '..', '..', 'tests', 'golden')
CASES_TSV = os.path.join(os.path.dirname(__file__), '..', '..', 'parity', 'cases.tsv')


def cases() -> list[dict]:
    """The parity cases in parity/cases.tsv, with paths relative to the repository root."""
    out = []
    with open(CASES_TSV) as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            name, vcf, sample_type, projects, *rest = line.rstrip('\n').split('\t')
            out.append(
                {
                    'name': name,
                    'vcf': vcf,
                    'sample_type': sample_type,
                    'projects': dict(p.split('=', 1) for p in projects.split(',')),
                    'golden': os.path.abspath(os.path.join(GOLDEN_ROOT, name)),
                    'vep_fixture': rest[0] if rest and rest[0] else None,
                    'reference_tables': rest[1] if len(rest) > 1 and rest[1] else None,
                }
            )
    return out


def compare_to_golden(run_dir: str, case: str, ignore=('golden-mocks',), strict_order: bool = False) -> dict:
    """diff_runs of a run directory against the golden run of a case."""
    return diff_runs(os.path.join(GOLDEN_ROOT, case), run_dir, strict_order=strict_order, ignore=ignore)


def assert_matches_golden(run_dir: str, case: str, ignore=('golden-mocks',), strict_order: bool = False) -> None:
    report = compare_to_golden(run_dir, case, ignore=ignore, strict_order=strict_order)
    if not report['identical']:
        raise AssertionError(f'{run_dir} differs from golden {case}:\n{diff_text(report)}')


# --- vcf_split parity -------------------------------------------------------------------------
# vcf_split writes the genotype half of a run (sites and family entries, no keys and nothing
# from annotation). These project a golden run onto that shape so the two can be compared.


def _read_parquet_dir(path: str):
    import pyarrow.parquet as pq

    return pq.read_table(path)


def golden_split_rows(case: str) -> tuple[list[dict], list[dict]]:
    """(sites, entries) of a golden run, in vcf_split's columns, sorted."""
    from seqr_ingest.vcf_split import ENTRIES_SCHEMA, SITES_SCHEMA

    root = os.path.join(GOLDEN_ROOT, case)
    variants = _read_parquet_dir(os.path.join(root, 'new_variants.parquet')).to_pylist()
    entries = _read_parquet_dir(os.path.join(root, 'new_entries.parquet')).to_pylist()
    vid = {v['key']: v['variantId'] for v in variants}
    sites = [{f: v[f] for f in SITES_SCHEMA.names} for v in variants]
    ents = [
        {**{f: e[f] for f in ENTRIES_SCHEMA.names if f != 'variantId'}, 'variantId': vid[e['key']]} for e in entries
    ]
    return _sorted_split(sites, ents)


def split_rows(out_dir: str) -> tuple[list[dict], list[dict]]:
    """(sites, entries) written by vcf_split.split_vcf into out_dir, sorted."""
    sites = _read_parquet_dir(os.path.join(out_dir, 'sites.parquet')).to_pylist()
    entries = _read_parquet_dir(os.path.join(out_dir, 'entries.parquet')).to_pylist()
    return _sorted_split(sites, entries)


def _sorted_split(sites: list[dict], entries: list[dict]) -> tuple[list[dict], list[dict]]:
    sites = sorted(sites, key=lambda r: (r['xpos'], r['variantId']))
    entries = sorted(entries, key=lambda r: (r['xpos'], r['variantId'], r['project_guid'], r['family_guid']))
    return sites, entries


def split_differences(out_dir: str, case: str, limit: int = 20) -> list[str]:
    """Human-readable differences between vcf_split output and the golden run; [] if equal."""
    got_sites, got_entries = split_rows(out_dir)
    want_sites, want_entries = golden_split_rows(case)
    out = []
    for name, got, want, key in (
        ('sites', got_sites, want_sites, lambda r: r['variantId']),
        ('entries', got_entries, want_entries, lambda r: (r['variantId'], r['project_guid'], r['family_guid'])),
    ):
        g = {key(r): r for r in got}
        w = {key(r): r for r in want}
        for k in sorted(w.keys() - g.keys(), key=str):
            out.append(f'{name}: missing {k}')
        for k in sorted(g.keys() - w.keys(), key=str):
            out.append(f'{name}: unexpected {k}')
        for k in sorted(g.keys() & w.keys(), key=str):
            if g[k] != w[k]:
                cols = [c for c in w[k] if g[k].get(c) != w[k][c]]
                out.extend(f'{name}: {k} {c}: got {g[k].get(c)!r} want {w[k][c]!r}' for c in cols)
        if len(got) != len(g):
            out.append(f'{name}: {len(got) - len(g)} duplicate rows in output')
    return out[:limit] + ([f'... {len(out) - limit} more'] if len(out) > limit else [])


# --- VEP parity ------------------------------------------------------------------------------------

def golden_liftover(case: str) -> dict[str, tuple[str | None, int | None]]:
    """variantId -> (liftedOverChrom, liftedOverPos) in a golden run."""
    t = _read_parquet_dir(os.path.join(GOLDEN_ROOT, case, 'new_variants.parquet'))
    return {
        r['variantId']: (r['liftedOverChrom'], r['liftedOverPos'])
        for r in t.select(['variantId', 'liftedOverChrom', 'liftedOverPos']).to_pylist()
    }


REFJOIN_COLUMNS = ('hgmd', 'screenRegionType', 'predictions', 'populations')


def golden_refjoin(case: str) -> dict[str, dict]:
    """variantId -> the reference-data columns of a golden run (refjoin.columns_schema()), with
    is_gnomad_gt_5_percent taken from the variant's entries (None if it has none)."""
    root = os.path.join(GOLDEN_ROOT, case)
    variants = _read_parquet_dir(os.path.join(root, 'new_variants.parquet'))
    entries = _read_parquet_dir(os.path.join(root, 'new_entries.parquet'))
    gt5: dict[int, set] = {}
    for e in entries.select(['key', 'is_gnomad_gt_5_percent']).to_pylist():
        gt5.setdefault(e['key'], set()).add(e['is_gnomad_gt_5_percent'])
    out = {}
    for r in variants.select(['key', 'variantId', *REFJOIN_COLUMNS]).to_pylist():
        flags = gt5.get(r['key'], set())
        assert len(flags) <= 1, (case, r['variantId'], flags)
        out[r['variantId']] = {
            **{c: r[c] for c in REFJOIN_COLUMNS},
            'is_gnomad_gt_5_percent': next(iter(flags)) if flags else None,
        }
    return out


VEP_COLUMNS = {
    'new_variants': (
        'sortedTranscriptConsequences',
        'sortedMotifFeatureConsequences',
        'sortedRegulatoryFeatureConsequences',
    ),
    'new_transcripts': ('transcripts',),
    'new_entries': ('geneIds',),
}


def golden_vep_rows(case: str) -> dict[str, dict]:
    """variantId -> the golden run's VEP-derived columns."""
    root = os.path.join(GOLDEN_ROOT, case)
    variants = _read_parquet_dir(os.path.join(root, 'new_variants.parquet')).to_pylist()
    vid = {v['key']: v['variantId'] for v in variants}
    out = {v['variantId']: {c: v[c] for c in VEP_COLUMNS['new_variants']} for v in variants}
    for t in _read_parquet_dir(os.path.join(root, 'new_transcripts.parquet')).to_pylist():
        out[vid[t['key']]]['transcripts'] = t['transcripts']
    for e in _read_parquet_dir(os.path.join(root, 'new_entries.parquet')).to_pylist():
        out[vid[e['key']]]['geneIds'] = e['geneIds']
    return out


def vep_differences(vep_parquet: str, case: str, limit: int = 30) -> list[str]:
    """Differences between vep_transform output and a golden run made with a VEP fixture."""
    got = {r['variantId']: r for r in _read_parquet_dir(vep_parquet).to_pylist()}
    want = golden_vep_rows(case)
    out = [f'missing {k}' for k in sorted(want.keys() - got.keys())]
    out += [f'unexpected {k}' for k in sorted(got.keys() - want.keys())]
    for k in sorted(want.keys() & got.keys()):
        for col, w in want[k].items():
            if got[k].get(col) != w:
                out.append(f'{k} {col}:\n    got  {got[k].get(col)!r}\n    want {w!r}')
    return out[:limit] + ([f'... {len(out) - limit} more'] if len(out) > limit else [])
