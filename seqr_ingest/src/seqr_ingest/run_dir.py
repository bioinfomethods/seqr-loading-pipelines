"""Read and check pipeline run directories.

A run directory holds metadata.json plus three parquet outputs. Hail runs (contract 1) write
each as a Spark directory of part files with a `key` column. Hail-free runs (contract 2) carry
`variantId` instead of `key`. Everything here works on local paths: copy run directories from
S3 with `aws s3 sync` first.
"""

from __future__ import annotations

import glob
import json
import os
import re
from dataclasses import dataclass, field

import duckdb
import pyarrow.parquet as pq

TABLES = ('new_variants', 'new_transcripts', 'new_entries')
SUCCESS_FILE = '_SUCCESS'
CLICKHOUSE_SUCCESS_FILE = '_CLICKHOUSE_LOAD_SUCCESS'
REQUIRED_METADATA = ('run_id', 'sample_type', 'project_guids', 'family_samples', 'callsets')
VARIANT_ID_RE = r'^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)-[0-9]+-[ACGTN]+-[ACGTN]+$'
RUN_TIMESTAMP_RE = re.compile(r'(\d{8}-\d{6}-\d{6})')

# xpos = contig number * 1e9 + pos, contig numbers as in seqr (X=23, Y=24, M=25)
XPOS_SQL = """
    (CASE regexp_replace(chrom, '^chr', '')
        WHEN 'X' THEN 23 WHEN 'Y' THEN 24 WHEN 'M' THEN 25 WHEN 'MT' THEN 25
        ELSE TRY_CAST(regexp_replace(chrom, '^chr', '') AS BIGINT) END) * 1000000000 + pos
"""


def parquet_files(path: str) -> list[str]:
    """A Spark output directory of part files, or a single parquet file."""
    if os.path.isdir(path):
        return sorted(
            f for f in glob.glob(os.path.join(path, '*.parquet'))
            if not os.path.basename(f).startswith(('.', '_'))
        )
    return [path] if os.path.isfile(path) else []


def run_timestamp(run_id: str) -> str:
    m = RUN_TIMESTAMP_RE.search(run_id or '')
    return m.group(1) if m else ''


@dataclass
class Finding:
    level: str  # pass | info | warn | fail
    code: str
    message: str

    def to_dict(self):
        return {'level': self.level, 'code': self.code, 'message': self.message}


@dataclass
class RunDir:
    path: str
    metadata: dict = field(default_factory=dict)
    files: dict = field(default_factory=dict)
    markers: list = field(default_factory=list)

    @classmethod
    def open(cls, path: str) -> 'RunDir':
        rd = cls(path=os.path.abspath(path))
        meta = os.path.join(path, 'metadata.json')
        if os.path.isfile(meta):
            with open(meta) as fh:
                rd.metadata = json.load(fh)
        for t in TABLES:
            rd.files[t] = parquet_files(os.path.join(path, f'{t}.parquet'))
        rd.markers = sorted(f for f in os.listdir(path) if f.startswith('_'))
        return rd

    @property
    def contract(self) -> int:
        return int(self.metadata.get('run_contract', 1))

    @property
    def id_col(self) -> str:
        """Column identifying a variant in transcripts and entries."""
        return 'variantId' if self.contract >= 2 else 'key'

    def register(self, con: duckdb.DuckDBPyConnection, prefix: str = '') -> list[str]:
        """Create views <prefix>new_variants etc. Returns the tables that exist."""
        present = []
        for t in TABLES:
            files = self.files.get(t) or []
            if not files:
                continue
            file_list = ', '.join("'" + f.replace("'", "''") + "'" for f in files)
            con.execute(f'CREATE OR REPLACE VIEW "{prefix}{t}" AS SELECT * FROM read_parquet([{file_list}])')
            present.append(t)
        return present

    def schema(self) -> dict:
        out = {}
        for t in TABLES:
            files = self.files.get(t) or []
            if not files:
                continue
            schemas = {str(pq.read_schema(f)) for f in files}
            s = pq.read_schema(files[0])
            out[t] = {
                'parts': len(files),
                'parts_share_schema': len(schemas) == 1,
                'columns': [
                    {'name': f.name, 'type': str(f.type), 'nullable': f.nullable} for f in s
                ],
            }
        return out


def compare_to_pinned(table: str, columns: list[dict], contract: int) -> str | None:
    """Differences in column order, names and types from seqr_ingest.schemas (nullability is
    ignored: Spark writes every column nullable). None if identical."""
    from seqr_ingest import schemas
    pinned = schemas.LEGACY[table] if contract == 1 else schemas.contract2(table)
    want = [(f.name, str(f.type)) for f in pinned]
    have = [(c['name'], c['type']) for c in columns]
    if want == have:
        return None
    wn, hn = [n for n, _ in want], [n for n, _ in have]
    parts = []
    if set(hn) - set(wn):
        parts.append(f'extra columns {sorted(set(hn) - set(wn))}')
    if set(wn) - set(hn):
        parts.append(f'missing columns {sorted(set(wn) - set(hn))}')
    common = [n for n in hn if n in set(wn)]
    if common != [n for n in wn if n in set(hn)]:
        parts.append('column order differs')
    wt, ht = dict(want), dict(have)
    typed = sorted(n for n in set(wt) & set(ht) if wt[n] != ht[n])
    if typed:
        parts.append(f'type differs for {typed}')
    return '; '.join(parts) or 'differs'


def _q1(con, sql):
    return con.execute(sql).fetchone()


def inspect_run(path: str) -> dict:
    """Check one run directory against the pipeline contract and the plan's assumptions."""
    rd = RunDir.open(path)
    fs: list[Finding] = []
    stats: dict = {}
    add = lambda level, code, msg: fs.append(Finding(level, code, msg))  # noqa: E731

    meta = rd.metadata
    if not meta:
        add('fail', 'no_metadata', 'metadata.json missing or empty')
    missing_keys = [k for k in REQUIRED_METADATA if k not in meta]
    if missing_keys:
        add('warn', 'metadata_keys', f'metadata.json lacks {missing_keys}')
    meta_families = set((meta.get('family_samples') or {}).keys())
    meta_samples = {s for ss in (meta.get('family_samples') or {}).values() for s in ss}
    meta_projects = set(meta.get('project_guids') or [])
    stats['metadata'] = {
        'run_id': meta.get('run_id'),
        'run_contract': rd.contract,
        'sample_type': meta.get('sample_type'),
        'project_guids': sorted(meta_projects),
        'n_families': len(meta_families),
        'n_samples': len(meta_samples),
        'callsets': meta.get('callsets'),
        'failed_family_samples': {k: len(v) for k, v in (meta.get('failed_family_samples') or {}).items()},
    }
    stats['markers'] = rd.markers
    if CLICKHOUSE_SUCCESS_FILE not in rd.markers:
        add('info', 'not_loaded', f'no {CLICKHOUSE_SUCCESS_FILE} marker (run not loaded, or marker not synced)')

    con = duckdb.connect()
    present = rd.register(con)
    for t in TABLES:
        if t not in present:
            add('fail', f'missing_{t}', f'{t}.parquet missing or has no part files')
    schema = rd.schema()
    stats['schema'] = schema
    for t, s in schema.items():
        if not s['parts_share_schema']:
            add('fail', f'{t}_mixed_schema', f'{t} part files do not share one schema')
        diff = compare_to_pinned(t, s['columns'], rd.contract)
        if diff:
            add('warn', f'{t}_schema_differs', f'{t} differs from the pinned contract {rd.contract} schema: {diff}')
        else:
            add('pass', f'{t}_schema_pinned', f'{t} matches the pinned contract {rd.contract} schema')

    key = rd.id_col
    if 'new_variants' in present:
        cols = {c['name'] for c in schema['new_variants']['columns']}
        v = {}
        v['rows'] = _q1(con, 'SELECT count(*) FROM new_variants')[0]
        v['distinct_variantId'] = _q1(con, 'SELECT count(DISTINCT variantId) FROM new_variants')[0]
        v['null_variantId'] = _q1(con, 'SELECT count(*) FROM new_variants WHERE variantId IS NULL')[0]
        if 'key' in cols:
            v['distinct_key'] = _q1(con, 'SELECT count(DISTINCT key) FROM new_variants')[0]
            v['null_key'] = _q1(con, 'SELECT count(*) FROM new_variants WHERE key IS NULL')[0]
            v['key_min'], v['key_max'] = _q1(con, 'SELECT min(key), max(key) FROM new_variants')
            v['keys_with_two_variantIds'] = _q1(
                con, 'SELECT count(*) FROM (SELECT key FROM new_variants GROUP BY key HAVING count(DISTINCT variantId) > 1)')[0]
            if v['distinct_key'] != v['rows']:
                add('fail', 'variants_duplicate_key', f"{v['rows'] - v['distinct_key']} duplicate keys in new_variants")
            if v['keys_with_two_variantIds']:
                add('fail', 'key_maps_two_variants', f"{v['keys_with_two_variantIds']} keys map to more than one variantId")
        if v['distinct_variantId'] != v['rows'] - v['null_variantId']:
            add('fail', 'variants_duplicate_variantId', 'duplicate variantIds in new_variants')
        v['bad_variantId'] = _q1(
            con, f"SELECT count(*) FROM new_variants WHERE NOT regexp_matches(variantId, '{VARIANT_ID_RE}')")[0]
        v['variantId_examples'] = [r[0] for r in con.execute('SELECT variantId FROM new_variants LIMIT 3').fetchall()]
        v['chr_prefixed'] = _q1(con, "SELECT count(*) FROM new_variants WHERE variantId LIKE 'chr%'")[0]
        if v['bad_variantId']:
            add('warn', 'variantId_format', f"{v['bad_variantId']} variantIds not of the form chrom-pos-ref-alt")
        if {'chrom', 'pos', 'xpos'} <= cols:
            v['xpos_mismatch'] = _q1(con, f'SELECT count(*) FROM new_variants WHERE xpos IS DISTINCT FROM ({XPOS_SQL})')[0]
            if v['xpos_mismatch']:
                add('warn', 'xpos_mismatch', f"{v['xpos_mismatch']} rows where xpos != contig*1e9+pos")
        if v['rows'] == 0:
            add('warn', 'variants_empty', 'new_variants has no rows')
        stats['new_variants'] = v

    def orphan_count(table: str) -> int | None:
        """Rows of table whose variant is not in this run's new_variants."""
        if 'new_variants' not in present:
            return None
        if key == 'key' and 'distinct_key' not in stats.get('new_variants', {}):
            return None
        return _q1(con, f'SELECT count(*) FROM {table} t WHERE t.{key} NOT IN (SELECT {key} FROM new_variants)')[0]

    if 'new_transcripts' in present:
        tr = {'rows': _q1(con, 'SELECT count(*) FROM new_transcripts')[0]}
        tr['distinct_variants'] = _q1(con, f'SELECT count(DISTINCT {key}) FROM new_transcripts')[0]
        tr['not_in_new_variants'] = orphan_count('new_transcripts')
        if tr['not_in_new_variants']:
            add('warn', 'transcripts_orphans', f"{tr['not_in_new_variants']} transcript rows for variants not in new_variants")
        stats['new_transcripts'] = tr

    if 'new_entries' in present:
        e = {'rows': _q1(con, 'SELECT count(*) FROM new_entries')[0]}
        e['distinct_variants'] = _q1(con, f'SELECT count(DISTINCT {key}) FROM new_entries')[0]
        e['duplicate_variant_family'] = _q1(
            con, f'SELECT count(*) FROM (SELECT {key}, family_guid FROM new_entries GROUP BY ALL HAVING count(*) > 1)')[0]
        if e['duplicate_variant_family']:
            add('fail', 'entries_duplicates', f"{e['duplicate_variant_family']} (variant, family) pairs appear more than once")
        e['not_in_new_variants'] = orphan_count('new_entries')
        if e['not_in_new_variants']:
            # Runs since commit 72c10893 export every callset variant. Earlier runs export only
            # variants new to the Hail cache, so their entries refer to variants elsewhere.
            add('warn', 'entries_orphans',
                f"{e['not_in_new_variants']} of {e['rows']} entries rows refer to variants not in this run's "
                'new_variants: the run predates exporting every callset variant, so it cannot be '
                'diffed on its own')
        elif e['not_in_new_variants'] == 0 and e['rows']:
            add('pass', 'entries_covered', 'every entries row has its variant in new_variants')
        fam = {r[0] for r in con.execute('SELECT DISTINCT family_guid FROM new_entries').fetchall()}
        proj = {r[0] for r in con.execute('SELECT DISTINCT project_guid FROM new_entries').fetchall()}
        stypes = {r[0] for r in con.execute('SELECT DISTINCT sample_type FROM new_entries').fetchall()}
        e['families'] = len(fam)
        e['families_not_in_metadata'] = sorted(fam - meta_families)
        e['metadata_families_without_entries'] = sorted(meta_families - fam)
        e['projects'] = sorted(proj)
        e['sample_types'] = sorted(str(s) for s in stypes)
        e['sign'] = {str(k): n for k, n in con.execute('SELECT sign, count(*) FROM new_entries GROUP BY 1').fetchall()}
        e['call_sample_ids_not_in_metadata'] = sorted(
            r[0] for r in con.execute(
                'SELECT DISTINCT c.sampleId FROM (SELECT unnest(calls) AS c FROM new_entries)').fetchall()
            if r[0] not in meta_samples)
        e['rows_without_nonref_call'] = _q1(
            con, 'SELECT count(*) FROM new_entries WHERE NOT list_bool_or([c.gt > 0 for c in calls])')[0]
        if e['families_not_in_metadata']:
            add('fail', 'entries_unknown_family', f"families in entries but not metadata: {e['families_not_in_metadata'][:5]}")
        if e['metadata_families_without_entries']:
            add('info', 'family_without_entries', f"metadata families with no entries: {e['metadata_families_without_entries'][:5]}")
        if meta_projects and not proj <= meta_projects:
            add('fail', 'entries_unknown_project', f'projects in entries not in metadata: {sorted(proj - meta_projects)}')
        if meta.get('sample_type') and stypes and stypes != {meta['sample_type']}:
            add('warn', 'sample_type_mismatch', f"entries sample_type {sorted(map(str, stypes))} vs metadata {meta['sample_type']}")
        if e['call_sample_ids_not_in_metadata']:
            add('warn', 'unknown_call_samples', f"call sampleIds not in metadata: {e['call_sample_ids_not_in_metadata'][:5]}")
        if e['rows_without_nonref_call']:
            add('warn', 'entries_without_nonref', f"{e['rows_without_nonref_call']} entries rows with no non-ref call")
        if set(e['sign']) - {'1'}:
            add('info', 'entries_sign', f"sign values {e['sign']}")
        stats['new_entries'] = e

    return {
        'path': rd.path,
        'stats': stats,
        'findings': [f.to_dict() for f in fs],
        'worst': worst_level(fs),
    }


LEVELS = ('pass', 'info', 'warn', 'fail')


def worst_level(fs) -> str:
    worst = 'pass'
    for f in fs:
        level = f.level if isinstance(f, Finding) else f['level']
        if LEVELS.index(level) > LEVELS.index(worst):
            worst = level
    return worst


# ------------------------------------------------------------------------- runs index
def find_run_dirs(root: str, max_depth: int = 4) -> list[str]:
    root = os.path.abspath(root)
    out = []
    base_depth = root.rstrip(os.sep).count(os.sep)
    for dirpath, dirnames, filenames in os.walk(root):
        if 'metadata.json' in filenames:
            out.append(dirpath)
            dirnames[:] = []  # a run directory does not nest runs
            continue
        if dirpath.count(os.sep) - base_depth >= max_depth:
            dirnames[:] = []
        # skip Spark/Hail internals
        dirnames[:] = [d for d in dirnames if not d.endswith(('.parquet', '.ht', '.mt'))]
    return sorted(out)


def index_runs(root: str) -> list[dict]:
    rows = []
    for d in find_run_dirs(root):
        try:
            with open(os.path.join(d, 'metadata.json')) as fh:
                meta = json.load(fh)
        except (OSError, json.JSONDecodeError) as e:
            rows.append({'run_dir': d, 'error': str(e)})
            continue
        names = set(os.listdir(d))
        fams = sorted((meta.get('family_samples') or {}).keys())
        rows.append({
            'run_dir': d,
            'run_id': meta.get('run_id') or os.path.basename(d),
            'run_timestamp': run_timestamp(meta.get('run_id') or os.path.basename(d)),
            'run_contract': int(meta.get('run_contract', 1)),
            'sample_type': meta.get('sample_type'),
            'project_guids': sorted(meta.get('project_guids') or []),
            'family_guids': fams,
            'n_samples': sum(len(v) for v in (meta.get('family_samples') or {}).values()),
            'callsets': meta.get('callsets') or [],
            'has_success': SUCCESS_FILE in names,
            'has_clickhouse_success': CLICKHOUSE_SUCCESS_FILE in names,
            'has_parquet': all(f'{t}.parquet' in names for t in TABLES),
            'error': None,
        })
    return rows


def match_baseline(runs: list[dict], loaded_families: list[dict]) -> dict:
    """Map each family loaded in ClickHouse to the latest run that loaded it.

    loaded_families rows: project_guid, family_guid, sample_type. Matching is on
    (family_guid, sample_type), with the run's project_guids required to include the project.
    """
    by_family: dict[tuple, list[dict]] = {}
    for r in runs:
        if r.get('error'):
            continue
        for f in r['family_guids']:
            by_family.setdefault((f, r['sample_type']), []).append(r)

    rows = []
    counts = {'matched': 0, 'matched_without_load_marker': 0, 'no_run': 0, 'several_loaded_runs': 0}
    for lf in loaded_families:
        cands = [r for r in by_family.get((lf['family_guid'], lf['sample_type']), [])
                 if not r['project_guids'] or lf['project_guid'] in r['project_guids']]
        loaded = [r for r in cands if r['has_clickhouse_success']]
        pool = loaded or cands
        pool = sorted(pool, key=lambda r: (r['run_timestamp'], r['run_id']))
        chosen = pool[-1] if pool else None
        if chosen is None:
            status = 'no_run'
        elif loaded:
            status = 'matched'
        else:
            status = 'matched_without_load_marker'
        counts[status] += 1
        if len(loaded) > 1:
            counts['several_loaded_runs'] += 1
        rows.append({
            'project_guid': lf['project_guid'],
            'family_guid': lf['family_guid'],
            'sample_type': lf['sample_type'],
            'status': status,
            'n_candidate_runs': len(cands),
            'n_loaded_runs': len(loaded),
            'run_id': chosen['run_id'] if chosen else None,
            'run_dir': chosen['run_dir'] if chosen else None,
            'callsets': chosen['callsets'] if chosen else [],
        })
    loaded_keys = {(lf['family_guid'], lf['sample_type']) for lf in loaded_families}
    runs_not_loaded = sorted({
        r['run_id'] for r in runs if not r.get('error') and r['has_clickhouse_success']
        and not any((f, r['sample_type']) in loaded_keys for f in r['family_guids'])
    })
    return {'counts': counts, 'families': rows, 'loaded_runs_with_no_family_in_clickhouse': runs_not_loaded}
