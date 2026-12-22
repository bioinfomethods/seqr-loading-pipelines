"""The reference-data join: the predictions, populations, hgmd and screenRegionType columns of
new_variants, and the variant's is_gnomad_gt_5_percent for new_entries, without Hail.

It reads the parquet export of the pipeline's reference tables (hpc/export_reference_data.py:
<root>/<dataset>/<version>/, select/filter applied and enums decoded), or its compacted copy
(`refjoin-compact`: the same layout in ~1 MiB row groups), and joins it to vcf_split's sites with
DuckDB. Variant tables are read by row group, only those holding a site's position
(refstore.matching_rows); the joins give what the Hail pipeline gives for the same tables:

- Variant tables are joined on chrom, pos, ref and alt. A dataset with no row for the variant
  leaves its fields missing; a population (`populations.exac` and the rest) is then missing as a
  whole, not a struct of missing fields, which is what Hail writes. With a row whose fields are
  all missing it is a struct of missing fields.
- Interval tables: SCREEN gives the first region type of the matching intervals' concatenated
  `region_types` (`screen.region_types.first()`); the gnomAD non-coding constraint gives the first
  defined (non-missing; NaN counts) `z_score` of the matching intervals. "First" is the table's
  order here (export `row_idx`). Hail's interval join returns matches in the order of an internal
  priority queue, which depends on the other variants in the partition, so where a variant's
  matches would give different answers in different orders, Hail's answer is not determined by
  the variant. Such variants are counted (`order_dependent` in the stats); the real tables are not
  expected to have any (`check_intervals`).
- is_gnomad_gt_5_percent: gnomAD genomes AF_POPMAX_OR_GLOBAL > 0.05, compared as a double (a
  float32 0.05 is above it), and false when missing or NaN.
- HGMD is joined only when asked (include_hgmd): MCRI's runs do not set
  ACCESS_PRIVATE_REFERENCE_DATASETS, so production has always written it missing.

tests/test_refjoin.py checks all of this against golden Hail runs, including refjoin_synth, whose
reference tables (parity/synthetic_reference.py) exist to exercise these rules.
"""

from __future__ import annotations

import json
import os
import time

from seqr_ingest import refstore
from seqr_ingest.schemas import LEGACY

VARIANT_DATASETS = ('dbnsfp', 'eigen', 'exac', 'gnomad_exomes', 'gnomad_genomes', 'splice_ai', 'topmed')
INTERVAL_DATASETS = ('gnomad_non_coding_constraint', 'screen')
PRIVATE_DATASETS = ('hgmd',)

# exports/fields.py: new_variants field -> (dataset, export column)
PREDICTIONS = {
    'cadd': ('dbnsfp', 'CADD_phred'),
    'eigen': ('eigen', 'Eigen_phred'),
    'fathmm': ('dbnsfp', 'fathmm_MKL_coding_score'),
    'gnomad_noncoding': ('gnomad_non_coding_constraint', 'z_score'),
    'mpc': ('dbnsfp', 'MPC_score'),
    'mut_pred': ('dbnsfp', 'MutPred_score'),
    'mut_tester': ('dbnsfp', 'MutationTaster_pred'),
    'polyphen': ('dbnsfp', 'Polyphen2_HVAR_score'),
    'primate_ai': ('dbnsfp', 'PrimateAI_score'),
    'revel': ('dbnsfp', 'REVEL_score'),
    'sift': ('dbnsfp', 'SIFT_score'),
    'splice_ai': ('splice_ai', 'delta_score'),
    'splice_ai_consequence': ('splice_ai', 'splice_consequence'),
    'vest': ('dbnsfp', 'VEST4_score'),
}
_GNOMAD = {'ac': 'AC', 'af': 'AF', 'an': 'AN', 'filter_af': 'AF_POPMAX_OR_GLOBAL', 'hemi': 'Hemi', 'hom': 'Hom'}
POPULATIONS = {
    'exac': {
        'ac': 'AC_Adj',
        'af': 'AF',
        'an': 'AN_Adj',
        'filter_af': 'AF_POPMAX',
        'hemi': 'AC_Hemi',
        'het': 'AC_Het',
        'hom': 'AC_Hom',
    },
    'gnomad_exomes': _GNOMAD,
    'gnomad_genomes': _GNOMAD,
    'topmed': {'ac': 'AC', 'af': 'AF', 'an': 'AN', 'het': 'Het', 'hom': 'Hom'},
}
HGMD = {'accession': 'accession', 'classification': 'classification'}
FIVE_PERCENT = 0.05

# Interval tables are joined through bins of this many bases: each interval is listed under every
# bin it touches, so the join is an equality join plus a containment filter.
_BIN = 10_000
_DUCKDB_TYPES = {'float': 'FLOAT', 'int32': 'INTEGER', 'int64': 'BIGINT', 'string': 'VARCHAR', 'bool': 'BOOLEAN'}


class RefJoinError(Exception):
    """The reference export is missing, incomplete or not as the join expects."""


def columns_schema():
    """variantId, the reference-data columns of new_variants (legacy types), and the variant's
    is_gnomad_gt_5_percent (an entries column in the run)."""
    import pyarrow as pa

    nv, ne = LEGACY['new_variants'], LEGACY['new_entries']
    return pa.schema(
        [
            pa.field('variantId', pa.string()),
            nv.field('hgmd'),
            nv.field('screenRegionType'),
            nv.field('predictions'),
            nv.field('populations'),
            ne.field('is_gnomad_gt_5_percent'),
        ]
    )


def find_export(root: str, include_hgmd: bool = False, versions: dict | None = None) -> dict:
    """{dataset: (directory, manifest)} for the datasets a run joins. Each dataset directory must
    hold exactly one finished export (<version>/manifest.json), or the version given in versions."""
    names = [*VARIANT_DATASETS, *INTERVAL_DATASETS, *(PRIVATE_DATASETS if include_hgmd else ())]
    return {name: _locate(root, name, (versions or {}).get(name)) for name in names}


def _locate(root: str, name: str, version: str | None = None) -> tuple[str, dict]:
    ds_dir = os.path.join(root, name)
    if version:
        candidates = [version]
    else:
        candidates = sorted(
            v
            for v in (os.listdir(ds_dir) if os.path.isdir(ds_dir) else [])
            if os.path.exists(os.path.join(ds_dir, v, 'manifest.json'))
        )
    if len(candidates) != 1:
        found = ', '.join(candidates) or 'none'
        msg = f'{name}: expected one finished export under {ds_dir}, found {found}'
        raise RefJoinError(msg)
    path = os.path.join(ds_dir, candidates[0])
    try:
        with open(os.path.join(path, 'manifest.json')) as fh:
            manifest = json.load(fh)
    except OSError as e:
        msg = f'{name}: no manifest.json in {path}'
        raise RefJoinError(msg) from e
    kind = 'interval' if name in INTERVAL_DATASETS else 'variant'
    if manifest.get('dataset') != name or manifest.get('kind') != kind:
        msg = f'{path}: manifest says {manifest.get("dataset")} ({manifest.get("kind")}), expected {name} ({kind})'
        raise RefJoinError(msg)
    return path, manifest


def _intervals(path: str) -> str:
    # Only the parquet files: the export directory also holds manifest.json.
    return f"read_parquet('{_sql_str(os.path.join(path, '*.parquet'))}')"


def _sql_str(s: str) -> str:
    return s.replace("'", "''")


def _ident(s: str) -> str:
    return '"' + s.replace('"', '""') + '"'


def _duck_type(t) -> str:
    return _DUCKDB_TYPES[str(t)]


def _struct_sql(struct_type, source: dict, alias: str) -> str:
    """struct_pack of a legacy struct type, each field cast to its type from alias.<column>."""
    names = [f.name for f in struct_type]
    if set(names) != set(source):
        msg = f'mapping for {alias} does not match the schema: {sorted(names)} vs {sorted(source)}'
        raise RefJoinError(msg)
    parts = [f'{_ident(f.name)} := CAST({alias}.{_ident(source[f.name])} AS {_duck_type(f.type)})' for f in struct_type]
    return f'struct_pack({", ".join(parts)})'


def _connect(threads: int | None, memory_limit: str | None, temp_dir: str | None):
    import duckdb

    con = duckdb.connect()
    if threads:
        con.execute(f'SET threads = {int(threads)}')
    if memory_limit:
        con.execute(f"SET memory_limit = '{_sql_str(memory_limit)}'")
    if temp_dir:
        con.execute(f"SET temp_directory = '{_sql_str(temp_dir)}'")
    con.execute('SET preserve_insertion_order = false')
    return con


def annotate(
    sites,
    export: dict,
    include_hgmd: bool = False,
    threads: int | None = None,
    memory_limit: str | None = None,
    temp_dir: str | None = None,
    examples: int = 10,
    io_threads: int = refstore.IO_THREADS,
):
    """sites (a pyarrow table with variantId, chrom ('1', 'X', 'M'), pos, ref, alt) -> (a table
    of columns_schema() in the sites' order, stats). export is find_export()'s result.

    Variant datasets are read by row group (refstore.matching_rows: only row groups holding a
    site's position, io_threads reads at a time); interval datasets are read whole."""
    import numpy as np
    import pyarrow as pa

    schema = columns_schema()
    con = _connect(threads, memory_limit, temp_dir)
    sites = sites.select(['variantId', 'chrom', 'pos', 'ref', 'alt'])
    con.register('sites_in', sites.append_column('rid', pa.array(range(sites.num_rows), pa.int64())))
    con.execute("CREATE TEMP TABLE s AS SELECT rid, variantId, 'chr' || chrom AS contig, pos, ref, alt FROM sites_in")
    stats: dict = {
        'variants': sites.num_rows,
        'versions': {name: m['version'] for name, (_p, m) in export.items()},
        'matched': {},
        'order_dependent': {},
        'order_dependent_examples': {},
        'reads': {},
    }
    positions = {
        c: np.unique(np.asarray(p, np.int64))
        for c, p in con.sql('SELECT contig, list(pos) FROM s GROUP BY contig').fetchall()
    }

    joined = [d for d in (*VARIANT_DATASETS, *(PRIVATE_DATASETS if include_hgmd else ())) if d in export]
    t = time.perf_counter()
    rows, stats['reads'] = refstore.matching_rows_many(
        {d: refstore.dataset_files(export[d][0]) for d in joined}, positions, io_threads
    )
    stats['timing'] = {'reference_reads_s': round(time.perf_counter() - t, 2), 'reads': stats['reads'].pop('_timing')}
    t = time.perf_counter()
    for name in joined:
        con.register(f'rows_{name}', rows[name])
        con.execute(
            f"""CREATE TEMP TABLE j_{name} AS
            SELECT s.rid, d.* EXCLUDE (chrom, pos, ref, alt)
            FROM s JOIN rows_{name} d
              ON d.chrom = s.contig AND d.pos = s.pos AND d.ref = s.ref AND d.alt = s.alt"""
        )
        con.unregister(f'rows_{name}')
        del rows[name]
        n, distinct = con.execute(f'SELECT count(*), count(DISTINCT rid) FROM j_{name}').fetchall()[0]
        if n != distinct:
            dup = con.execute(
                f'SELECT s.variantId FROM j_{name} JOIN s USING (rid) GROUP BY ALL HAVING count(*) > 1 LIMIT 5'
            ).fetchall()
            msg = f'{name}: more than one row for {n - distinct} variants, e.g. {[r[0] for r in dup]}'
            raise RefJoinError(msg)
        stats['matched'][name] = n
    stats['timing']['variant_joins_s'] = round(time.perf_counter() - t, 2)
    t = time.perf_counter()

    _interval_join(
        con, 'screen', export['screen'][0], 'region_types[1]', 'len(region_types) > 0', 'region_type', stats, examples
    )
    _interval_join(
        con,
        'gnomad_non_coding_constraint',
        export['gnomad_non_coding_constraint'][0],
        'z_score',
        'z_score IS NOT NULL',
        'z_score',
        stats,
        examples,
    )
    stats['timing']['interval_joins_s'] = round(time.perf_counter() - t, 2)
    t = time.perf_counter()

    nv = LEGACY['new_variants']
    pred_type = nv.field('predictions').type
    pred_parts = []
    for f in pred_type:
        ds, col = PREDICTIONS[f.name]
        pred_parts.append(f'{_ident(f.name)} := CAST({ds}.{_ident(col)} AS {_duck_type(f.type)})')
    if {f.name for f in pred_type} != set(PREDICTIONS):
        msg = 'PREDICTIONS does not match the predictions schema'
        raise RefJoinError(msg)
    pop_parts = []
    for f in nv.field('populations').type:
        pop_parts.append(
            f'{_ident(f.name)} := CASE WHEN {f.name}.rid IS NOT NULL THEN {_struct_sql(f.type, POPULATIONS[f.name], f.name)} END'
        )
    hgmd_type = nv.field('hgmd').type
    if include_hgmd:
        hgmd_sql = f'CASE WHEN hgmd.rid IS NOT NULL THEN {_struct_sql(hgmd_type, HGMD, "hgmd")} END'
    else:
        hgmd_sql = f'CAST(NULL AS STRUCT({", ".join(f"{_ident(f.name)} {_duck_type(f.type)}" for f in hgmd_type)}))'
    joins = ' '.join(f'LEFT JOIN j_{d} {d} USING (rid)' for d in joined)
    gg = 'gnomad_genomes."AF_POPMAX_OR_GLOBAL"'
    tbl = con.sql(
        f"""SELECT s.variantId,
            {hgmd_sql} AS hgmd,
            screen.region_type AS screenRegionType,
            struct_pack({', '.join(pred_parts)}) AS predictions,
            struct_pack({', '.join(pop_parts)}) AS populations,
            coalesce(CAST({gg} AS DOUBLE) > CAST({FIVE_PERCENT} AS DOUBLE) AND NOT isnan({gg}), false)
                AS is_gnomad_gt_5_percent
        FROM s {joins}
          LEFT JOIN i_screen screen USING (rid)
          LEFT JOIN i_gnomad_non_coding_constraint gnomad_non_coding_constraint USING (rid)
        ORDER BY s.rid"""
    ).to_arrow_table()  # a relation: to_arrow_table is in DuckDB 1.1 and 2.x
    con.close()
    stats['timing']['assemble_s'] = round(time.perf_counter() - t, 2)
    return tbl.cast(schema), stats


def _interval_join(
    con, name: str, path: str, value: str, defined: str, out_col: str, stats: dict, examples: int
) -> None:
    """i_<name>(rid, out_col, order_dependent): value of the first matching interval (export
    order) where defined, and whether the matches hold more than one such value."""
    src = _intervals(path)
    bad = con.execute(
        f"""SELECT count(*) FILTER (WHERE start_contig IS DISTINCT FROM end_contig),
                   count(*) FILTER (WHERE end_pos < start_pos)
            FROM {src} WHERE start_contig IS NOT NULL"""
    ).fetchone()
    if bad[0] or bad[1]:
        msg = (
            f'{name}: {bad[0]} intervals span contigs and {bad[1]} end before they start; the join does not handle them'
        )
        raise RefJoinError(msg)
    # Intervals Hail could not build (invalid_missing) are missing keys and never match.
    con.execute(
        f"""CREATE TEMP TABLE iv_{name} AS
        SELECT * EXCLUDE (b), b AS bin FROM (
          SELECT *, unnest(generate_series(start_pos // {_BIN}, end_pos // {_BIN})) AS b
          FROM {src} WHERE start_contig IS NOT NULL AND start_contig IN (SELECT DISTINCT contig FROM s))"""
    )
    con.execute(
        f"""CREATE TEMP TABLE m_{name} AS
        SELECT s.rid, iv.row_idx, iv.{value} AS value, ({defined}) AS defined
        FROM s JOIN iv_{name} iv ON iv.start_contig = s.contig AND iv.bin = s.pos // {_BIN}
        WHERE (s.pos > iv.start_pos OR (iv.includes_start AND s.pos = iv.start_pos))
          AND (s.pos < iv.end_pos OR (iv.includes_end AND s.pos = iv.end_pos))"""
    )
    con.execute(
        f"""CREATE TEMP TABLE i_{name} AS
        SELECT rid,
               arg_min(value, row_idx) FILTER (WHERE defined) AS {_ident(out_col)},
               count(DISTINCT value) FILTER (WHERE defined) > 1 AS order_dependent
        FROM m_{name} GROUP BY rid"""
    )
    stats['matched'][name] = con.execute(f'SELECT count(*) FROM i_{name}').fetchone()[0]
    stats['order_dependent'][name] = con.execute(f'SELECT count(*) FROM i_{name} WHERE order_dependent').fetchone()[0]
    stats['order_dependent_examples'][name] = [
        r[0]
        for r in con.execute(
            f"""SELECT s.variantId FROM i_{name} JOIN s USING (rid)
                WHERE order_dependent ORDER BY s.rid LIMIT {int(examples)}"""
        ).fetchall()
    ]


def refjoin_file(
    sites_path: str,
    export_root: str,
    out_path: str,
    include_hgmd: bool = False,
    threads: int | None = None,
    memory_limit: str | None = None,
    temp_dir: str | None = None,
    io_threads: int = refstore.IO_THREADS,
) -> dict:
    """vcf_split's sites.parquet -> a parquet of columns_schema(). Returns the stats."""
    import pyarrow.parquet as pq

    export = find_export(export_root, include_hgmd)
    sites = pq.read_table(sites_path, columns=['variantId', 'chrom', 'pos', 'ref', 'alt'])
    tbl, stats = annotate(sites, export, include_hgmd, threads, memory_limit, temp_dir, io_threads=io_threads)
    pq.write_table(tbl, out_path)
    return stats


def check_intervals(export_root: str) -> dict:
    """For each interval dataset of an export: how many intervals overlap one earlier in the
    table (by position, after sorting), how many contain no position, and how many could not be
    built. With no overlaps, a variant matches at most one interval and the order Hail returns
    matches in cannot matter."""
    out = {}
    con = _connect(None, None, None)
    for name in INTERVAL_DATASETS:
        path, manifest = _locate(export_root, name)
        src = _intervals(path)
        # positions an interval contains, as a closed range [lo, hi]
        row = con.execute(
            f"""WITH r AS (
                  SELECT start_contig AS contig,
                         start_pos + CASE WHEN includes_start THEN 0 ELSE 1 END AS lo,
                         end_pos - CASE WHEN includes_end THEN 0 ELSE 1 END AS hi
                  FROM {src} WHERE start_contig IS NOT NULL),
                w AS (
                  SELECT lo, hi, max(hi) OVER (PARTITION BY contig ORDER BY lo, hi
                         ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS prev_hi
                  FROM r WHERE lo <= hi)
                SELECT (SELECT count(*) FROM {src}),
                       (SELECT count(*) FROM {src} WHERE start_contig IS NULL),
                       (SELECT count(*) FROM r WHERE lo > hi),
                       count(*) FILTER (WHERE prev_hi >= lo)
                FROM w"""
        ).fetchone()
        out[name] = {
            'version': manifest['version'],
            'intervals': row[0],
            'missing_interval': row[1],
            'empty': row[2],
            'overlapping_an_earlier_interval': row[3],
        }
    con.close()
    return out
