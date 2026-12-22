"""Assemble a run directory (contract 2) from the split and the annotation rows.

A run directory is what the loader reads:

  runs/<run_id>/new_variants.parquet/part-<contig>.parquet     contract2('new_variants')
               /new_transcripts.parquet/part-<contig>.parquet  contract2('new_transcripts')
               /new_entries.parquet/part-<contig>.parquet      contract2('new_entries')
               /metadata.json                                  Hail's keys + run_contract, assay
               /READY                                          written last

It is built one contig at a time (assemble_contig: memory is one contig's rows) in a staging
directory beside the runs (runs/.staging/<run_id>, on the same filesystem), then finish_run
checks every contig is there, writes metadata.json, renames the staging directory into place
(atomic) and writes READY. A run directory is never changed afterwards.

Columns: new_variants has every site of the run (the loader inserts annotations only where
absent, so every load re-sends them), with xpos..rsid from the split, CAID missing (MCRI's runs
have no CAIDs), and the rest from the variant's annotation row. new_transcripts has a row per
variant. new_entries is the split's family entries plus the variant's is_gnomad_gt_5_percent and
geneIds.
"""

from __future__ import annotations

import json
import os
import shutil

from seqr_ingest import schemas
from seqr_ingest.variant_cache import level_schema

TABLES = ('new_variants', 'new_transcripts', 'new_entries')
READY = 'READY'
_CONTIG_NUMBER = {**{f'chr{i}': i for i in range(1, 23)}, 'chrX': 23, 'chrY': 24, 'chrM': 25}


class AssembleError(Exception):
    """The inputs do not make a complete, consistent run."""


def staging_dir(runs_root: str, run_id: str) -> str:
    return os.path.join(runs_root, '.staging', run_id)


def _chrom(contig: str) -> str:
    return contig[3:] if contig.startswith('chr') else contig


def contigs_of(sites_path: str) -> list[str]:
    """The contigs of a split's sites, in genome order."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    chroms = pc.unique(pq.read_table(sites_path, columns=['chrom'])['chrom']).to_pylist()
    return sorted((f'chr{c}' for c in chroms), key=lambda c: _CONTIG_NUMBER.get(c, 99))


def read_contig(sites_path: str, entries_path: str, contig: str):
    """(sites, entries) of one contig from a split."""
    import pyarrow.parquet as pq

    sites = pq.read_table(sites_path, filters=[('chrom', '=', _chrom(contig))])
    n = _CONTIG_NUMBER[contig]
    entries = pq.read_table(
        entries_path, filters=[('xpos', '>=', n * 1_000_000_000), ('xpos', '<', (n + 1) * 1_000_000_000)]
    )
    return sites, entries


def _annotations(annotation_paths, variant_ids):
    """The annotation rows for variant_ids from the given files: one per variant (copies of a
    row, as two cache shards can hold, are dropped)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    from seqr_ingest.cache import dedupe

    schema = level_schema('annotation')
    parts = []
    for p in annotation_paths:
        t = pq.read_table(p)
        parts.append(t.filter(pc.is_in(t['variantId'], value_set=variant_ids)).select(schema.names).cast(schema))
    if not parts:
        return schema.empty_table()
    return dedupe(pa.concat_tables(parts))


def _write_part(staging: str, table: str, contig: str, tbl) -> None:
    import pyarrow.parquet as pq

    d = os.path.join(staging, f'{table}.parquet')
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f'part-{contig}.parquet')
    pq.write_table(tbl, path + '.tmp', compression='zstd')
    os.replace(path + '.tmp', path)


def assemble_contig(sites, entries, annotation_paths, contig: str, staging: str) -> dict:
    """Write contig's part of the three tables into staging. sites and entries: the contig's
    rows of the split (read_contig); annotation_paths: files holding an annotation row for
    every site (cache hits and newly built rows). Returns row counts."""
    import pyarrow as pa
    import pyarrow.compute as pc

    sites = sites.sort_by([('xpos', 'ascending'), ('variantId', 'ascending')])
    ids = sites['variantId']
    ann = _annotations(annotation_paths, ids)
    idx = pc.index_in(ids, value_set=ann['variantId'])
    if idx.null_count:
        missing = sites.filter(pc.is_null(idx))['variantId'].to_pylist()
        msg = f'{contig}: {len(missing)} sites have no annotation row, e.g. {missing[:5]}'
        raise AssembleError(msg)
    a = ann.take(idx)

    nv_schema = schemas.contract2('new_variants')
    cols = {}
    for f in nv_schema:
        if f.name in sites.column_names:
            cols[f.name] = sites[f.name]
        elif f.name in a.column_names:
            cols[f.name] = a[f.name]
        elif f.name == 'CAID':
            cols[f.name] = pa.nulls(sites.num_rows, pa.string())
        else:
            msg = f'no source for new_variants.{f.name}'
            raise AssembleError(msg)
    _write_part(staging, 'new_variants', contig, pa.table(cols).cast(nv_schema))

    nt_schema = schemas.contract2('new_transcripts')
    _write_part(
        staging,
        'new_transcripts',
        contig,
        pa.table({'variantId': ids, 'transcripts': a['transcripts']}).cast(nt_schema),
    )

    ne_schema = schemas.contract2('new_entries')
    eidx = pc.index_in(entries['variantId'], value_set=ann['variantId'])
    if eidx.null_count:
        msg = f'{contig}: {eidx.null_count} entries are for variants not among the sites'
        raise AssembleError(msg)
    ea = ann.take(eidx)
    ecols = {}
    for f in ne_schema:
        ecols[f.name] = entries[f.name] if f.name in entries.column_names else ea[f.name]
    ent = pa.table(ecols).cast(ne_schema)
    ent = ent.sort_by([('xpos', 'ascending'), ('variantId', 'ascending'), ('family_guid', 'ascending')])
    _write_part(staging, 'new_entries', contig, ent)
    return {'variants': sites.num_rows, 'entries': entries.num_rows}


def _missing_samples(split_summary: dict) -> dict:
    """failed_family_samples.missing_samples as Hail writes it."""
    out = {}
    for fams in split_summary.get('missing_samples', {}).values():
        for fam, missing in fams.items():
            listed = '{' + ', '.join(repr(s) for s in sorted(missing)) + '}'
            out[fam] = {
                'samples': split_summary.get('failed_families', {}).get(fam, sorted(missing)),
                'reasons': [f'Missing samples: {listed}'],
            }
    return out


def run_metadata(
    run_id: str,
    callset: str,
    sample_type: str,
    project_guids: list[str],
    split_summary: dict,
    assay: str = '',
    provenance: dict | None = None,
) -> dict:
    """metadata.json: the keys the Hail pipeline writes (seqr reads family_samples, callsets,
    sample_type, failed_family_samples), plus run_contract 2, assay and provenance."""
    return {
        'callsets': [callset],
        'run_id': run_id,
        'sample_type': sample_type,
        'project_guids': list(project_guids),
        'family_samples': split_summary['family_samples'],
        'failed_family_samples': {
            'missing_samples': _missing_samples(split_summary),
            'relatedness_check': {},
            'sex_check': {},
            'ploidy_check': {},
        },
        'relatedness_check_file_path': None,
        'sample_qc': {},
        'run_contract': 2,
        'assay': assay,
        'seqr_ingest': provenance or {},
    }


def finish_run(staging: str, runs_root: str, run_id: str, sites_path: str, entries_path: str, metadata: dict) -> str:
    """Check staging holds every contig of the split with all its rows, write metadata.json,
    rename it to runs_root/run_id and write READY. Returns the run directory."""
    import pyarrow.parquet as pq

    final = os.path.join(runs_root, run_id)
    if os.path.exists(final):
        msg = f'{final} exists: runs are never rewritten'
        raise AssembleError(msg)
    contigs = contigs_of(sites_path)
    for t in TABLES:
        d = os.path.join(staging, f'{t}.parquet')
        have = (
            sorted(f[len('part-') : -len('.parquet')] for f in os.listdir(d) if f.endswith('.parquet'))
            if os.path.isdir(d)
            else []
        )
        if sorted(have) != sorted(contigs):
            msg = f'{t}: parts for {have}, the split has {contigs}'
            raise AssembleError(msg)
    counts = {
        t: sum(pq.read_metadata(os.path.join(staging, f'{t}.parquet', f'part-{c}.parquet')).num_rows for c in contigs)
        for t in TABLES
    }
    want = {
        'new_variants': pq.read_metadata(sites_path).num_rows,
        'new_transcripts': pq.read_metadata(sites_path).num_rows,
        'new_entries': pq.read_metadata(entries_path).num_rows,
    }
    if counts != want:
        msg = f'row counts {counts}, the split has {want}'
        raise AssembleError(msg)
    with open(os.path.join(staging, 'metadata.json'), 'w') as fh:
        json.dump(metadata, fh, indent=1)
    os.makedirs(runs_root, exist_ok=True)
    os.rename(staging, final)
    with open(os.path.join(final, READY), 'w') as fh:
        fh.write('')
    return final


def discard_staging(runs_root: str, run_id: str) -> None:
    shutil.rmtree(staging_dir(runs_root, run_id), ignore_errors=True)
