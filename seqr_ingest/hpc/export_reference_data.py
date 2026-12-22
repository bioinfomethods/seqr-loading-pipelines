"""One-off export of the Hail pipeline's GRCh38 SNV/indel reference datasets to parquet, for the
Hail-free reference join (seqr_ingest refjoin).

Run it inside the Hail pipeline's container with the pipeline's environment (Hail, /v03_pipeline,
REFERENCE_DATASETS_DIR and the rest as the loading pipeline sees them), so it exports exactly the
tables a run would join:

    export_reference_data.py --list
    export_reference_data.py --out DIR [--dataset NAME ...] [--driver-memory 16g]

Each dataset is read from the path the pipeline reads it from (`valid_reference_dataset_path`)
and given the same treatment a run gives it before the values reach the new_variants parquet:

- the dataset's `select` and `filter` (WriteNewVariantsTableTask; e.g. dbNSFP drops chrM rows);
- enum ids decoded to strings with the table's own `enums` global, as
  unmap_reference_dataset_annotation_enums does (`x_id` -> `x`, `x_ids` -> `xs`), and HGMD's
  `class` renamed `classification`;
- nothing else: the per-field renames into `predictions`/`populations` are left to refjoin.

Variant tables (keyed by locus, alleles) are written as DIR/<dataset>/<version>/chrom=<contig>/
part-*.parquet with columns pos, ref, alt and the row fields, in the table's key order. Rows whose
alleles are not exactly [ref, alt] can never match a split variant and are counted, not written.
Interval tables (SCREEN, gnomAD non-coding constraint) are written whole with the interval's
bounds and inclusivity and `row_idx`, the table's order, which decides `.first()` in the
pipeline. Each dataset gets a manifest.json (source path, version and enums globals, Hail row
type, counts) and is written to a .tmp directory and renamed when complete, so a finished
<version>/ directory is always whole. Datasets already exported are skipped.
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import shutil
import socket
import sys
import tempfile


def _datasets():
    from v03_pipeline.lib.core import DatasetType, ReferenceGenome
    from v03_pipeline.lib.reference_datasets.reference_dataset import ReferenceDataset

    return sorted(
        ReferenceDataset.for_reference_genome_dataset_type_annotations(ReferenceGenome.GRCh38, DatasetType.SNV_INDEL),
        key=lambda d: d.value,
    )


def _decode_enums(ht, enums: dict):
    """unmap_reference_dataset_annotation_enums, on the reference table itself."""
    import hail as hl

    def lookup(lit):
        return lambda i: lit[i]

    for name, values in enums.items():
        lit = hl.literal(list(values), hl.tarray(hl.tstr))
        if f'{name}_ids' in ht.row:
            ht = ht.annotate(**{f'{name}s': ht[f'{name}_ids'].map(lookup(lit))}).drop(f'{name}_ids')
        elif f'{name}_id' in ht.row:
            ht = ht.annotate(**{name: lit[ht[f'{name}_id']]}).drop(f'{name}_id')
    return ht


def export_dataset(dataset, out_root: str, spark) -> dict:
    import hail as hl
    from v03_pipeline.lib.core import DatasetType, ReferenceGenome
    from v03_pipeline.lib.core.feature_flag import FeatureFlag
    from v03_pipeline.lib.paths import valid_reference_dataset_path
    from v03_pipeline.lib.reference_datasets.reference_dataset import ReferenceDataset

    rg, dt = ReferenceGenome.GRCh38, DatasetType.SNV_INDEL
    source = valid_reference_dataset_path(rg, dataset)
    ht = hl.read_table(source)
    version = dataset.version(rg)  # the path's version; the table's own global is recorded too
    table_version = hl.eval(ht.globals.version)
    enums = hl.eval(ht.globals.enums)
    enums = {k: list(v) for k, v in (dict(enums) if enums else {}).items()}

    final = os.path.join(out_root, dataset.value, version)
    if os.path.exists(os.path.join(final, 'manifest.json')):
        print(f'{dataset.value}: {final} already exported, skipping', file=sys.stderr)
        return json.load(open(os.path.join(final, 'manifest.json')))

    applied = []
    # WriteNewVariantsTableTask applies select and filter only to the joined (not formatting) datasets.
    if not dataset.formatting_annotation:
        if dataset.select:
            ht = dataset.select(rg, dt, ht)
            applied.append('select')
        if dataset.filter:
            ht = dataset.filter(rg, dt, ht)
            applied.append('filter')
    ht = _decode_enums(ht, enums)
    if dataset == ReferenceDataset.hgmd and 'class' in ht.row:
        ht = ht.annotate(classification=ht['class']).drop('class')
    row_type = str(ht.row_value.dtype)
    key = list(ht.key)

    tmp = final + '.tmp'
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(os.path.dirname(final), exist_ok=True)
    counts: dict = {}
    if key == ['locus', 'alleles']:
        counts['rows_not_biallelic'] = ht.aggregate(hl.agg.count_where(hl.len(ht.alleles) != 2))
        ht = ht.filter(hl.len(ht.alleles) == 2)
        ht = ht.key_by()
        ht = ht.select(
            chrom=ht.locus.contig,
            pos=ht.locus.position,
            ref=ht.alleles[0],
            alt=ht.alleles[1],
            **{f: ht[f] for f in ht.row if f not in ('locus', 'alleles')},
        )
        df = ht.to_spark(flatten=False)
        df.write.partitionBy('chrom').parquet(tmp, mode='error')
        kind = 'variant'
    elif key == ['interval']:
        ht = ht.add_index('row_idx')
        ht = ht.key_by()
        iv = ht.interval
        ht = ht.select(
            row_idx=ht.row_idx,
            start_contig=iv.start.contig,
            start_pos=iv.start.position,
            end_contig=iv.end.contig,
            end_pos=iv.end.position,
            includes_start=iv.includes_start,
            includes_end=iv.includes_end,
            **{f: ht[f] for f in ht.row if f not in ('interval', 'row_idx')},
        )
        df = ht.to_spark(flatten=False)
        df.coalesce(1).write.parquet(tmp, mode='error')
        kind = 'interval'
    else:
        msg = f'{dataset.value}: unexpected key {key}'
        raise SystemExit(msg)

    counts['rows_written'] = spark.read.parquet(tmp).count()
    manifest = {
        'dataset': dataset.value,
        'kind': kind,
        'version': version,
        'table_version_global': table_version,
        'enums': enums,
        'source': source,
        'hail_row_type_after_select_filter_decode': row_type,
        'select_filter_applied': applied,
        'access_private_reference_datasets': FeatureFlag.ACCESS_PRIVATE_REFERENCE_DATASETS,
        'counts': counts,
        'hail_version': hl.version(),
        'exported_at': datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),
        'host': socket.gethostname(),
    }
    with open(os.path.join(tmp, 'manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=1)
    os.replace(tmp, final)
    print(f'{dataset.value} {version}: {counts}', file=sys.stderr)
    return manifest


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--list', action='store_true', help='print the datasets a GRCh38 SNV/indel run joins, and exit')
    p.add_argument('--out', help='export root, e.g. .../reference-export/GRCh38')
    p.add_argument('--dataset', action='append', help='only this dataset (repeatable); default all')
    p.add_argument('--driver-memory', default='16g')
    p.add_argument('--tmp-dir', default=None, help='Hail/Spark scratch (default: $TMPDIR)')
    a = p.parse_args(argv)

    if a.list:
        from v03_pipeline.lib.core import Env, ReferenceGenome
        from v03_pipeline.lib.paths import valid_reference_dataset_path

        print(f'REFERENCE_DATASETS_DIR={Env.REFERENCE_DATASETS_DIR}')
        for d in _datasets():
            path = valid_reference_dataset_path(ReferenceGenome.GRCh38, d)
            print(f'{d.value}\t{path}\t{"present" if os.path.exists(path) else "MISSING"}')
        return 0
    if not a.out:
        p.error('--out is required (or --list)')

    import hail as hl

    tmp = a.tmp_dir or tempfile.gettempdir()
    hl.init(
        tmp_dir=tmp,
        local_tmpdir=tmp,
        log=os.path.join(tmp, f'export_reference_data_{os.getpid()}.log'),
        spark_conf={'spark.driver.memory': a.driver_memory},
        quiet=True,
    )
    from pyspark.sql import SparkSession

    spark = SparkSession.builder.getOrCreate()
    names = set(a.dataset or [])
    datasets = [d for d in _datasets() if not names or d.value in names]
    unknown = names - {d.value for d in datasets}
    if unknown:
        p.error(f'not a dataset a GRCh38 SNV/indel run joins: {sorted(unknown)} (see --list)')
    os.makedirs(a.out, exist_ok=True)
    for d in datasets:
        export_dataset(d, a.out, spark)
    return 0


if __name__ == '__main__':
    sys.exit(main())
