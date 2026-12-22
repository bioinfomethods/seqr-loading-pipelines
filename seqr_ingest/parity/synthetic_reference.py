"""Synthetic GRCh38 reference tables for the refjoin_synth parity case.

The pipeline's own test tables (v03_pipeline/var/test/reference_datasets) hold one variant, so
they show the joins work but not the rules at their edges. This writes a copy of that directory
with the ten SNV/indel tables replaced by invented rows, each there for one rule. The rows below
say which. Every other table is copied unchanged.

    PYTHONPATH=. python seqr_ingest/parity/synthetic_reference.py OUT_DIR

writes OUT_DIR/<dataset>/<version>.ht (the layout of .../reference_datasets/GRCh38). Run from the
seqr-loading-pipelines root in the pipeline environment (Hail, Java 11). The tables keep the test
tables' row types and globals (version, enums), so the pipeline reads them as it reads real ones.
make_goldens.sh builds them for the refjoin_synth golden run, and make_refjoin_fixtures.sh
exports them (export_reference_data.py) for tests/test_refjoin.py. The VCF that goes with them is
refjoin_synth.vcf, written by synthetic_vcfs.py.

All values are invented.
"""

from __future__ import annotations

import math
import os
import shutil
import sys

TEST_TABLES = 'v03_pipeline/var/test/reference_datasets/GRCh38'
NAN = math.nan

# Variant tables: (contig, pos, alleles, {field: value}). Fields left out are missing.
# Enum fields take the enum string; it is turned into the table's id here.
VARIANT_ROWS: dict[str, list[tuple]] = {
    'dbnsfp': [
        # every field, all populated
        (
            'chr1',
            1200100,
            ['A', 'G'],
            {
                'SIFT_score': 0.01,
                'MutationTaster_pred': 'A',
                'REVEL_score': 0.9,
                'Polyphen2_HVAR_score': 0.99,
                'VEST4_score': 0.8,
                'MutPred_score': 0.7,
                'fathmm_MKL_coding_score': 0.6,
                'CADD_phred': 25.5,
                'MPC_score': 1.25,
                'PrimateAI_score': 0.5,
            },
        ),
        # multi-allelic VCF row split: only the A>G half is here
        ('chr1', 1200600, ['A', 'G'], {'CADD_phred': 12.0, 'MutationTaster_pred': 'N'}),
        # enum id missing; a NaN score
        ('chr1', 1200800, ['C', 'G'], {'CADD_phred': NAN, 'REVEL_score': 0.0}),
        # chrM: dbNSFP's filter drops it, so the variant gets no dbNSFP fields
        ('chrM', 3000, ['A', 'G'], {'CADD_phred': 30.0, 'MutationTaster_pred': 'D'}),
        # same locus as a VCF variant, other alt: no match
        ('chr1', 1201000, ['T', 'C'], {'CADD_phred': 5.0}),
        ('chrX', 6000000, ['G', 'C'], {'CADD_phred': 15.0, 'MutationTaster_pred': 'P'}),
    ],
    'eigen': [
        ('chr1', 1200100, ['A', 'G'], {'Eigen_phred': 3.5}),
        # multi-allelic reference row: never matches a split variant
        ('chr1', 1200500, ['A', 'C', 'G'], {'Eigen_phred': 9.0}),
        # chrM is kept here (only dbNSFP filters it)
        ('chrM', 3000, ['A', 'G'], {'Eigen_phred': 1.25}),
    ],
    'exac': [
        (
            'chr1',
            1200100,
            ['A', 'G'],
            {'AF_POPMAX': 0.02, 'AF': 0.01, 'AC_Adj': 10, 'AC_Het': 8, 'AC_Hom': 1, 'AC_Hemi': None, 'AN_Adj': 1000},
        ),
        ('chr1', 1200700, ['AT', 'A'], {'AF': 0.5, 'AC_Adj': 5, 'AN_Adj': 10}),
        ('chrX', 6000000, ['G', 'C'], {'AF': 0.1, 'AC_Adj': 3, 'AC_Hemi': 2, 'AN_Adj': 30}),
    ],
    'gnomad_exomes': [
        (
            'chr1',
            1200100,
            ['A', 'G'],
            {'AF': 0.03, 'AN': 2000, 'AC': 60, 'Hom': 2, 'AF_POPMAX_OR_GLOBAL': 0.04, 'FAF_AF': 0.025, 'Hemi': 0},
        ),
        # NaN AF
        ('chr1', 1200300, ['G', 'A'], {'AF': NAN, 'AN': 0, 'AC': 0}),
        ('chr1', 1200700, ['AT', 'A'], {'AF': 0.2, 'AN': 100, 'AC': 20, 'Hom': 1}),
        ('chrX', 6000000, ['G', 'C'], {'AF': 0.1, 'AN': 50, 'AC': 5, 'Hemi': 4, 'AF_POPMAX_OR_GLOBAL': 0.12}),
    ],
    'gnomad_genomes': [
        # is_gnomad_gt_5_percent: AF_POPMAX_OR_GLOBAL > 0.05 ...
        ('chr1', 1200100, ['A', 'G'], {'AF': 0.05, 'AN': 100, 'AC': 5, 'Hom': 0, 'AF_POPMAX_OR_GLOBAL': 0.06}),
        # ... exactly 0.05 as a float32 (0.0500000007 as a double)
        ('chr1', 1200200, ['C', 'T'], {'AF': 0.05, 'AF_POPMAX_OR_GLOBAL': 0.05}),
        # ... a row with every field missing
        ('chr1', 1200300, ['G', 'A'], {}),
        # ... NaN
        ('chr1', 1200400, ['T', 'C'], {'AF': NAN, 'AF_POPMAX_OR_GLOBAL': NAN}),
        # ... just under
        ('chr1', 1200700, ['AT', 'A'], {'AF': 0.04, 'AF_POPMAX_OR_GLOBAL': 0.0499}),
        ('chrX', 6000000, ['G', 'C'], {'AF': 0.3, 'AN': 40, 'AC': 12, 'Hemi': 7, 'AF_POPMAX_OR_GLOBAL': 0.5}),
    ],
    'splice_ai': [
        ('chr1', 1200100, ['A', 'G'], {'delta_score': 0.5, 'splice_consequence': 'Acceptor gain'}),
        ('chr1', 1200600, ['A', 'G'], {'delta_score': 0.0, 'splice_consequence': 'No consequence'}),
        # enum id missing, NaN score
        ('chr1', 1200800, ['C', 'G'], {'delta_score': NAN}),
    ],
    'topmed': [
        ('chr1', 1200100, ['A', 'G'], {'AC': 7, 'AF': 0.007, 'AN': 1000, 'Hom': 1, 'Het': 5}),
        ('chr1', 1200500, ['A', 'C', 'G'], {'AC': 1}),
        ('chr1', 1200700, ['AT', 'A'], {'AC': 2, 'AF': 0.2, 'AN': 10, 'Hom': 0, 'Het': 2}),
    ],
    'hgmd': [
        ('chr1', 1200100, ['A', 'G'], {'accession': 'CM000001', 'class': 'DM'}),
        ('chrX', 6000000, ['G', 'C'], {'accession': 'CM000002', 'class': 'DM?'}),
        # class missing
        ('chr1', 1200800, ['C', 'G'], {'accession': 'CM000003'}),
    ],
}

# Interval tables on chr2: (start, end, includes_start, includes_end, value). The VCF's chr2
# variants (synthetic_vcfs.refjoin_synth) sit inside, between and on the edges of these. Hail
# keeps an interval table sorted by interval, and a run takes, for each variant, the matches in
# that order: SCREEN's region types are concatenated and the first kept; for the constraint,
# the first defined z_score.
SCREEN_INTERVALS = [
    (3000, 3100, True, False, ['CTCF-only']),
    (3050, 3200, True, True, ['PLS', 'dELS']),
    (3100, 3300, False, True, ['DNase-only']),  # open start: 3100 is not in it
    (3100, 3150, True, False, ['pELS']),  # same start as above, closed
    (3400, 3500, True, True, []),  # no region types: skipped by the flatmap
    (3450, 3460, True, True, ['low-DNase']),
    (3600, 3600, True, True, ['CTCF-bound']),  # one position
]
CONSTRAINT_INTERVALS = [
    (3000, 3100, True, False, None),  # missing z_score: not "defined", skipped
    (3050, 3200, True, True, 1.5),
    (3050, 3060, True, True, NAN),  # NaN is defined
    (3100, 3300, False, True, -2.25),
    (3600, 3600, True, True, 0.0),
]


def build(out: str) -> None:
    import hail as hl

    hl.init(quiet=True, log='/dev/null')
    if os.path.exists(out):
        shutil.rmtree(out)
    os.makedirs(out)
    for name in sorted(os.listdir(TEST_TABLES)):
        src_dir = os.path.join(TEST_TABLES, name)
        if name not in VARIANT_ROWS and name not in ('screen', 'gnomad_non_coding_constraint'):
            shutil.copytree(src_dir, os.path.join(out, name))
            continue
        # the test table the pipeline would read: its row type and globals are kept
        version = sorted(v for v in os.listdir(src_dir) if v.endswith('.ht'))[-1]
        src = hl.read_table(os.path.join(src_dir, version))
        enums = hl.eval(src.globals.enums)
        row_type = src.row.dtype
        if name in VARIANT_ROWS:
            rows = [_variant_row(row_type, enums, *r) for r in VARIANT_ROWS[name]]
            key = ['locus', 'alleles']
        else:
            rows = [_interval_row(name, row_type, enums, *r) for r in _intervals(name)]
            key = ['interval']
        ht = hl.Table.parallelize(rows, row_type, key=key, n_partitions=1)
        ht = ht.annotate_globals(**hl.eval(src.globals))
        os.makedirs(os.path.join(out, name))
        ht.write(os.path.join(out, name, version))
        print(f'{name}/{version}: {len(rows)} rows', file=sys.stderr)


def _intervals(name):
    return SCREEN_INTERVALS if name == 'screen' else CONSTRAINT_INTERVALS


def _enum_id(enums, field, value):
    return None if value is None else list(enums[field]).index(value)


def _variant_row(row_type, enums, contig, pos, alleles, values):
    import hail as hl

    row = dict.fromkeys(row_type)
    row['locus'] = hl.Locus(contig, pos, 'GRCh38')
    row['alleles'] = alleles
    for f, v in values.items():
        if f'{f}_id' in row_type:
            row[f'{f}_id'] = _enum_id(enums, f, v)
        else:
            assert f in row_type, (f, row_type)
            row[f] = v
    return row


def _interval_row(name, row_type, enums, start, end, inc_start, inc_end, value):
    import hail as hl

    interval = hl.Interval(
        hl.Locus('chr2', start, 'GRCh38'),
        hl.Locus('chr2', end, 'GRCh38'),
        includes_start=inc_start,
        includes_end=inc_end,
    )
    if name == 'screen':
        return {'interval': interval, 'region_type_ids': [_enum_id(enums, 'region_type', v) for v in value]}
    return {'interval': interval, 'z_score': value}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    build(sys.argv[1])
