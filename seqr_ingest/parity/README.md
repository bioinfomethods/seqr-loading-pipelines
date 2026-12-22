# Parity harness: the Hail pipeline as the reference

Phase 1 replaces the Hail pipeline's VCF and genotype handling. The new code must give the same
run directory as Hail for the same VCF and pedigree. This harness produces that reference.

- `hail_golden.py` runs the real pipeline task (`RunPipelineTask`, the one production runs) on one
  VCF in a throwaway data root, and keeps the run directory it writes.
- `cases.tsv` lists the parity cases: a VCF, a sample type, and projects with their pedigrees.
- `make_goldens.sh` rebuilds the golden runs for every case (or the named ones) into
  `seqr_ingest/tests/golden/<case>/`. These are committed, so the comparison tests need no Hail.
- `seqr_ingest.golden.assert_matches_golden(run_dir, case)` compares a run directory with a case's
  golden run, using `diff-runs` keyed by `variantId`. The same check is available from the command
  line: `seqr-ingest diff-runs tests/golden/<case> <run> --ignore golden-mocks`.

## What is mocked, and so not compared

Only what cannot run on a laptop or in CI is replaced. The columns that come from these mocks are
`GOLDEN_MOCKED_COLUMNS` in `run_diff.py` (`--ignore golden-mocks`):

| Mocked | Columns left out |
|---|---|
| VEP: every variant gets the pipeline's `MOCK_38_VEP_DATA` | the `sorted*Consequences` columns, `transcripts`, entries `geneIds` |
| Reference data: the pipeline's small test tables | `predictions`, `populations`, `hgmd`, `screenRegionType`, entries `is_gnomad_gt_5_percent` |
| ClinGen allele registry: off | `CAID` |

Everything else is compared. That covers variant IDs and positions, `rsid`, liftover, filters, and
every call field (`sampleId`, `gt`, `gq`, `ab`, `dp`), together with which variant and family rows
exist at all. VEP and reference-data parity comes later, against real VEP output from HPC and the
phase 2 reference export.

The pipeline runs with MCRI's production settings: the five skippable validations each skipped by
name (as in production run logs) and no sex and relatedness checks. Naming them matters, because
`validations_to_skip=[ALL_VALIDATIONS]` would keep duplicate rows that production removes.

## Running it

It needs the pipeline's Python environment (Hail 0.2.136) and Java 11. From the
`seqr-loading-pipelines` root:

```bash
export JAVA_HOME=/path/to/jdk-11
PYTHON=/path/to/pipeline/venv/bin/python seqr_ingest/parity/make_goldens.sh          # all cases
PYTHON=... seqr_ingest/parity/make_goldens.sh 1kg30_wgs                             # one case
```

One case takes about a minute. Rebuilding a golden run gives the same content
(`diff-runs --strict-order` reports IDENTICAL).

## The cases

| Case | Input | Covers |
|---|---|---|
| `1kg30_wgs` | the pipeline's own `1kg_30variants.vcf` | a real-looking trio, with VCF_ID remapping |
| `wes_gatk` | synthetic, GATK-like, one male | FILTER forms (PASS, `.`, one, two), rsids, missing and odd AD and GQ, the 32000 DP cap, contig recoding (`1` to `chr1`), chrX PAR and non-PAR, chrY, chrM, and what is dropped (no-call rows, `MT`, alt contigs, alts of 500 bp or more) |
| `trio_dragen` | synthetic, DRAGEN-like trio plus one unrelated sample | multi-allelic splitting and min_rep, `*` alleles, phased calls, duplicate variants (which row wins), family filtering, a no-call member beside a non-ref one |
| `lrs_clair3` | synthetic, Clair3-like | split-row halves, RefCall, phasing. See below |
| `edge_ploidy` | synthetic, a male and a female | haploid calls on chrX, chrY and chrM, partial calls (`./1`, `1/.`) |
| `vep_synth` | synthetic, one sample, with a VEP fixture | the VEP transform: transcript ranking and ties, LoF (HC, LC filters, NAGNAG), SpliceRegion, UTRAnnotator, exon/intron, MANE, AlphaMissense, motif and regulatory features, intergenic and upstream-only variants |
| `refjoin_synth` | synthetic, one sample, with synthetic reference tables (`synthetic_reference.py`) | the reference join: exact-allele matches, multi-allelic reference rows, dbNSFP's chrM filter, missing enum ids, NaN, missing rows vs rows of missing fields, the 5% gnomAD cutoff at exactly 0.05, interval edges, overlapping intervals, HGMD |

The synthetic VCFs and pedigrees in `synthetic/` are written by `synthetic_vcfs.py`, which says
beside every row what it is for. Change a case there, rerun it, then rerun `make_goldens.sh` for
the case. The inputs are as bare as MCRI's pre-load cleanup leaves VCFs: no INFO, and only
genotype FORMAT fields.

**Clair3 and its `AF` field.** Clair3 declares FORMAT `AF` as `Number=1`, and `bcftools norm -m`
leaves two values on split rows. Hail fails the whole VCF on that, although the pipeline never
reads `AF`. `lrs_clair3.raw.vcf` keeps the broken field, and `lrs_clair3.vcf` is the same file
without it. The golden is made from the second. `vcf_split` must give the same result from
either (`tests/test_vcf_split.py`). It reads only GT, AD and GQ and ignores every other field.

## vcf_split parity

`seqr_ingest.vcf_split` writes the genotype half of a run: sites and family entries, with no keys
and nothing that comes from annotation. `seqr_ingest.golden.split_differences(out_dir, case)`
projects the golden run onto those columns and lists every difference. `tests/test_vcf_split.py`
runs every case through it. Behaviours that only these goldens show (see the module docstring
for the full list):

- On split multi-allelic rows GQ is copied, never recomputed from PL, because PL is dropped
  before the split.
- Duplicate variants keep the first row: rows split from multi-allelic sites before bi-allelic
  rows, even when the split row min-reps onto a later position. Non-ref counts are not used.
  This is the rule when each skippable validation is named (upstream's setting and the
  goldens'). MCRI's Hail runs pass `--validations-to-skip all`, which skips the de-duplication
  at import; duplicates are then removed later (`get_callset_mt`), and the winner differs in
  one case: a split row that min-reps onto a bi-allelic row at a later position loses to it
  (trio_dragen `2-2012001-A-T`; the same-position duplicates agree). Reproduce with
  `hail_golden.py ... --validations-to-skip all`.
- Partial calls are missing calls. A haploid `1` has `gt` 1.
- Variants with no non-ref call (hom-ref only, RefCall) are still new variants, with no entries.
- A missing `AD` value on a split allele makes both split AD values missing, so `dp` is 0.

## VEP parity

VEP cannot run here, so a case may name a **VEP fixture** (fifth column of `cases.tsv`): VEP JSON
lines, one per variant. `fake_vep.py` stands in for the VEP command and answers from the
fixture. For the golden, the harness writes the production `vep-GRCh38.json` with only its
`command` replaced, so the real `hl.vep` writes the input, runs the command and parses the JSON
with the production schema. That golden's VEP columns are then compared; its `golden.json`
no longer lists `vep` as mocked.

The new code runs the same way: `seqr-ingest vep-run` with the same config (fake command)
feeds the same input, and `vep-transform` must give the golden's columns
(`golden.vep_differences`, `tests/test_vep_transform.py`). Findings from probing Hail's JSON
import are in the `vep_transform` docstring. The most surprising one: a float field is
missing when VEP prints an integer, so an AlphaMissense score of exactly `1` is lost.

`vep_synth`'s fixture is hand-written VEP 110 JSON. A fixture of **real** VEP output for public
variants (made on HPC with the production command, see the plan) replaces guesswork about what
VEP and its plugins actually print.

## Liftover parity

`seqr_ingest.liftover` lifts each site's GRCh38 position with pyliftover and the pipeline's chain
(`v03_pipeline/var/liftover/grch38_to_grch37.over.chain.gz`, shipped in the package as
`seqr_ingest/data/`; a test checks the copy is identical) and keeps the GRCh37 contig only when it
is standard (1-22, X, Y, M, without `chr`), as `exports/fields.py` does. Two checks:

- `parity/liftover_hail.py positions` runs Hail's `hl.liftover` on every chain block edge of
  chr1-22, X, Y, M (first and last base of each block and the bases either side) plus 200,000
  random positions: 754k positions, 178k of them through - strand chains, 136k unmapped. All
  matched. `tests/data/liftover/hail_grch38_to_grch37.tsv.gz` keeps every 15th row.
- A position inside blocks of two chains is unmapped in Hail (htsjdk), and here. The pipeline's
  chain has no such positions; `tests/data/liftover/overlap.chain` is a made-up one, with
  Hail's answers beside it.

The goldens' `liftedOverChrom`/`liftedOverPos` come from the real chain (not mocked), and
`tests/test_liftover.py` checks every case through `vcf_split`.

## Reference-data parity

`seqr_ingest.refjoin` joins vcf_split's sites to the parquet export of the reference tables
(`hpc/export_reference_data.py`, the script that exports MCRI's real tables). `make_refjoin_fixtures.sh`
runs that script on the pipeline's test tables and on the synthetic tables, into
`tests/data/refjoin/`, and `tests/test_refjoin.py` checks every golden's `hgmd`, `screenRegionType`,
`predictions`, `populations` and `is_gnomad_gt_5_percent` against them. The golden runs join HGMD
(`ACCESS_PRIVATE_REFERENCE_DATASETS` is on in `hail_golden.py`); MCRI's production runs do not,
so `refjoin` leaves it missing unless asked.

What the goldens showed, beyond the field mapping in `exports/fields.py`:

- A population with no reference row is missing as a whole (`populations.exac` is null), not a
  struct of missing fields; a row whose fields are all missing gives the struct.
- `is_gnomad_gt_5_percent` compares the float32 as a double: 0.05 stored as float32 is above 0.05.
  NaN and missing are false.
- **Interval match order.** Hail's interval join returns a variant's matching intervals in the
  order of an internal priority queue (by interval end), which depends on the other variants in
  the partition, not in table order. Where a variant's matches give different answers in different
  orders, Hail's answer is not a function of the variant. `refjoin` takes table order and counts
  such variants (`order_dependent`); refjoin_synth has two where Hail's pick differs
  (`HAIL_ORDER_ARTIFACTS` in the test). Real SCREEN and constraint intervals are expected not to
  overlap at all (the pipeline builds both half-open from BED-style files), so no variant would be
  affected; `seqr-ingest refjoin-check` counts overlaps in an export.

To rebuild after changing the synthetic tables: `make_goldens.sh refjoin_synth`, then
`make_refjoin_fixtures.sh` (both in the pipeline environment).

## Adding a case

Add a line to `cases.tsv` and run `make_goldens.sh <name>`. **Use only public or synthetic data:**
golden runs are committed. To cover a pattern found in MCRI VCFs (phase 0 profiling), write a
small synthetic VCF that has the pattern; never copy patient records.
