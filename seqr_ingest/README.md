# seqr-ingest

The Hail-free SNV/indel ingest pipeline for MCRI seqr. The design is in
`plans/HAILLESS_PIPELINE_IMPLEMENTATION.md` in the seqr repository.

It is a separate installable project with no Hail or Spark dependency: pyarrow, duckdb and
clickhouse-driver only. `vcf_profile` uses the Python standard library alone.

**Status: phase 0.** These are tools for checking the plan's assumptions on MCRI infrastructure.
See [PHASE0.md](PHASE0.md) for the runbook.

| Module | Purpose |
|---|---|
| `vcf_profile` | Profiles VCFs for the patterns that decide Hail parity (caller, ploidy, AD/PL/GQ, multi-allelic and `*` rows, header conformance), and groups them into fixture pattern groups |
| `run_dir` | Reads run directories (Hail contract 1, Hail-free contract 2), checks them against the contract, indexes them, and maps the ClickHouse baseline onto them |
| `run_diff` | The parity harness: a field-by-field diff of two runs by `variantId`, independent of keys |
| `schemas` | Pinned parquet schemas of the run contract |
| `clickhouse` | Read-only baseline export, and the checks K2 relies on (`query_id` guard, tunnel-drop experiment) |
| `refjoin` | The reference-data join (predictions, populations, hgmd, screenRegionType, is_gnomad_gt_5_percent) from the parquet export of the pipeline's reference tables (`hpc/export_reference_data.py`), with DuckDB |
| `refstore` | Row-group reads of the reference export (only row groups holding a wanted position, one read each, footers cached) and `refjoin-compact`, which rewrites the export into sorted ~1 MiB row groups for those reads (`hpc/compact_reference_data.sbatch`) |
| `cache`, `cache_stress` | The lock-free shard cache (phase 3 builds on it), and its multi-node stress test |

Run `seqr-ingest --help` for the commands. `hpc/` holds the SLURM and shell wrappers.
