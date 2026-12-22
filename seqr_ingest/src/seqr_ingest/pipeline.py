"""Annotate one VCF into a run directory, every stage in one process, contig by contig.

This is the whole Hail-free annotation pipeline without a workflow engine: what the Bpipe
pipeline will run as separate stages (one per contig, in parallel), run here in sequence. It is
the end-to-end test (tests/test_pipeline.py runs every golden case through it) and a way to
annotate a VCF on one node.

  split-vcf                                     sites.parquet, entries.parquet
  versions                                      vep_version, annotation_version
  per contig:
    cache lookup (annotation level)             hits + misses
    cache lookup (vep level) for the misses     cached VEP output + sites VEP has not seen
    vep-run on those, publish (vep level)
    vep-transform (cached + new VEP output), refjoin, liftover  -> annotation rows, publish
    assemble the contig                         run parts in runs/.staging/<run_id>
  finish                                        metadata.json, rename, READY
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import time

from seqr_ingest import annotation_version as av
from seqr_ingest import assemble, liftover, refjoin, refstore, vcf_split, vep_transform
from seqr_ingest.variant_cache import VariantCache, annotation_rows, vep_rows, write_vep_jsonl


@dataclasses.dataclass
class Settings:
    runs_root: str
    cache_root: str
    ref_root: str
    vep_config: str
    work_dir: str
    vep_files: list[str] = dataclasses.field(default_factory=list)
    vep_dirs: list[str] = dataclasses.field(default_factory=list)
    refseq_map: str | None = None
    include_hgmd: bool = False
    chain: str = liftover.DEFAULT_CHAIN
    io_threads: int = refstore.IO_THREADS
    vep_chunk_size: int = 20_000
    vep_workers: int = 0  # VEP processes at once; 0: vep_runner.default_workers()


def default_run_vep(settings: Settings):
    """run_vep(sites, out_path) with the pipeline's VEP config."""
    from seqr_ingest.vep_runner import VepConfig, default_workers, run_vep

    cfg = VepConfig.load(settings.vep_config)
    workers = settings.vep_workers or default_workers()

    def run(sites: list[dict], out_path: str):
        return dataclasses.asdict(run_vep(cfg, sites, out_path, chunk_size=settings.vep_chunk_size, workers=workers))

    return run


def annotate_vcf(
    vcf: str,
    projects: dict[str, str],
    sample_type: str,
    run_id: str,
    settings: Settings,
    assay: str = '',
    run_vep=None,
    log=print,
) -> dict:
    """Annotate vcf for projects ({project_guid: pedigree TSV}) into settings.runs_root/run_id.
    run_vep(sites, out_path) runs VEP (default: the config's command). Returns a report."""
    import pyarrow.parquet as pq

    t_start = time.time()
    run_vep = run_vep or default_run_vep(settings)
    work = os.path.join(settings.work_dir, run_id)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    report: dict = {'run_id': run_id, 'contigs': {}}

    peds = [vcf_split.read_pedigree(g, p) for g, p in projects.items()]
    split_dir = os.path.join(work, 'split')
    t = time.time()
    summary = dataclasses.asdict(vcf_split.split_vcf(vcf, peds, sample_type, split_dir))
    sites_path, entries_path = os.path.join(split_dir, 'sites.parquet'), os.path.join(split_dir, 'entries.parquet')
    report['split'] = {
        **{k: summary[k] for k in ('rows_read', 'sites', 'entries', 'dropped')},
        'seconds': round(time.time() - t, 1),
    }
    log(f'split: {summary["sites"]} sites, {summary["entries"]} entries')

    export = refjoin.find_export(settings.ref_root, settings.include_hgmd)
    vep_v, vep_desc = av.vep_version(settings.vep_config, settings.vep_files, settings.vep_dirs)
    ann_v, ann_desc = av.annotation_version(vep_v, export, settings.include_hgmd, settings.refseq_map, settings.chain)
    report['versions'] = {'vep_version': vep_v, 'annotation_version': ann_v}
    vep_cache = VariantCache(settings.cache_root, 'vep', vep_v, local_tmp=work)
    ann_cache = VariantCache(settings.cache_root, 'annotation', ann_v, local_tmp=work)
    vep_cache.describe(vep_desc)
    ann_cache.describe(ann_desc)
    refseq = vep_transform.load_refseq_map(settings.refseq_map)
    schema_str = _vep_schema(settings.vep_config)

    staging = assemble.staging_dir(settings.runs_root, run_id)
    shutil.rmtree(staging, ignore_errors=True)
    os.makedirs(staging)
    for contig in assemble.contigs_of(sites_path):
        t = time.time()
        d = os.path.join(work, contig)
        os.makedirs(d)
        timing: dict[str, float] = {}
        lap = _lap(timing)
        sites, entries = assemble.read_contig(sites_path, entries_path, contig)
        lap('read_split')
        stats = {'sites': sites.num_rows}
        hits, st = ann_cache.lookup(sites['variantId'], threads=settings.io_threads)
        lap('annotation_lookup')
        stats['annotation_hits'] = st['found']
        hits_path = os.path.join(d, 'annotation_hits.parquet')
        pq.write_table(hits, hits_path)
        paths = [hits_path]
        misses = _not_in(sites, hits)
        if misses.num_rows:
            misses_path = os.path.join(d, 'misses.parquet')
            pq.write_table(misses, misses_path)
            vhits, vst = vep_cache.lookup(misses['variantId'], threads=settings.io_threads)
            lap('vep_lookup')
            stats['vep_hits'] = vst['found']
            vep_files = []
            if vhits.num_rows:
                vep_files.append(os.path.join(d, 'vep_hits.jsonl.gz'))
                write_vep_jsonl(vhits, vep_files[-1])
            to_vep = _not_in(misses, vhits)
            stats['vep_run'] = to_vep.num_rows
            if to_vep.num_rows:
                vep_files.append(os.path.join(d, 'vep.jsonl.gz'))
                run_vep(to_vep.select(['variantId', 'chrom', 'pos', 'ref', 'alt']).to_pylist(), vep_files[-1])
                lap('vep')
                vep_cache.publish(vep_rows(vep_files[-1]))
                lap('vep_publish')
            vt = os.path.join(d, 'vep_columns.parquet')
            vep_transform.transform_file(vep_files, schema_str, vt, refseq)
            lap('vep_transform')
            rj = os.path.join(d, 'refjoin.parquet')
            rj_stats = refjoin.refjoin_file(
                misses_path, settings.ref_root, rj, settings.include_hgmd, io_threads=settings.io_threads
            )
            lap('refjoin')
            if any(rj_stats['order_dependent'].values()):
                stats['order_dependent'] = rj_stats['order_dependent']
            lo = os.path.join(d, 'liftover.parquet')
            liftover.liftover_file(misses_path, lo, settings.chain)
            lap('liftover')
            rows = annotation_rows(pq.read_table(vt), pq.read_table(rj), pq.read_table(lo))
            rows_path = os.path.join(d, 'annotation_rows.parquet')
            pq.write_table(rows, rows_path)
            ann_cache.publish(rows)
            lap('annotation_publish')
            paths.append(rows_path)
        stats.update(assemble.assemble_contig(sites, entries, paths, contig, staging))
        lap('assemble')
        stats['seconds'] = round(time.time() - t, 1)
        stats['timing'] = timing
        report['contigs'][contig] = stats
        log(f'{contig}: {json.dumps(stats)}')

    from seqr_ingest import __version__

    metadata = assemble.run_metadata(
        run_id,
        vcf,
        sample_type,
        list(projects),
        summary,
        assay,
        {'version': __version__, 'vep_version': vep_v, 'annotation_version': ann_v},
    )
    report['run_dir'] = assemble.finish_run(staging, settings.runs_root, run_id, sites_path, entries_path, metadata)
    report['seconds'] = round(time.time() - t_start, 1)
    shutil.rmtree(work, ignore_errors=True)
    return report


def _lap(timing: dict[str, float]):
    """lap(name) records the seconds since the previous lap (or since _lap) as timing[name]."""
    last = [time.perf_counter()]

    def lap(name: str) -> None:
        now = time.perf_counter()
        timing[name] = round(now - last[0], 1)
        last[0] = now

    return lap


def _not_in(table, found):
    import pyarrow.compute as pc

    return table.filter(pc.invert(pc.is_in(table['variantId'], value_set=found['variantId'])))


def _vep_schema(config_path: str) -> str:
    from seqr_ingest.vep_runner import VepConfig

    return VepConfig.load(config_path).schema
