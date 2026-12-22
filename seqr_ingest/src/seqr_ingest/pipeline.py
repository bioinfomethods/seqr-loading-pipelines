"""Annotate one VCF into a run directory on one node, contigs in parallel.

This is the whole Hail-free annotation pipeline without a workflow engine: what the Bpipe
pipeline will run as separate stages (one per contig, in parallel), run here on one node. It is
the end-to-end test (tests/test_pipeline.py runs every golden case through it) and a way to
annotate a VCF on one node.

Contigs are independent (their own cache shards and run parts), so up to `contig_workers` of
them run at once, each in its own process, largest first. VEP processes are limited across all
of them together (`vep_workers`), so that while one contig is in its single-threaded stages
(transform, refjoin, liftover, assemble), the others keep VEP busy.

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
    vep_workers: int = 0  # VEP processes at once, across all contigs; 0: vep_runner.default_workers()
    contig_workers: int = 0  # contigs at once (one process each); 0: default_contig_workers()


def default_contig_workers(vep_workers: int) -> int:
    """Enough contigs at once to keep vep_workers busy while some are in their Python stages,
    without holding too many contigs in memory: half the VEP workers, between 1 and 4."""
    return max(1, min(4, vep_workers // 2))


def default_run_vep(settings: Settings, slots=None):
    """run_vep(sites, out_path) with the pipeline's VEP config. slots: a semaphore that every
    VEP process holds while it runs (shared by contigs that run at once)."""
    from seqr_ingest.vep_runner import VepConfig, default_workers, run_vep

    cfg = VepConfig.load(settings.vep_config)
    workers = settings.vep_workers or default_workers()

    def run(sites: list[dict], out_path: str):
        return dataclasses.asdict(
            run_vep(cfg, sites, out_path, chunk_size=settings.vep_chunk_size, workers=workers, slots=slots)
        )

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
    import multiprocessing

    from seqr_ingest.vep_runner import default_workers

    t_start = time.time()
    vep_workers = settings.vep_workers or default_workers()
    contig_workers = settings.contig_workers or default_contig_workers(vep_workers)
    # Contig processes are forked: they inherit everything below, run_vep included.
    mp = multiprocessing.get_context('fork')
    slots = mp.BoundedSemaphore(vep_workers) if contig_workers > 1 else None
    run_vep = run_vep or default_run_vep(settings, slots)
    work = os.path.join(settings.work_dir, run_id)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    report: dict = {'run_id': run_id, 'contigs': {}}

    peds = [vcf_split.read_pedigree(g, p) for g, p in projects.items()]
    split_dir = os.path.join(work, 'split')
    t = time.time()
    summary = dataclasses.asdict(vcf_split.split_vcf(vcf, peds, sample_type, split_dir, workers=vep_workers))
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
    staging = assemble.staging_dir(settings.runs_root, run_id)
    shutil.rmtree(staging, ignore_errors=True)
    os.makedirs(staging)
    global _JOB
    _JOB = _ContigJob(
        settings=settings,
        work=work,
        staging=staging,
        sites_path=sites_path,
        entries_path=entries_path,
        vep_cache=vep_cache,
        ann_cache=ann_cache,
        refseq=vep_transform.load_refseq_map(settings.refseq_map),
        schema_str=_vep_schema(settings.vep_config),
        run_vep=run_vep,
    )
    sizes = _contig_sizes(sites_path)
    contigs = assemble.contigs_of(sites_path)
    log(f'{len(contigs)} contigs, {contig_workers} at once, {vep_workers} VEP processes at most')
    try:
        if contig_workers <= 1:
            for contig in contigs:
                report['contigs'][contig] = _contig(contig)
                log(f'{contig}: {json.dumps(report["contigs"][contig])}')
        else:
            done = _run_parallel(sorted(contigs, key=lambda c: -sizes[c]), contig_workers, mp, log)
            report['contigs'] = {c: done[c] for c in contigs}
    finally:
        _JOB = None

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


@dataclasses.dataclass
class _ContigJob:
    """What every contig needs: set in the parent before contig processes are forked."""

    settings: Settings
    work: str
    staging: str
    sites_path: str
    entries_path: str
    vep_cache: VariantCache
    ann_cache: VariantCache
    refseq: dict | None
    schema_str: str
    run_vep: object


_JOB: _ContigJob | None = None


def _run_parallel(contigs: list[str], workers: int, mp, log) -> dict[str, dict]:
    """Run _contig for each contig in up to `workers` forked processes; on the first failure,
    stop the others (their VEP processes die with them) and raise it."""
    from concurrent.futures import FIRST_EXCEPTION, ProcessPoolExecutor, wait

    done: dict[str, dict] = {}
    pool = ProcessPoolExecutor(max_workers=workers, mp_context=mp)
    futures = {pool.submit(_contig, c): c for c in contigs}
    try:
        pending = set(futures)
        while pending:
            finished, pending = wait(pending, return_when=FIRST_EXCEPTION)
            for f in finished:
                done[futures[f]] = f.result()  # raises the contig's error
                log(f'{futures[f]}: {json.dumps(done[futures[f]])}')
    except BaseException:
        for p in list((pool._processes or {}).values()):
            p.terminate()
        pool.shutdown(wait=True, cancel_futures=True)
        raise
    pool.shutdown()
    return done


def _contig_sizes(sites_path: str) -> dict[str, int]:
    import pyarrow.parquet as pq

    counts = pq.read_table(sites_path, columns=['chrom'])['chrom'].value_counts().to_pylist()
    return {f'chr{c["values"]}': c['counts'] for c in counts}


def _contig(contig: str) -> dict:
    """Annotate and assemble one contig (in this process or a forked one); returns its stats."""
    import pyarrow.parquet as pq

    job = _JOB
    settings, work, staging = job.settings, job.work, job.staging
    sites_path, entries_path = job.sites_path, job.entries_path
    vep_cache, ann_cache, run_vep = job.vep_cache, job.ann_cache, job.run_vep
    refseq, schema_str = job.refseq, job.schema_str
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
    return stats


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
