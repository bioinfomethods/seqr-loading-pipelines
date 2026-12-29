"""Annotate one VCF into a run directory: three stages, run on one node or as separate jobs.

  prepare (once)       split the VCF (contigs in parallel through its index); name the cache
                       versions; write <work>/run.json, which fixes the run's settings and
                       versions for every later stage
  annotate_contig      per contig, on any node (it reads only <work> and the shared cache):
    cache lookup (annotation level)             hits + misses
    cache lookup (vep level) for the misses     cached VEP output + sites VEP has not seen
    vep-run on those, publish (vep level)
    vep-transform (cached + new VEP output), refjoin, liftover  -> annotation rows, publish
    assemble the contig                         run parts in runs/.staging/<run_id>
                                                stats in <work>/contigs/<contig>.json
  finish (once)        every contig done? metadata.json, rename into runs/<run_id>, READY

The Bpipe pipeline runs them as SLURM jobs (seqr-ingest prepare / annotate-contig / finish), so
<work> must be on a filesystem every node sees; each contig job's intermediate files go to its
own node-local --tmp. annotate_vcf runs all three on this node (tests/test_pipeline.py runs every
golden case through it): contigs are independent (their own cache shards and run parts), so up
to `contig_workers` of them run at once, each in its own process, largest first, with VEP
processes limited across all of them together (`vep_workers`), so that while one contig is in
its single-threaded stages (transform, refjoin, liftover, assemble), the others keep VEP busy.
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


STATE_FILE = 'run.json'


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
    """Annotate vcf for projects ({project_guid: pedigree TSV}) into settings.runs_root/run_id,
    on this node: prepare, the contigs (in parallel), finish. run_vep(sites, out_path) runs VEP
    (default: the config's command). Returns a report."""
    import multiprocessing

    from seqr_ingest.vep_runner import default_workers

    t_start = time.time()
    vep_workers = settings.vep_workers or default_workers()
    contig_workers = settings.contig_workers or default_contig_workers(vep_workers)
    work = os.path.join(settings.work_dir, run_id)
    state = prepare(vcf, projects, sample_type, run_id, settings, work, assay, log, split_workers=vep_workers)
    # Contig processes are forked: they inherit _JOB, run_vep included.
    mp = multiprocessing.get_context('fork')
    slots = mp.BoundedSemaphore(vep_workers) if contig_workers > 1 else None
    global _JOB
    _JOB = _job(state, run_vep or default_run_vep(settings, slots), tmp=work)
    contigs = list(state['contigs'])
    log(f'{len(contigs)} contigs, {contig_workers} at once, {vep_workers} VEP processes at most')
    try:
        if contig_workers <= 1:
            for contig in contigs:
                log(f'{contig}: {json.dumps(_contig_recorded(contig))}')
        else:
            _run_parallel(sorted(contigs, key=lambda c: -state['contigs'][c]), contig_workers, mp, log)
    finally:
        _JOB = None
    report = finish(work)
    report['seconds'] = round(time.time() - t_start, 1)
    return report


def prepare(
    vcf: str,
    projects: dict[str, str],
    sample_type: str,
    run_id: str,
    settings: Settings,
    work: str,
    assay: str = '',
    log=print,
    split_workers: int = 1,
) -> dict:
    """First stage: split the VCF into work/split, name the cache versions, and write
    work/run.json, which fixes the run's settings and versions for the contig stages and finish
    (wherever they run: work must be on a filesystem they all see). Returns that state."""
    t = time.time()
    work = os.path.abspath(work)
    settings = _absolute_paths(settings)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    peds = [vcf_split.read_pedigree(g, p) for g, p in projects.items()]
    split_dir = os.path.join(work, 'split')
    summary = dataclasses.asdict(vcf_split.split_vcf(vcf, peds, sample_type, split_dir, workers=split_workers))
    sites_path, entries_path = os.path.join(split_dir, 'sites.parquet'), os.path.join(split_dir, 'entries.parquet')
    log(f'split: {summary["sites"]} sites, {summary["entries"]} entries')

    export = refjoin.find_export(settings.ref_root, settings.include_hgmd)
    vep_v, vep_desc = av.vep_version(settings.vep_config, settings.vep_files, settings.vep_dirs)
    ann_v, ann_desc = av.annotation_version(vep_v, export, settings.include_hgmd, settings.refseq_map, settings.chain)
    VariantCache(settings.cache_root, 'vep', vep_v).describe(vep_desc)
    VariantCache(settings.cache_root, 'annotation', ann_v).describe(ann_desc)
    staging = assemble.staging_dir(settings.runs_root, run_id)
    shutil.rmtree(staging, ignore_errors=True)
    os.makedirs(staging)
    sizes = _contig_sizes(sites_path)
    state = {
        'run_id': run_id,
        'vcf': vcf,
        'projects': projects,
        'sample_type': sample_type,
        'assay': assay,
        'settings': dataclasses.asdict(settings),
        'versions': {'vep_version': vep_v, 'annotation_version': ann_v},
        'split_summary': summary,
        'split': {
            **{k: summary[k] for k in ('rows_read', 'sites', 'entries', 'dropped')},
            'seconds': round(time.time() - t, 1),
        },
        'contigs': {c: sizes[c] for c in assemble.contigs_of(sites_path)},  # genome order: sites
        'work': work,
        'staging': staging,
        'sites': sites_path,
        'entries': entries_path,
    }
    _write_json_atomic(os.path.join(work, STATE_FILE), state)
    return state


def work_dir(path: str) -> str:
    """A run's work directory, given it or its run.json."""
    return os.path.dirname(path) if os.path.basename(path) == STATE_FILE else path


def load_state(work: str) -> dict:
    work = work_dir(work)
    with open(os.path.join(work, STATE_FILE)) as fh:
        state = json.load(fh)
    state['work'] = os.path.abspath(work)  # wherever it is seen from now
    return state


def _absolute_paths(settings: Settings) -> Settings:
    """Settings with every path absolute: later stages may start in other directories."""
    s = dataclasses.replace(settings)
    for f in ('runs_root', 'cache_root', 'ref_root', 'vep_config', 'work_dir', 'refseq_map', 'chain'):
        if getattr(s, f):
            setattr(s, f, os.path.abspath(getattr(s, f)))
    s.vep_files = [os.path.abspath(p) for p in s.vep_files]
    s.vep_dirs = [os.path.abspath(p) for p in s.vep_dirs]
    return s


def annotate_contig(work: str, contig: str, tmp: str | None = None, vep_workers: int = 0, run_vep=None) -> dict:
    """One contig of a prepared run (on any node): annotate and assemble it into the run's
    staging directory, and record its stats in work/contigs/<contig>.json. A contig the VCF
    has no sites on is recorded as {"sites": 0}. tmp: node-local scratch (default: under work)."""
    state = load_state(work)
    settings = Settings(**state['settings'])
    if vep_workers:
        settings.vep_workers = vep_workers
    global _JOB
    tmp = os.path.join(tmp or state['work'], state['run_id'])
    _JOB = _job(state, run_vep or default_run_vep(settings), tmp=tmp)
    try:
        return _contig_recorded(contig)
    finally:
        _JOB = None


def finish(work: str, keep_state: bool = False) -> dict:
    """Last stage: check every contig is done, write metadata.json and publish the run
    (runs/<run_id>, READY). Removes work, or with keep_state only its split (keeping run.json
    and the contig stats a workflow engine tracks as outputs). Returns the run's report."""
    from seqr_ingest import __version__

    state = load_state(work)
    work = state['work']
    contigs = {}
    missing = []
    for c in state['contigs']:
        path = _contig_stats_path(work, c)
        if os.path.exists(path):
            with open(path) as fh:
                contigs[c] = json.load(fh)
        else:
            missing.append(c)
    if missing:
        msg = f'run {state["run_id"]}: contigs not annotated yet: {", ".join(missing)}'
        raise assemble.AssembleError(msg)
    settings = Settings(**state['settings'])
    metadata = assemble.run_metadata(
        state['run_id'],
        state['vcf'],
        state['sample_type'],
        list(state['projects']),
        state['split_summary'],
        state['assay'],
        {'version': __version__, **state['versions']},
    )
    run_dir = assemble.finish_run(
        state['staging'], settings.runs_root, state['run_id'], state['sites'], state['entries'], metadata
    )
    shutil.rmtree(os.path.join(work, 'split') if keep_state else work, ignore_errors=True)
    return {
        'run_id': state['run_id'],
        'contigs': contigs,
        'split': state['split'],
        'versions': state['versions'],
        'run_dir': run_dir,
    }


@dataclasses.dataclass
class _ContigJob:
    """What every contig needs, from the run's state: set before contig processes are forked."""

    settings: Settings
    work: str
    tmp: str
    staging: str
    sites_path: str
    entries_path: str
    vep_cache: VariantCache
    ann_cache: VariantCache
    refseq: dict | None
    schema_str: str
    run_vep: object
    contigs: dict


_JOB: _ContigJob | None = None


def _job(state: dict, run_vep, tmp: str) -> _ContigJob:
    settings = Settings(**state['settings'])
    v = state['versions']
    return _ContigJob(
        settings=settings,
        work=state['work'],
        tmp=tmp,
        staging=state['staging'],
        sites_path=state['sites'],
        entries_path=state['entries'],
        vep_cache=VariantCache(settings.cache_root, 'vep', v['vep_version'], local_tmp=tmp),
        ann_cache=VariantCache(settings.cache_root, 'annotation', v['annotation_version'], local_tmp=tmp),
        refseq=vep_transform.load_refseq_map(settings.refseq_map),
        schema_str=_vep_schema(settings.vep_config),
        run_vep=run_vep,
        contigs=state['contigs'],
    )


def _contig_stats_path(work: str, contig: str) -> str:
    return os.path.join(work, 'contigs', f'{contig}.json')


def _contig_recorded(contig: str) -> dict:
    """_contig, then its stats written to work/contigs/<contig>.json (what finish checks for)."""
    stats = _contig(contig) if contig in _JOB.contigs else {'sites': 0}
    _write_json_atomic(_contig_stats_path(_JOB.work, contig), stats)
    return stats


def _write_json_atomic(path: str, obj) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = f'{path}.{os.getpid()}.tmp'
    with open(tmp, 'w') as fh:
        json.dump(obj, fh, indent=1)
    os.replace(tmp, path)


def _run_parallel(contigs: list[str], workers: int, mp, log) -> dict[str, dict]:
    """Run _contig for each contig in up to `workers` forked processes; on the first failure,
    stop the others (their VEP processes die with them) and raise it."""
    from concurrent.futures import ProcessPoolExecutor, as_completed

    done: dict[str, dict] = {}
    pool = ProcessPoolExecutor(max_workers=workers, mp_context=mp)
    futures = {pool.submit(_contig_recorded, c): c for c in contigs}
    try:
        for f in as_completed(futures):  # each contig is logged as it finishes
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
    settings, staging = job.settings, job.staging
    sites_path, entries_path = job.sites_path, job.entries_path
    vep_cache, ann_cache, run_vep = job.vep_cache, job.ann_cache, job.run_vep
    refseq, schema_str = job.refseq, job.schema_str
    t = time.time()
    d = os.path.join(job.tmp, contig)
    shutil.rmtree(d, ignore_errors=True)  # a rerun of the contig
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
    shutil.rmtree(d, ignore_errors=True)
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
