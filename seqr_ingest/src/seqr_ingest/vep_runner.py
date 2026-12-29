"""Run VEP on sites the way the Hail pipeline's hl.vep does, and keep its JSON.

The command, its environment and the JSON schema all come from the same VEP config file the
Hail pipeline uses (vep-GRCh38.json: `command`, `env`, `vep_json_schema`), so VEP runs with
exactly today's flags, plugins and image. The input is written as Hail writes it:

    ##fileformat=VCFv4.1
    #CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO  FORMAT
    chr1    100  .   A    G    .     .       GT

one VEP process per chunk, the VCF on stdin and JSON lines on stdout. Each JSON record is
matched back to its variant through the `input` line VEP echoes. As with Hail's
tolerate_parse_error, lines that are not JSON are skipped and variants VEP gave nothing for
get no record (missing annotations), but if no variant at all gets a record the run fails.

The chunk size does not change results: VEP annotates each variant on its own. Hail runs a
process per 1000 variants; larger chunks spare VEP's start-up time. Up to `workers` chunks run
at once (one VEP process each, as Hail runs partitions at once); the output is written in input
order whatever order they finish in, so it does not depend on the number of workers.

Raw records are kept (vep.jsonl.gz: {"variantId", "vep"}) so that the transform can be rerun
without VEP. vep_transform turns them into seqr's columns.
"""

from __future__ import annotations

import gzip
import json
import os
import subprocess
from collections import deque
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field

HEADER = '##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n'
# Messages after which VEP carries on with a plugin silently missing: fail instead.
FATAL_STDERR = ('Failed to compile plugin', 'Failed to instantiate plugin')
# Keys that only the production plugins write; their absence across a whole chunk is reported.
PLUGIN_KEYS = {
    'LoF': 'lof',
    'AlphaMissense': 'am_pathogenicity',
    'SpliceRegion': 'spliceregion',
    'UTRAnnotator': 'fiveutr_consequence',
}


MAX_DEFAULT_WORKERS = 16
# Chunks are made smaller to give every worker one, but not below this (VEP start-up time).
MIN_CHUNK = 2_000


class VepRunError(Exception):
    pass


@dataclass
class VepConfig:
    command: list[str]
    env: dict[str, str]
    schema: str

    @classmethod
    def load(cls, path: str) -> VepConfig:
        with open(path) as fh:
            c = json.load(fh)
        return cls(command=list(c['command']), env=dict(c.get('env') or {}), schema=c['vep_json_schema'])


def write_wrapped_config(src: str, wrapper: str, out: str) -> None:
    """The pipeline's VEP config (src) with its command replaced by a wrapper script that runs
    VEP itself (hpc/vep_seqr_ingest.sh: the image, PERL5LIB and the mounts), so env is cleared.
    The JSON schema, which the transform needs, stays the pipeline's. The config is part of
    vep_version, so every way of running the pipeline must write it the same way: this way."""
    with open(src) as fh:
        c = json.load(fh)
    c['command'] = ['bash', os.path.abspath(wrapper)]
    c['env'] = {}
    tmp = f'{out}.{os.getpid()}.tmp'
    with open(tmp, 'w') as fh:
        json.dump(c, fh, indent=1)
    os.replace(tmp, out)


@dataclass
class VepRunSummary:
    variants: int = 0
    with_record: int = 0
    chunks: int = 0
    unparsed_lines: int = 0
    unmatched_records: int = 0
    plugin_key_counts: dict[str, int] = field(default_factory=lambda: dict.fromkeys(PLUGIN_KEYS, 0))
    stderr_tail: list[str] = field(default_factory=list)


def contig_for_vep(chrom: str) -> str:
    """seqr's chrom ('1', 'X', 'M') -> the GRCh38 contig Hail writes for VEP."""
    return f'chr{chrom}'


def input_line(chrom: str, pos: int, ref: str, alt: str) -> str:
    return f'{contig_for_vep(chrom)}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tGT'


def _input_key(line: str) -> tuple[str, str, str, str] | None:
    f = line.split('\t')
    return (f[0], f[1], f[3], f[4]) if len(f) >= 5 else None


def _chunks(sites: Iterable[dict], size: int) -> Iterator[list[dict]]:
    chunk: list[dict] = []
    for s in sites:
        chunk.append(s)
        if len(chunk) >= size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def _plugin_keys_seen(rec: dict) -> set[str]:
    seen = set()
    for c in rec.get('transcript_consequences') or ():
        if isinstance(c, dict):
            seen.update(name for name, key in PLUGIN_KEYS.items() if key in c)
    return seen


def default_workers() -> int:
    """VEP processes to run at once: the CPUs this process may use, at most MAX_DEFAULT_WORKERS
    (each VEP process with its plugins takes ~1-2 GB)."""
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        cpus = os.cpu_count() or 1
    return max(1, min(cpus, MAX_DEFAULT_WORKERS))


def chunk_size_for(n_sites: int | None, chunk_size: int, workers: int) -> int:
    """chunk_size, made smaller (not below MIN_CHUNK) when that gives every worker a chunk."""
    if n_sites is None or workers <= 1:
        return chunk_size
    return max(min(chunk_size, -(-n_sites // workers)), min(chunk_size, MIN_CHUNK))


def _merge(into: VepRunSummary, part: VepRunSummary) -> None:
    into.chunks += part.chunks
    into.unparsed_lines += part.unparsed_lines
    into.unmatched_records += part.unmatched_records
    for k, n in part.plugin_key_counts.items():
        into.plugin_key_counts[k] += n
    into.stderr_tail = part.stderr_tail


def run_chunk(config: VepConfig, chunk: list[dict], summary: VepRunSummary) -> dict[str, dict]:
    """VEP one chunk of sites ({variantId, chrom, pos, ref, alt}); variantId -> raw record."""
    by_key = {}
    lines = []
    for s in chunk:
        line = input_line(s['chrom'], s['pos'], s['ref'], s['alt'])
        by_key[_input_key(line)] = s['variantId']
        lines.append(line)
    proc = subprocess.run(
        config.command,
        input=HEADER + '\n'.join(lines) + '\n',
        capture_output=True,
        text=True,
        env={**os.environ, **config.env},
        check=False,
    )
    stderr = proc.stderr or ''
    summary.stderr_tail = stderr.splitlines()[-20:]
    if proc.returncode != 0:
        raise VepRunError(f'VEP exited {proc.returncode}:\n' + '\n'.join(summary.stderr_tail))
    for msg in FATAL_STDERR:
        if msg in stderr:
            raise VepRunError(f'VEP reported "{msg}"; refusing output with a plugin missing:\n' + stderr[-4000:])
    out: dict[str, dict] = {}
    for raw in proc.stdout.splitlines():
        if not raw.strip():
            continue
        try:
            rec = json.loads(raw)
        except json.JSONDecodeError:
            summary.unparsed_lines += 1
            continue
        if not isinstance(rec, dict):
            summary.unparsed_lines += 1
            continue
        key = _input_key(str(rec.get('input', '')))
        vid = by_key.get(key)
        if vid is None:
            summary.unmatched_records += 1
            continue
        out[vid] = rec
        for name in _plugin_keys_seen(rec):
            summary.plugin_key_counts[name] += 1
    summary.chunks += 1
    return out


def run_vep(
    config: VepConfig,
    sites: Iterable[dict],
    out_path: str,
    chunk_size: int = 20_000,
    workers: int = 1,
    slots=None,
) -> VepRunSummary:
    """VEP every site and write {"variantId", "vep"} JSON lines (gzip) to out_path, running up
    to `workers` VEP processes at once. With a list of sites, chunks are made smaller (see
    chunk_size_for) so that every worker gets one. slots: a semaphore each VEP process holds
    while it runs, to limit VEP processes across several run_vep calls at once."""
    from concurrent.futures import ThreadPoolExecutor
    from contextlib import nullcontext

    summary = VepRunSummary()
    size = chunk_size_for(len(sites) if isinstance(sites, list) else None, chunk_size, workers)
    tmp = out_path + '.tmp'

    def one(chunk: list[dict]) -> tuple[list[dict], dict[str, dict], VepRunSummary]:
        part = VepRunSummary()
        with slots or nullcontext():
            return chunk, run_chunk(config, chunk, part), part

    def write(fh, done) -> None:
        chunk, records, part = done
        _merge(summary, part)
        for s in chunk:
            rec = records.get(s['variantId'])
            summary.variants += 1
            summary.with_record += rec is not None
            fh.write(json.dumps({'variantId': s['variantId'], 'vep': rec}) + '\n')

    try:
        with gzip.open(tmp, 'wt') as fh, ThreadPoolExecutor(max(1, workers)) as pool:
            pending: deque = deque()
            try:
                for chunk in _chunks(sites, size):
                    # At most two chunks per worker in flight; results are written in order.
                    while len(pending) >= 2 * max(1, workers):
                        write(fh, pending.popleft().result())
                    pending.append(pool.submit(one, chunk))
                while pending:
                    write(fh, pending.popleft().result())
            except BaseException:
                for f in pending:
                    f.cancel()
                raise
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    if summary.variants and not summary.with_record:
        os.remove(tmp)
        raise VepRunError(
            f'VEP produced no annotations for any of {summary.variants} variants: check the VEP '
            'config, cache, FASTA and plugins. Last stderr:\n' + '\n'.join(summary.stderr_tail)
        )
    os.replace(tmp, out_path)
    return summary


def read_vep_records(path: str) -> Iterator[tuple[str, dict | None]]:
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            r = json.loads(line)
            yield r['variantId'], r['vep']
