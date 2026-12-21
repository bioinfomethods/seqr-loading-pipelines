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
process per 1000 variants; larger chunks spare VEP's start-up time.

Raw records are kept (vep.jsonl.gz: {"variantId", "vep"}) so that the transform can be rerun
without VEP. vep_transform turns them into seqr's columns.
"""

from __future__ import annotations

import gzip
import json
import os
import subprocess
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
) -> VepRunSummary:
    """VEP every site and write {"variantId", "vep"} JSON lines (gzip) to out_path."""
    summary = VepRunSummary()
    tmp = out_path + '.tmp'
    with gzip.open(tmp, 'wt') as fh:
        for chunk in _chunks(sites, chunk_size):
            records = run_chunk(config, chunk, summary)
            for s in chunk:
                rec = records.get(s['variantId'])
                summary.variants += 1
                summary.with_record += rec is not None
                fh.write(json.dumps({'variantId': s['variantId'], 'vep': rec}) + '\n')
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
