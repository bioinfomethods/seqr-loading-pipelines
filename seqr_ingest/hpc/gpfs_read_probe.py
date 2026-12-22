"""Measure what a small random read costs on GPFS, and how the reference export is laid out.

The reference join's small-batch lookup reads one row group per variant per table, so the
storage design depends on two things this measures on the real filesystem:

  1. filesystem  - type and block size of the export's filesystem
  2. layout      - per dataset: files, row groups, compressed bytes per row (per column),
                   row-group and footer sizes, whether a page index was written
  3. read sizes  - latency of cold random reads of 4K..4M at random offsets in the export's
                   parquet files (interleaved, so drift hits all sizes alike). If 4K costs about
                   what 1M costs, reading a whole ~1MB row group is free compared with a 4K page.
  4. block fill  - a cold 4K read at the start of a block, then 4K reads further into the same
                   block and in the next one. If those are much faster than the cold read, GPFS
                   fetched the whole block (or prefetched) on the first read.
  5. concurrency - wall-clock throughput of random 1M reads from 1, 4, 16 and 64 threads
                   (--only-concurrency runs just this one)

Run on a compute node (not a login node), with any python that has pyarrow, e.g.:

  python gpfs_read_probe.py /misc/bioinf-ops/seqr-clickhouse-ingest/reference-export/GRCh38

Reads are only a few hundred, at random offsets over tens of GB, so they are almost all cold;
running it twice on the same node is still fine (new random offsets each run).
"""

import argparse
import json
import os
import random
import shutil
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow.parquet as pq

SIZES = (4 << 10, 64 << 10, 256 << 10, 1 << 20, 4 << 20)
DEFAULT_DATASETS = ('splice_ai', 'eigen', 'gnomad_genomes', 'topmed', 'dbnsfp', 'gnomad_exomes')


def human(n):
    for unit in ('B', 'K', 'M', 'G', 'T'):
        if abs(n) < 1024 or unit == 'T':
            return f'{n:.0f}{unit}' if unit == 'B' else f'{n:.1f}{unit}'
        n /= 1024
    return None


def ms(seconds):
    return round(seconds * 1000, 3)


def dataset_files(root, name):
    versions = sorted(p for p in (root / name).iterdir() if (p / 'manifest.json').exists())
    if not versions:
        return []
    return sorted(versions[-1].rglob('*.parquet'))


def filesystem(root, sample_file):
    out = {}
    df = shutil.which('df')
    if df:
        r = subprocess.run([df, '-PT', str(root)], capture_output=True, text=True, check=False)
        out['df'] = r.stdout.strip().splitlines()[-1] if r.stdout else r.stderr.strip()
    st = os.statvfs(root)
    out['statvfs_f_bsize'] = st.f_bsize
    out['statvfs_f_frsize'] = st.f_frsize
    if sample_file:
        out['file_st_blksize'] = os.stat(sample_file).st_blksize
    mmlsfs = shutil.which('mmlsfs') or (
        '/usr/lpp/mmfs/bin/mmlsfs' if os.path.exists('/usr/lpp/mmfs/bin/mmlsfs') else None
    )
    if mmlsfs:
        r = subprocess.run([mmlsfs, 'all', '-B', '-f', '-i'], capture_output=True, text=True, check=False)
        out['mmlsfs'] = (r.stdout or r.stderr).strip().splitlines()[:20]
    return out


def layout(name, files):
    rgs, rows, comp, footer, cols = [], 0, 0, [], {}
    page_index = set()
    for f in files:
        md = pq.ParquetFile(f).metadata
        footer.append(md.serialized_size)
        rows += md.num_rows
        for i in range(md.num_row_groups):
            rg = md.row_group(i)
            size = 0
            for c in range(rg.num_columns):
                cc = rg.column(c)
                size += cc.total_compressed_size
                cols[cc.path_in_schema] = cols.get(cc.path_in_schema, 0) + cc.total_compressed_size
                page_index.add(bool(getattr(cc, 'has_offset_index', False)))
            rgs.append((rg.num_rows, size))
            comp += size
    if not rgs:
        return {'dataset': name, 'files': 0}
    rg_bytes = sorted(s for _, s in rgs)
    rg_rows = sorted(n for n, _ in rgs)
    bpr = comp / rows if rows else 0
    return {
        'dataset': name,
        'files': len(files),
        'rows': rows,
        'compressed': human(comp),
        'bytes_per_row': round(bpr, 2),
        'bytes_per_row_by_column': {k: round(v / rows, 2) for k, v in sorted(cols.items(), key=lambda kv: -kv[1])},
        'row_groups': len(rgs),
        'row_group_rows_median': rg_rows[len(rg_rows) // 2],
        'row_group_compressed_median': human(rg_bytes[len(rg_bytes) // 2]),
        'footer_median': human(sorted(footer)[len(footer) // 2]),
        'footer_total': human(sum(footer)),
        'page_index': sorted(page_index),
        'rows_per_1MiB_compressed': int((1 << 20) / bpr) if bpr else None,
    }


class Reader:
    """Random preads over a set of files, each file picked in proportion to its size."""

    def __init__(self, files):
        self.files = [(f, f.stat().st_size) for f in files]
        self.total = sum(s for _, s in self.files)
        self.fds = {}

    def fd(self, f):
        if f not in self.fds:
            self.fds[f] = os.open(f, os.O_RDONLY)
        return self.fds[f]

    def pick(self, length, align):
        while True:
            f, s = random.choices(self.files, weights=[s for _, s in self.files])[0]
            if s >= length + align * 8:
                off = random.randrange(0, s - length - align * 4) // align * align
                return f, off

    def read(self, f, off, length):
        t = time.perf_counter()
        got = len(os.pread(self.fd(f), length, off))
        dt = time.perf_counter() - t
        if got != length:
            raise RuntimeError(f'short read {got} of {length} at {f}:{off}')
        return dt


def summary(times, size=None):
    times = sorted(times)
    med = statistics.median(times)
    out = {'n': len(times), 'median_ms': ms(med), 'p90_ms': ms(times[int(len(times) * 0.9)]), 'max_ms': ms(times[-1])}
    if size:
        out['median_MB_per_s'] = round(size / med / 1e6, 1)
    return out


def read_sizes(reader, n):
    plan = [s for s in SIZES for _ in range(n)]
    random.shuffle(plan)
    times = {s: [] for s in SIZES}
    for size in plan:
        f, off = reader.pick(size, 4096)
        times[size].append(reader.read(f, off, size))
    return {human(s): summary(t, s) for s, t in times.items()}


def block_fill(reader, n, block):
    probes = {
        'cold_4K_at_block_start': 0,
        '4K_at_+64K': 64 << 10,
        '4K_at_block_middle': block // 2,
        '4K_at_block_end': block - 4096,
        '4K_in_next_block': block + block // 2,
        '4K_two_blocks_on': 2 * block + block // 2,
    }
    times = {k: [] for k in probes}
    for _ in range(n):
        f, base = reader.pick(4 * block, block)
        for k, delta in probes.items():
            times[k].append(reader.read(f, base + delta, 4096))
    return {'block': human(block), **{k: summary(v) for k, v in times.items()}}


def concurrency(reader, size, levels, per_thread):
    """Wall-clock throughput of random reads issued from several threads at once."""
    out = {'read_size': human(size)}
    for threads in levels:
        targets = [reader.pick(size, 4096) for _ in range(threads * per_thread)]
        for f, _ in targets:
            reader.fd(f)
        t = time.perf_counter()
        with ThreadPoolExecutor(threads) as pool:
            lat = list(pool.map(lambda ft: reader.read(ft[0], ft[1], size), targets))
        wall = time.perf_counter() - t
        out[f'{threads}_threads'] = {
            'reads': len(targets),
            'reads_per_s': round(len(targets) / wall, 1),
            'MB_per_s': round(len(targets) * size / wall / 1e6, 1),
            'median_latency_ms': ms(statistics.median(lat)),
        }
        print(f'concurrency {threads}: {out[f"{threads}_threads"]}', file=sys.stderr, flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('export_root', type=Path, help='the reference export (.../reference-export/GRCh38)')
    ap.add_argument('--datasets', nargs='+', default=list(DEFAULT_DATASETS))
    ap.add_argument('--reads', type=int, default=60, help='random reads per size (default 60)')
    ap.add_argument('--block', type=int, default=None, help='block size for the block-fill test (default: st_blksize)')
    ap.add_argument('--skip-layout', action='store_true')
    ap.add_argument('--only-concurrency', action='store_true', help='skip layout, read-size and block-fill tests')
    ap.add_argument('--threads', type=int, nargs='+', default=[1, 4, 16, 64], help='concurrency levels')
    ap.add_argument('--concurrent-size', type=int, default=1 << 20, help='read size for the concurrency test')
    args = ap.parse_args(argv)

    files = {d: dataset_files(args.export_root, d) for d in args.datasets}
    every = [f for fs in files.values() for f in fs]
    if not every:
        sys.exit(f'no parquet files under {args.export_root} for {args.datasets}')
    report = {'host': os.uname().nodename, 'filesystem': filesystem(args.export_root, every[0])}
    print(json.dumps(report, indent=2), flush=True)

    if not (args.skip_layout or args.only_concurrency):
        report['layout'] = [layout(d, fs) for d, fs in files.items() if fs]
        print(json.dumps({'layout': report['layout']}, indent=2), flush=True)

    reader = Reader(every)
    print(f'reading: {len(every)} files, {human(reader.total)}', file=sys.stderr, flush=True)
    if not args.only_concurrency:
        tests(args, report, reader)
    report['concurrency'] = concurrency(reader, args.concurrent_size, args.threads, 8)
    print(json.dumps({'concurrency': report['concurrency']}, indent=2), flush=True)


def tests(args, report, reader):
    report['read_sizes'] = read_sizes(reader, args.reads)
    print(json.dumps({'read_sizes': report['read_sizes']}, indent=2), flush=True)
    block = args.block or report['filesystem'].get('file_st_blksize') or (1 << 20)
    report['block_fill'] = block_fill(reader, args.reads, block)
    print(json.dumps({'block_fill': report['block_fill']}, indent=2), flush=True)


if __name__ == '__main__':
    main()
