"""Reading the reference export by row group, and compacting it into small row groups.

The variant tables are narrow but huge (SpliceAI 12.2 billion rows, Eigen 8.0 billion), and a
batch of variants needs a few rows of each. On MCRI's GPFS (/misc: 4 MiB blocks) a random read
costs ~14 ms plus ~8 ms per MiB, and 16-32 reads in flight give ~500-800 reads/s
(hpc/gpfs_read_probe.py). So a lookup reads whole row groups, each in one read, many at once:

- Which row groups: each parquet footer's per-row-group min/max of `pos`. Footers are read once
  per process (cached), never per lookup.
- One read per row group: the row group's byte range is read with a single pread, and pyarrow
  decodes it from memory (given the cached footer, it reads nothing else).
- Rows are kept where `pos` is one of the batch's positions; the caller joins on the full key.

This reads any export, but the export as written has row groups of 40-115 MB, so a lookup would
read a 40-115 MB row group per variant. compact() rewrites a dataset into row groups of about
1 MiB compressed (zstd), sorted by pos/ref/alt, one file per chromosome, keeping the export's
layout (<dataset>/<version>/chrom=<contig>/*.parquet, manifest.json), so the reader and
refjoin.find_export work on either. A batch touching every row group reads the whole table, at
about the speed of a scan, so the same path serves small and large batches.
"""

from __future__ import annotations

import io
import json
import os
import shutil
import threading
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

IO_THREADS = 32
ROW_GROUP_BYTES = 1 << 20
COMPRESSION = 'zstd'
SORT_KEY = ('pos', 'ref', 'alt')


@dataclass(frozen=True)
class FileIndex:
    path: str
    size: int
    metadata: object  # pyarrow FileMetaData
    starts: object  # numpy int64 per row group: first byte of its column chunks
    ends: object  # ... and one past the last
    pos_min: object  # numpy int64 per row group (int64 min if the footer has no statistics)
    pos_max: object


_FOOTERS: dict[tuple, FileIndex] = {}
_FOOTERS_LOCK = threading.Lock()


def contig_files(path: str) -> dict[str, list[str]]:
    """{contig: [parquet files]} of a variant dataset directory (chrom=<contig>/*.parquet)."""
    out = {}
    for d in sorted(os.listdir(path)):
        if d.startswith('chrom=') and os.path.isdir(os.path.join(path, d)):
            files = sorted(
                os.path.join(path, d, f) for f in os.listdir(os.path.join(path, d)) if f.endswith('.parquet')
            )
            if files:
                out[d[len('chrom=') :]] = files
    return out


def _chunk_range(col) -> tuple[int, int]:
    start = col.data_page_offset
    # Some writers record a dictionary page offset of 0 when there is none.
    if col.has_dictionary_page and col.dictionary_page_offset and col.dictionary_page_offset < start:
        start = col.dictionary_page_offset
    return start, start + col.total_compressed_size


def file_index(path: str) -> FileIndex:
    """The footer of a parquet file, with each row group's byte range and pos range. Cached per
    process, keyed by path, size and mtime."""
    import numpy as np
    import pyarrow.parquet as pq

    st = os.stat(path)
    key = (path, st.st_size, st.st_mtime_ns)
    with _FOOTERS_LOCK:
        hit = _FOOTERS.get(key)
    if hit:
        return hit
    md = pq.read_metadata(path)
    n = md.num_row_groups
    starts, ends = np.zeros(n, np.int64), np.zeros(n, np.int64)
    lo = np.full(n, np.iinfo(np.int64).min, np.int64)
    hi = np.full(n, np.iinfo(np.int64).max, np.int64)
    names = [md.schema.column(i).path for i in range(md.num_columns)]
    pos_col = names.index('pos')
    last = md.num_columns - 1
    for i in range(n):
        rg = md.row_group(i)
        # Writers lay a row group's column chunks out in column order, so its range runs from the
        # first chunk to the end of the last (a read outside it fails loudly: _Window).
        starts[i] = _chunk_range(rg.column(0))[0]
        ends[i] = _chunk_range(rg.column(last))[1]
        stats = rg.column(pos_col).statistics
        if stats is not None and stats.has_min_max:
            lo[i], hi[i] = stats.min, stats.max
    fi = FileIndex(path, st.st_size, md, starts, ends, lo, hi)
    with _FOOTERS_LOCK:
        _FOOTERS[key] = fi
    return fi


def selected_groups(fi: FileIndex, positions) -> list[int]:
    """Row groups of fi whose pos range holds any of positions (sorted, unique numpy int64)."""
    import numpy as np

    first = np.searchsorted(positions, fi.pos_min, 'left')
    past = np.searchsorted(positions, fi.pos_max, 'right')
    return np.nonzero(past > first)[0].tolist()


class _Window(io.RawIOBase):
    """A read-only view of a file of which only [offset, offset + len(data)) was read: pyarrow
    decodes a row group from it, and any read outside the window is an error, not a disk read."""

    def __init__(self, size: int, offset: int, data: bytes):
        self._size, self._offset, self._data, self._pos = size, offset, data, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self._pos

    def seek(self, pos, whence=0):
        self._pos = pos if whence == 0 else (self._pos + pos if whence == 1 else self._size + pos)
        return self._pos

    def readinto(self, b):
        n = min(len(b), self._size - self._pos)
        a = self._pos - self._offset
        if a < 0 or a + n > len(self._data):
            msg = f'read of {n} bytes at {self._pos} is outside the row group read ({self._offset}+{len(self._data)})'
            raise OSError(msg)
        b[:n] = self._data[a : a + n]
        self._pos += n
        return n


_FDS: dict[str, int] = {}


def _fd(path: str) -> int:
    """A read-only descriptor for path, opened once per process (an open is a metadata operation
    on GPFS, not worth repeating per row group)."""
    with _FOOTERS_LOCK:
        fd = _FDS.get(path)
        if fd is None:
            fd = _FDS[path] = os.open(path, os.O_RDONLY)
    return fd


def _pread(path: str, length: int, offset: int) -> bytes:
    data = os.pread(_fd(path), length, offset)
    if len(data) != length:
        msg = f'{path}: short read, {len(data)} of {length} bytes at {offset}'
        raise OSError(msg)
    return data


def read_group(fi: FileIndex, i: int):
    """Row group i of fi, with one read of its byte range."""
    import pyarrow.parquet as pq

    start, end = int(fi.starts[i]), int(fi.ends[i])
    window = _Window(fi.size, start, _pread(fi.path, end - start, start))
    return pq.ParquetFile(window, metadata=fi.metadata).read_row_group(i, use_threads=False)


def _keep_positions(tbl, positions):
    import numpy as np

    pos = tbl.column('pos').to_numpy()
    idx = np.minimum(np.searchsorted(positions, pos), len(positions) - 1)
    return tbl.filter(positions[idx] == pos)


def matching_rows(path: str, positions: dict, threads: int = IO_THREADS, read_stats: dict | None = None):
    """matching_rows_many for one dataset directory."""
    tables, stats = matching_rows_many({'_': dataset_files(path)}, positions, threads)
    if read_stats is not None:
        read_stats.update(stats['_'])
    return tables['_']


def dataset_files(path: str) -> dict[str, list[str]]:
    """contig_files of a variant dataset directory, which must have some."""
    files = contig_files(path)
    if not files:
        msg = f'{path}: no chrom=<contig>/*.parquet files'
        raise FileNotFoundError(msg)
    return files


def matching_rows_many(
    datasets: dict, positions: dict, threads: int = IO_THREADS, schemas: dict | None = None
) -> tuple[dict, dict]:
    """The rows of datasets ({name: {contig: [parquet files]}}, e.g. dataset_files()) at any of
    positions ({contig: sorted unique numpy int64}), each with a chrom column first, as the
    export's hive layout gives it. Footers of all of them are read, then all their row groups,
    through one pool of threads, so the reads of every dataset are in flight together. A dataset
    with no files gives an empty table of schemas[name] (without chrom), or None. Returns
    ({name: table}, {name: files, row_groups, bytes, rows read} plus '_timing')."""
    import time

    import numpy as np
    import pyarrow as pa

    files = datasets
    wanted = [
        (name, c, f)
        for name, cf in files.items()
        for c, fs in cf.items()
        if c in positions and len(positions[c])
        for f in fs
    ]
    t0 = time.perf_counter()
    with ThreadPoolExecutor(max(1, threads)) as pool:
        indexes = list(pool.map(lambda x: (x[0], x[1], file_index(x[2])), wanted))
        t1 = time.perf_counter()
        tasks = [(name, c, fi, i) for name, c, fi in indexes for i in selected_groups(fi, positions[c])]

        def fetch(task):
            name, c, fi, i = task
            t = time.perf_counter()
            tbl = read_group(fi, i)
            return name, c, tbl.num_rows, _keep_positions(tbl, positions[c]), time.perf_counter() - t

        parts = list(pool.map(fetch, tasks))
        t2 = time.perf_counter()
    tables, stats = {}, {}
    for name, cf in files.items():
        first = next((f for fs in cf.values() for f in fs), None)
        if first is not None:
            schema = file_index(first).metadata.schema.to_arrow_schema()
        elif (schemas or {}).get(name) is not None:
            schema = schemas[name]
        else:
            tables[name] = None
            stats[name] = {'files': 0, 'row_groups': 0, 'bytes': 0, 'rows': 0}
            continue
        schema = schema.insert(0, pa.field('chrom', pa.string()))
        mine = [p for p in parts if p[0] == name]
        kept = [
            t.add_column(0, 'chrom', pa.array([c] * t.num_rows, pa.string())).cast(schema)
            for _n, c, _r, t, _s in mine
            if t.num_rows
        ]
        tables[name] = pa.concat_tables(kept) if kept else schema.empty_table()
        my_tasks = [t for t in tasks if t[0] == name]
        stats[name] = {
            'files': sum(1 for x in indexes if x[0] == name),
            'row_groups': len(my_tasks),
            'bytes': int(sum(int(fi.ends[i] - fi.starts[i]) for _n, _c, fi, i in my_tasks)),
            'rows': sum(r for _n, _c, r, _t, _s in mine),
        }
    secs = np.array([p[4] for p in parts]) if parts else np.zeros(1)
    stats['_timing'] = {
        'threads': threads,
        'footers': len(indexes),
        'footers_s': round(t1 - t0, 2),
        'row_groups': len(tasks),
        'row_groups_s': round(t2 - t1, 2),
        'row_groups_per_s': round(len(tasks) / (t2 - t1), 1) if tasks and t2 > t1 else None,
        'row_group_ms_median': round(float(np.median(secs)) * 1000, 1),
        'row_group_ms_p90': round(float(np.quantile(secs, 0.9)) * 1000, 1),
    }
    return tables, stats


# -- compaction ---------------------------------------------------------------------------------


def rows_per_group(row_group_bytes: int, bytes_per_row: float) -> int:
    return max(1, int(row_group_bytes / max(bytes_per_row, 1e-9)))


def _compressed_bytes(files) -> tuple[int, int]:
    """(compressed bytes, rows) of parquet files, from their footers."""
    total = rows = 0
    for f in files:
        fi = file_index(f)
        rows += fi.metadata.num_rows
        total += int((fi.ends - fi.starts).sum())
    return total, rows


def _compressed_size(tbl, compression: str) -> int:
    import pyarrow as pa
    import pyarrow.parquet as pq

    buf = pa.BufferOutputStream()
    pq.write_table(tbl, buf, compression=compression, row_group_size=tbl.num_rows)
    return buf.tell()


def _write_sorted(
    con, files: list[str], out: str, n_rows: int, compression: str, target_bytes: int | None = None
) -> int:
    """Rows of files sorted by SORT_KEY, written to out in row groups of n_rows; with
    target_bytes, n_rows is first recalibrated by compressing the first n_rows in memory.
    Returns the rows per row group used."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    schema = pq.read_schema(files[0])
    file_list = ', '.join("'" + f.replace("'", "''") + "'" for f in files)
    rel = con.sql(
        f'SELECT * FROM read_parquet([{file_list}], hive_partitioning = false) ORDER BY {", ".join(SORT_KEY)}'
    )
    # streamed, not materialised: to_arrow_reader in DuckDB 2.x, fetch_arrow_reader before
    batch_rows = 65536
    batches = rel.to_arrow_reader(batch_rows) if hasattr(rel, 'to_arrow_reader') else rel.fetch_arrow_reader(batch_rows)
    pending: list = []  # tables, each cast to the source schema (DuckDB's batches vary in nullability)
    pending_rows = 0
    tmp = out + '.tmp'
    with pq.ParquetWriter(tmp, schema, compression=compression) as w:
        for batch in batches:
            pending.append(pa.Table.from_batches([batch]).cast(schema))
            pending_rows += batch.num_rows
            if pending_rows >= n_rows and target_bytes:
                tbl = pa.concat_tables(pending)
                n_rows = rows_per_group(target_bytes, _compressed_size(tbl.slice(0, n_rows), compression) / n_rows)
                pending, target_bytes = [tbl], None
            if pending_rows >= n_rows:
                tbl = pa.concat_tables(pending)
                full = (tbl.num_rows // n_rows) * n_rows
                w.write_table(tbl.slice(0, full), row_group_size=n_rows)
                pending, pending_rows = [tbl.slice(full)], tbl.num_rows - full
        if pending_rows:
            w.write_table(pa.concat_tables(pending), row_group_size=n_rows)
    os.replace(tmp, out)
    return n_rows


def compact_dataset(
    src: str,
    dst: str,
    manifest: dict,
    row_group_bytes: int = ROW_GROUP_BYTES,
    row_group_rows: int | None = None,
    compression: str = COMPRESSION,
    con=None,
    log=None,
) -> dict:
    """Rewrite variant dataset src (<dataset>/<version>) as dst: per contig one file sorted by
    pos/ref/alt in row groups of about row_group_bytes compressed (or row_group_rows rows).
    dst is built in dst + '.partial' and renamed when complete; a contig file already finished
    there is kept, so a rerun resumes. Returns what manifest.json's 'compacted' records."""
    partial = dst + '.partial'
    files = contig_files(src)
    src_bytes, src_rows = _compressed_bytes([f for fs in files.values() for f in fs])
    # Start from the source's bytes per row; after each contig use what compaction gave so far.
    bpr = src_bytes / src_rows if src_rows else 1.0
    out_bytes = out_rows = 0
    report = {'contigs': {}}
    for contig, fs in files.items():
        d = os.path.join(partial, f'chrom={contig}')
        out = os.path.join(d, 'part-0.parquet')
        os.makedirs(d, exist_ok=True)
        n = row_group_rows or rows_per_group(row_group_bytes, bpr)
        if not os.path.exists(out):
            if log:
                log(f'{os.path.basename(os.path.dirname(src))} {contig}: sorting {len(fs)} files')
            n = _write_sorted(con, fs, out, n, compression, None if row_group_rows else row_group_bytes)
            if log:
                log(f'{os.path.basename(os.path.dirname(src))} {contig}: written, row groups of {n} rows')
        md = file_index(out).metadata
        n = md.row_group(0).num_rows
        b, r = _compressed_bytes([out])
        in_rows = _compressed_bytes(fs)[1]
        if r != in_rows:
            msg = f'{out}: wrote {r} rows, source has {in_rows}'
            raise RuntimeError(msg)
        out_bytes, out_rows = out_bytes + b, out_rows + r
        bpr = out_bytes / out_rows if out_rows else bpr
        report['contigs'][contig] = {'rows': r, 'row_groups': md.num_row_groups, 'row_group_rows': n}
    if out_rows != src_rows:
        msg = f'{src}: compacted {out_rows} rows, source has {src_rows}'
        raise RuntimeError(msg)
    sizes = sorted(
        int(fi.ends[i] - fi.starts[i])
        for c in report['contigs']
        for fi in [file_index(os.path.join(partial, f'chrom={c}', 'part-0.parquet'))]
        for i in range(fi.metadata.num_row_groups)
    )
    report.update(
        source_files=sum(len(fs) for fs in files.values()),
        source_bytes=src_bytes,
        rows=out_rows,
        bytes=out_bytes,
        row_groups=len(sizes),
        row_group_bytes_median=sizes[len(sizes) // 2] if sizes else 0,
        row_group_bytes_max=sizes[-1] if sizes else 0,
        row_group_bytes_target=None if row_group_rows else row_group_bytes,
        compression=compression,
        sort_key=list(SORT_KEY),
    )
    _write_manifest(partial, manifest, report)
    os.replace(partial, dst)
    return report


def _write_manifest(path: str, manifest: dict, compacted: dict) -> None:
    with open(os.path.join(path, 'manifest.json'), 'w') as fh:
        json.dump({**manifest, 'compacted': compacted}, fh, indent=1)


def compact(
    export_root: str,
    out_root: str,
    datasets: list[str] | None = None,
    row_group_bytes: int = ROW_GROUP_BYTES,
    row_group_rows: int | None = None,
    compression: str = COMPRESSION,
    threads: int | None = None,
    memory_limit: str | None = None,
    temp_dir: str | None = None,
    log=None,
) -> dict:
    """Compact an export (refjoin.find_export's layout) into out_root, dataset by dataset:
    variant datasets are rewritten (compact_dataset), interval datasets copied. A dataset whose
    version is already in out_root (manifest.json) is skipped. datasets defaults to every
    dataset the export has, HGMD included if present."""
    from seqr_ingest import refjoin

    names = datasets or [
        n
        for n in (*refjoin.VARIANT_DATASETS, *refjoin.INTERVAL_DATASETS, *refjoin.PRIVATE_DATASETS)
        if os.path.isdir(os.path.join(export_root, n))
    ]
    results = {}
    con = None
    try:
        for name in names:
            src, manifest = refjoin._locate(export_root, name)
            dst = os.path.join(out_root, name, manifest['version'])
            if os.path.exists(os.path.join(dst, 'manifest.json')):
                results[name] = 'already compacted'
                continue
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if name in refjoin.INTERVAL_DATASETS:
                partial = dst + '.partial'
                shutil.rmtree(partial, ignore_errors=True)
                shutil.copytree(src, partial)
                os.replace(partial, dst)
                results[name] = 'copied'
                continue
            if con is None:
                con = refjoin._connect(threads, memory_limit, temp_dir)
                con.execute('SET preserve_insertion_order = true')
            rep = compact_dataset(src, dst, manifest, row_group_bytes, row_group_rows, compression, con, log)
            results[name] = {k: v for k, v in rep.items() if k != 'contigs'}
    finally:
        if con is not None:
            con.close()
    return results
