"""Lock-free annotation cache: a directory of immutable parquet shards.

Protocol (see the implementation plan, "Cache store" and "Scratch and NFS"):

- A writer builds a shard on local scratch, copies it to <root>/tmp/ on the shared filesystem,
  fsyncs it, then renames it into <root>/shards/. The rename is atomic within one filesystem,
  so readers see a whole shard or nothing.
- Rows are a pure function of (variantId, annotation_version), so two writers that compute the
  same variant write identical rows. Readers deduplicate by variantId.
- One compactor (single instance, enforced outside this module) merges small shards into a
  larger one, records the merged shards in <root>/retired/, and deletes retired shards only
  after a grace period longer than the longest read. It never merges a shard that is already
  retired, which prevents double deletion.
- Readers retry when a listed shard vanishes (compacted) or the NFS handle goes stale.
"""

from __future__ import annotations

import contextlib
import errno
import json
import os
import shutil
import socket
import tempfile
import time
import uuid

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ID_COLUMN = 'variantId'
RETRYABLE_ERRNOS = {errno.ENOENT, errno.ESTALE}


def _fsync_dir(path: str) -> None:
    try:
        fd = os.open(path, os.O_RDONLY)
    except OSError:
        return
    try:
        os.fsync(fd)
    except OSError:
        pass
    finally:
        os.close(fd)


def _is_retryable(e: BaseException) -> bool:
    if isinstance(e, FileNotFoundError):
        return True
    if isinstance(e, OSError) and e.errno in RETRYABLE_ERRNOS:
        return True
    # pyarrow wraps OS errors in ArrowInvalid / OSError with a message only
    msg = str(e)
    return 'No such file' in msg or 'Stale file handle' in msg or 'ESTALE' in msg


class ShardCache:
    def __init__(self, root: str, local_tmp: str | None = None):
        self.root = root
        self.shards = os.path.join(root, 'shards')
        self.tmp = os.path.join(root, 'tmp')
        self.retired = os.path.join(root, 'retired')
        self.local_tmp = local_tmp or tempfile.gettempdir()
        os.makedirs(self.local_tmp, exist_ok=True)
        for d in (self.shards, self.tmp, self.retired):
            os.makedirs(d, exist_ok=True)
        self.stats = {'publish': 0, 'read_retries': 0, 'vanished': 0, 'stale': 0, 'relists': 0}

    # ------------------------------------------------------------------ write
    def publish(self, table: pa.Table, row_group_size: int | None = None) -> str:
        """Publish one shard. Returns its file name."""
        name = f'{time.time_ns()}-{socket.gethostname()}-{os.getpid()}-{uuid.uuid4().hex[:8]}.parquet'
        local = os.path.join(self.local_tmp, f'.{name}')
        pq.write_table(table, local, compression='zstd', row_group_size=row_group_size)
        staged = os.path.join(self.tmp, name + '.part')
        try:
            shutil.copyfile(local, staged)
            fd = os.open(staged, os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
            os.rename(staged, os.path.join(self.shards, name))
            _fsync_dir(self.shards)
        finally:
            for p in (local, staged):
                with contextlib.suppress(FileNotFoundError):
                    os.unlink(p)
        self.stats['publish'] += 1
        return name

    # ------------------------------------------------------------------ read
    def list_shards(self) -> list[str]:
        with os.scandir(self.shards) as it:
            return sorted(e.name for e in it if e.name.endswith('.parquet') and not e.name.startswith('.'))

    def _read_one(self, name: str, columns=None) -> pa.Table | None:
        """None if the shard vanished (compacted away)."""
        path = os.path.join(self.shards, name)
        for attempt in range(4):
            try:
                return pq.read_table(path, columns=columns)
            except Exception as e:
                if not _is_retryable(e):
                    raise
                if 'Stale' in str(e) or getattr(e, 'errno', None) == errno.ESTALE:
                    self.stats['stale'] += 1
                if not os.path.exists(path):
                    self.stats['vanished'] += 1
                    return None
                self.stats['read_retries'] += 1
                time.sleep(0.05 * (2 ** attempt))
        return None

    def read_all(self, columns=None, max_passes: int = 20) -> pa.Table:
        """Every row in the cache, deduplicated by variantId.

        If a shard vanishes between listing and reading, it was merged into a newer shard:
        list again and read the shards not yet read, until a pass completes cleanly.
        """
        done: set[str] = set()
        parts: list[pa.Table] = []
        for _ in range(max_passes):
            names = [n for n in self.list_shards() if n not in done]
            vanished = False
            for n in names:
                tbl = self._read_one(n, columns)
                if tbl is None:
                    vanished = True
                    continue
                parts.append(tbl)
                done.add(n)
            if not vanished:
                break
            self.stats['relists'] += 1
        if not parts:
            return None
        return dedupe(pa.concat_tables(parts, promote_options='default'))

    # ------------------------------------------------------------------ compact
    def retired_names(self) -> set[str]:
        names: set[str] = set()
        with os.scandir(self.retired) as it:
            for e in it:
                if e.name.endswith(('.json', '.done')):
                    with open(e.path) as fh:
                        names.update(json.load(fh)['shards'])
        return names

    def live_shards(self) -> list[str]:
        """Shards not merged into another: what a reader should read. The retired records are read
        before the listing: a record is written only after its merged shard is in shards/, so
        whatever the listing shows, no row is lost (at worst a retired shard is read too, and its
        rows are duplicates)."""
        retired = self.retired_names()
        return [n for n in self.list_shards() if n not in retired]

    def retire(self, names: list[str], merged_into: str) -> None:
        """Record that names were merged into merged_into (already published)."""
        record = {'time': time.time(), 'merged_into': merged_into, 'shards': names}
        rec_path = os.path.join(self.retired, f'{uuid.uuid4().hex}.json')
        with open(rec_path + '.part', 'w') as fh:
            json.dump(record, fh)
        os.rename(rec_path + '.part', rec_path)

    def delete_retired(self, grace_s: float) -> int:
        """Delete shards retired more than grace_s ago. Returns how many were deleted."""
        deleted = 0
        now = time.time()
        with os.scandir(self.retired) as it:
            records = [e.path for e in it if e.name.endswith('.json')]
        for rec_path in records:
            with open(rec_path) as fh:
                rec = json.load(fh)
            if now - rec['time'] < grace_s:
                continue
            for n in rec['shards']:
                try:
                    os.unlink(os.path.join(self.shards, n))
                    deleted += 1
                except FileNotFoundError:
                    pass
            os.rename(rec_path, rec_path[:-5] + '.done')
        return deleted

    def compact(self, min_shards: int = 8, max_shards: int = 200, grace_s: float = 60.0) -> dict:
        """Merge small shards, then delete shards retired more than grace_s ago."""
        result = {'merged': 0, 'deleted': 0}
        retired = self.retired_names()
        candidates = [n for n in self.list_shards() if n not in retired][:max_shards]
        if len(candidates) >= min_shards:
            parts = []
            used = []
            for n in candidates:
                tbl = self._read_one(n)
                if tbl is not None:
                    parts.append(tbl)
                    used.append(n)
            if parts:
                merged = dedupe(pa.concat_tables(parts, promote_options='default'))
                merged = merged.sort_by(ID_COLUMN)
                new_name = self.publish(merged)
                record = {'time': time.time(), 'merged_into': new_name, 'shards': used}
                rec_path = os.path.join(self.retired, f'{uuid.uuid4().hex}.json')
                with open(rec_path + '.part', 'w') as fh:
                    json.dump(record, fh)
                os.rename(rec_path + '.part', rec_path)
                result['merged'] = len(used)
        # deletion pass
        now = time.time()
        with os.scandir(self.retired) as it:
            records = [e.path for e in it if e.name.endswith('.json')]
        for rec_path in records:
            with open(rec_path) as fh:
                rec = json.load(fh)
            if now - rec['time'] < grace_s:
                continue
            for n in rec['shards']:
                try:
                    os.unlink(os.path.join(self.shards, n))
                    result['deleted'] += 1
                except FileNotFoundError:
                    pass
            os.rename(rec_path, rec_path[:-5] + '.done')
        return result


def dedupe(tbl: pa.Table) -> pa.Table:
    """Keep the first row per variantId. Duplicate rows are identical by construction."""
    if tbl.num_rows == 0:
        return tbl
    idx = pa.array(range(tbl.num_rows), pa.int64())
    tbl = tbl.append_column('__row', idx)
    first = tbl.group_by(ID_COLUMN, use_threads=False).aggregate([('__row', 'min')])
    keep = pc.sort_indices(first['__row_min'])
    rows = pc.take(first['__row_min'], keep)
    return tbl.take(rows).drop_columns(['__row'])
