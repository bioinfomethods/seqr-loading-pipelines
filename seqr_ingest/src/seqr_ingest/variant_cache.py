"""The variant cache: annotations computed once per variant and version, shared by every run.

Two levels, each a directory of immutable parquet shards (cache.ShardCache) per contig:

  <root>/<genome>/vep/<vep_version>/chrom=<contig>/shards/*.parquet
      variantId, pos, vep (VEP's JSON record as text; null when VEP gave it nothing)
  <root>/<genome>/annotation/<annotation_version>/chrom=<contig>/shards/*.parquet
      variantId, pos and every new_variants / new_transcripts / new_entries column that depends
      only on the variant: liftover, reference data, VEP-derived columns, geneIds,
      is_gnomad_gt_5_percent

The versions (annotation_version.py) make a row a pure function of (variantId, version), so
two runs that compute the same variant write identical rows: readers keep the first. Writers
only ever add shards, so runs publish in parallel without coordination. A single compactor
merges small shards of a contig into one sorted file with ~1 MiB row groups (and records the
merged ones in retired/, deleting them after a grace period). Lookups read only the row groups
holding a wanted position (refstore), so they stay cheap as the cache grows.

A version's directory holds version.json: the description its version was hashed from.

Anything wrong with the cache costs work, never correctness: a row that is not found is a miss
and is computed again.
"""

from __future__ import annotations

import contextlib
import json
import os
import uuid

from seqr_ingest import refstore
from seqr_ingest.annotation_version import GENOME
from seqr_ingest.cache import ShardCache, dedupe

LEVELS = ('vep', 'annotation')
ROW_GROUP_BYTES = refstore.ROW_GROUP_BYTES
MAX_MERGE_BYTES = 256 << 20


class CacheError(Exception):
    """The cache or a stage's input is not as expected."""


def level_schema(level: str):
    import pyarrow as pa

    from seqr_ingest import liftover, refjoin, vep_transform

    base = [pa.field('variantId', pa.string()), pa.field('pos', pa.int32())]
    if level == 'vep':
        return pa.schema([*base, pa.field('vep', pa.string())])
    if level == 'annotation':
        lo = liftover.columns_schema()
        rj = refjoin.columns_schema()
        vt = vep_transform.columns_schema()
        return pa.schema(
            [
                *base,
                *(f for f in lo if f.name != 'variantId'),
                *(f for f in rj if f.name != 'variantId'),
                *(f for f in vt if f.name != 'variantId'),
            ]
        )
    msg = f'unknown cache level {level!r} (one of {LEVELS})'
    raise CacheError(msg)


def contig_pos(variant_ids):
    """(contig ('chr1'), pos) arrays of variantIds ('1-12345-A-G')."""
    import pyarrow as pa
    import pyarrow.compute as pc

    parts = pc.split_pattern(variant_ids, '-', max_splits=2)
    contig = pc.binary_join_element_wise('chr', pc.list_element(parts, 0), '')
    pos = pc.cast(pc.list_element(parts, 1), pa.int32())
    return contig, pos


class VariantCache:
    def __init__(self, root: str, level: str, version: str, genome: str = GENOME, local_tmp: str | None = None):
        self.schema = level_schema(level)
        self.level, self.version, self.genome = level, version, genome
        self.dir = os.path.join(root, genome, level, version)
        self.local_tmp = local_tmp

    def _contig_dir(self, contig: str) -> str:
        return os.path.join(self.dir, f'chrom={contig}')

    def _shards(self, contig: str) -> ShardCache:
        return ShardCache(self._contig_dir(contig), self.local_tmp)

    def contigs(self) -> list[str]:
        if not os.path.isdir(self.dir):
            return []
        return sorted(d[len('chrom=') :] for d in os.listdir(self.dir) if d.startswith('chrom='))

    def live_files(self, contig: str) -> list[str]:
        if not os.path.isdir(os.path.join(self._contig_dir(contig), 'shards')):
            return []
        sc = self._shards(contig)
        return [os.path.join(sc.shards, n) for n in sc.live_shards()]

    # -- description ------------------------------------------------------------------------
    def describe(self, description: dict) -> None:
        """Write version.json once (the description the version was hashed from)."""
        path = os.path.join(self.dir, 'version.json')
        if os.path.exists(path):
            return
        os.makedirs(self.dir, exist_ok=True)
        tmp = f'{path}.{uuid.uuid4().hex}.part'
        with open(tmp, 'w') as fh:
            json.dump({'version': self.version, **description}, fh, indent=1, sort_keys=True)
        os.replace(tmp, path)

    # -- lookup -----------------------------------------------------------------------------
    def lookup(self, variant_ids, threads: int = refstore.IO_THREADS, attempts: int = 3):
        """(rows of the cache for variant_ids, one per variant found, stats)."""
        import numpy as np
        import pyarrow as pa
        import pyarrow.compute as pc

        if isinstance(variant_ids, pa.ChunkedArray):
            variant_ids = variant_ids.combine_chunks()
        ids = pc.unique(pa.array(variant_ids, pa.string()))
        contig, pos = contig_pos(ids)
        sites = pa.table({'contig': contig, 'pos': pos})
        positions = {}
        for c in pc.unique(sites['contig']).to_pylist():
            p = sites.filter(pc.equal(sites['contig'], c))['pos'].to_numpy()
            positions[c] = np.unique(p.astype(np.int64))
        for attempt in range(attempts):
            files = {c: self.live_files(c) for c in positions}
            try:
                tables, stats = refstore.matching_rows_many(
                    {'cache': files}, positions, threads, schemas={'cache': self.schema}
                )
                break
            except FileNotFoundError:
                # a shard listed a moment ago was deleted by the compactor: list again
                if attempt == attempts - 1:
                    raise
        rows = tables['cache'].drop_columns(['chrom'])
        rows = rows.filter(pc.is_in(rows['variantId'], value_set=ids))
        rows = dedupe(rows).select(self.schema.names).cast(self.schema)
        stats = {**stats['cache'], 'timing': stats['_timing'], 'requested': len(ids), 'found': rows.num_rows}
        return rows, stats

    # -- publish ----------------------------------------------------------------------------
    def publish(self, rows) -> list[str]:
        """Add rows (level schema; any order) as one new shard per contig. Returns the shard
        paths. Rows of variants already cached are harmless (readers keep one)."""
        import pyarrow.compute as pc

        rows = self._conform(rows)
        if rows.num_rows == 0:
            return []
        contig, pos = contig_pos(rows['variantId'])
        if not pc.all(pc.equal(pos, rows['pos'])).as_py():
            msg = 'pos does not match the position in variantId'
            raise CacheError(msg)
        out = []
        for c in sorted(pc.unique(contig).to_pylist()):
            part = rows.filter(pc.equal(contig, c)).sort_by([('pos', 'ascending'), ('variantId', 'ascending')])
            sc = self._shards(c)
            out.append(os.path.join(sc.shards, sc.publish(part, _rows_per_group(part, ROW_GROUP_BYTES))))
        return out

    def _conform(self, rows):
        missing = [n for n in self.schema.names if n not in rows.column_names]
        if missing:
            msg = f'{self.level} rows lack columns {missing}'
            raise CacheError(msg)
        return rows.select(self.schema.names).cast(self.schema)

    # -- compaction -------------------------------------------------------------------------
    def compact(
        self,
        min_shards: int = 8,
        max_merge_bytes: int = MAX_MERGE_BYTES,
        grace_s: float = 180.0,
        row_group_bytes: int = ROW_GROUP_BYTES,
    ) -> dict:
        """Per contig: merge the live shards smaller than max_merge_bytes, if there are at least
        min_shards, into one sorted, deduplicated shard with ~row_group_bytes row groups; then
        delete shards retired more than grace_s ago. Must run as a single instance."""
        import pyarrow as pa
        import pyarrow.parquet as pq

        report = {}
        for c in self.contigs():
            sc = self._shards(c)
            small = [n for n in sc.live_shards() if os.path.getsize(os.path.join(sc.shards, n)) < max_merge_bytes]
            merged = None
            if len(small) >= max(2, min_shards):  # merging one shard would only rewrite it
                parts, used = [], []
                for n in small:
                    with contextlib.suppress(FileNotFoundError):
                        parts.append(pq.read_table(os.path.join(sc.shards, n)).select(self.schema.names))
                        used.append(n)
                tbl = dedupe(pa.concat_tables(parts).cast(self.schema))
                tbl = tbl.sort_by([('pos', 'ascending'), ('variantId', 'ascending')])
                merged = sc.publish(tbl, _rows_per_group(tbl, row_group_bytes))
                sc.retire(used, merged)
                report[c] = {'merged': len(used), 'rows': tbl.num_rows, 'into': merged}
            deleted = sc.delete_retired(grace_s)
            if deleted:
                report.setdefault(c, {})['deleted'] = deleted
        return report

    def summary(self) -> dict:
        """Live shards, rows and bytes per contig, from the footers."""
        import pyarrow.parquet as pq

        out = {}
        for c in self.contigs():
            files = self.live_files(c)
            out[c] = {
                'shards': len(files),
                'rows': sum(pq.read_metadata(f).num_rows for f in files),
                'bytes': sum(os.path.getsize(f) for f in files),
            }
        return out


def _rows_per_group(tbl, target_bytes: int) -> int:
    """Rows per row group for about target_bytes compressed, from a sample of tbl."""
    n = tbl.num_rows
    if n <= 1000:
        return max(n, 1)
    sample = tbl.slice(0, min(n, 20_000))
    size = refstore._compressed_size(sample, 'zstd')
    return refstore.rows_per_group(target_bytes, size / sample.num_rows)


# -- stage helpers ------------------------------------------------------------------------------


def vep_rows(paths) -> object:
    """vep_runner's vep.jsonl.gz files -> vep-level rows."""
    import pyarrow as pa

    from seqr_ingest.vep_runner import read_vep_records

    ids, recs = [], []
    for path in [paths] if isinstance(paths, str) else paths:
        for vid, rec in read_vep_records(path):
            ids.append(vid)
            recs.append(None if rec is None else json.dumps(rec, separators=(',', ':')))
    ids = pa.array(ids, pa.string())
    return pa.table({'variantId': ids, 'pos': contig_pos(ids)[1], 'vep': pa.array(recs, pa.string())})


def write_vep_jsonl(rows, path: str) -> int:
    """vep-level rows -> a vep.jsonl.gz as vep_runner writes it (for vep-transform)."""
    import gzip

    n = 0
    with gzip.open(path + '.tmp', 'wt') as fh:
        for vid, rec in zip(rows['variantId'].to_pylist(), rows['vep'].to_pylist(), strict=True):
            fh.write(json.dumps({'variantId': vid, 'vep': None if rec is None else json.loads(rec)}) + '\n')
            n += 1
    os.replace(path + '.tmp', path)
    return n


def annotation_rows(vep_columns, refjoin_columns, liftover_columns):
    """vep-transform, refjoin and liftover outputs for the same variants -> annotation rows.
    Each must hold every variant exactly once."""
    import pyarrow.compute as pc

    tables = {'vep-transform': vep_columns, 'refjoin': refjoin_columns, 'liftover': liftover_columns}
    ids = None
    for name, t in tables.items():
        got = set(t['variantId'].to_pylist())
        if len(got) != t.num_rows:
            msg = f'{name}: some variants appear more than once'
            raise CacheError(msg)
        if ids is None:
            ids = got
        elif got != ids:
            msg = f'{name} and vep-transform cover different variants ({len(got ^ ids)} differ)'
            raise CacheError(msg)
    # Same variants, each once: sorted by variantId the rows line up. (Arrow's hash join does not
    # carry list and struct columns.)
    import pyarrow as pa

    aligned = [t.take(pc.sort_indices(t['variantId'])) for t in tables.values()]
    cols = {}
    for t in aligned:
        for name in t.column_names:
            cols.setdefault(name, t[name])
    out = pa.table(cols)
    out = out.append_column('pos', contig_pos(out['variantId'])[1])
    return out.select(level_schema('annotation').names).cast(level_schema('annotation'))
