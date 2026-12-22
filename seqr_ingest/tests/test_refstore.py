"""refstore: row-group reads of the reference export (one read per row group, only the row groups
holding a wanted position) and compaction (every row kept, sorted, small row groups)."""

from __future__ import annotations

import json
import os

import pytest

from seqr_ingest import refjoin, refstore

np = pytest.importorskip('numpy')
pa = pytest.importorskip('pyarrow')
pq = pytest.importorskip('pyarrow.parquet')

DATA = os.path.join(os.path.dirname(__file__), 'data', 'refjoin')


def _dataset(tmp_path, groups):
    """A variant dataset directory: chrom=chr1/part-0.parquet with one row group per list in groups
    (each a list of positions; ref A, alt G, score = pos / 10)."""
    d = tmp_path / 'ds' / '1.0' / 'chrom=chr1'
    d.mkdir(parents=True)
    schema = pa.schema([('pos', pa.int32()), ('ref', pa.string()), ('alt', pa.string()), ('score', pa.float32())])
    with pq.ParquetWriter(d / 'part-0.parquet', schema) as w:
        for g in groups:
            w.write_table(
                pa.table({'pos': g, 'ref': ['A'] * len(g), 'alt': ['G'] * len(g), 'score': [p / 10 for p in g]}, schema)
            )
    return str(tmp_path / 'ds' / '1.0')


def _positions(**by_contig):
    return {c: np.unique(np.asarray(p, np.int64)) for c, p in by_contig.items()}


def test_one_read_per_selected_row_group(tmp_path, monkeypatch):
    path = _dataset(tmp_path, [[10, 11], [20, 21], [30], [40, 41, 42], [50]])
    reads = []
    real = refstore._pread
    monkeypatch.setattr(refstore, '_pread', lambda p, n, o: reads.append((n, o)) or real(p, n, o))
    st = {}
    rows = refstore.matching_rows(path, _positions(chr1=[21, 41, 42, 45, 99], chr2=[10]), threads=4, read_stats=st)
    assert sorted(rows.column('pos').to_pylist()) == [21, 41, 42]
    assert rows.column('chrom').to_pylist() == ['chr1'] * 3
    assert rows.schema.names == ['chrom', 'pos', 'ref', 'alt', 'score']
    assert len(reads) == 2  # row groups 1 and 3, nothing else (footers come from the cache / read_metadata)
    fi = refstore.file_index(os.path.join(path, 'chrom=chr1', 'part-0.parquet'))
    assert sorted(o for _n, o in reads) == [fi.starts[1], fi.starts[3]]
    assert st == {'files': 1, 'row_groups': 2, 'bytes': sum(n for n, _o in reads), 'rows': 5}


def test_no_matching_positions_gives_an_empty_table(tmp_path):
    path = _dataset(tmp_path, [[10, 11]])
    rows = refstore.matching_rows(path, _positions(chr1=[12], chr2=[10]))
    assert rows.num_rows == 0 and rows.schema.names == ['chrom', 'pos', 'ref', 'alt', 'score']
    assert refstore.matching_rows(path, {}).num_rows == 0


def test_reads_outside_the_row_group_fail():
    w = refstore._Window(100, 10, b'x' * 20)
    w.seek(12)
    assert w.read(5) == b'xxxxx'
    w.seek(0)
    with pytest.raises(OSError, match='outside the row group read'):
        w.read(4)


def _rows(path):
    """Every row of a variant dataset directory, chrom included, as sorted JSON (exact floats)."""
    tbl = pa.concat_tables(
        pq.read_table(f).append_column('chrom', pa.array([c] * pq.read_metadata(f).num_rows, pa.string()))
        for c, fs in refstore.contig_files(path).items()
        for f in fs
    )
    return sorted(json.dumps(r, sort_keys=True, default=str) for r in tbl.to_pylist())  # NaN == NaN here


@pytest.mark.parametrize('fixture', ['test_tables', 'synthetic'])
def test_compact_keeps_every_row_sorted(fixture, tmp_path):
    src = os.path.join(DATA, fixture)
    out = str(tmp_path / 'c')
    result = refstore.compact(src, out, row_group_rows=2)
    for name in (*refjoin.VARIANT_DATASETS, *refjoin.PRIVATE_DATASETS):
        s_path, s_manifest = refjoin._locate(src, name)
        c_path, c_manifest = refjoin._locate(out, name)
        assert _rows(c_path) == _rows(s_path), name
        assert c_manifest['compacted']['rows'] == result[name]['rows'] == len(_rows(s_path))
        assert {k: v for k, v in c_manifest.items() if k != 'compacted'} == s_manifest
        for contig, files in refstore.contig_files(c_path).items():
            assert [os.path.basename(f) for f in files] == ['part-0.parquet']
            t = pq.read_table(files[0])
            keys = list(zip(*(t.column(k).to_pylist() for k in refstore.SORT_KEY), strict=True))
            assert keys == sorted(keys), (name, contig)
            assert {pq.read_metadata(files[0]).row_group(i).num_rows for i in range(t.num_rows // 2)} <= {2}
    for name in refjoin.INTERVAL_DATASETS:
        assert result[name] == 'copied'
        assert sorted(os.listdir(refjoin._locate(out, name)[0])) == sorted(os.listdir(refjoin._locate(src, name)[0]))
    # a rerun skips what is done
    assert set(refstore.compact(src, out).values()) == {'already compacted'}
    assert not [p for p, _d, _f in os.walk(out) if p.endswith('.partial')]


def test_row_group_size_by_bytes(tmp_path):
    """Row groups come out near the byte target (rows calibrated on the first chunk)."""
    path = _dataset(tmp_path, [list(range(1000, 21000))])
    out = str(tmp_path / 'out')
    manifest = {'dataset': 'ds', 'kind': 'variant', 'version': '1.0'}
    con = refjoin._connect(1, None, None)
    rep = refstore.compact_dataset(path, out, manifest, row_group_bytes=8192, con=con)
    con.close()
    assert rep['rows'] == 20000 and rep['row_groups'] > 5
    assert 0.7 * 8192 < rep['row_group_bytes_median'] < 1.3 * 8192
    with open(os.path.join(out, 'manifest.json')) as fh:
        assert json.load(fh)['compacted']['row_groups'] == rep['row_groups']
    assert refstore.matching_rows(out, _positions(chr1=[1234])).column('score').to_pylist() == [pytest.approx(123.4)]
