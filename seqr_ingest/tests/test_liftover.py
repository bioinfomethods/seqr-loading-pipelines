"""Liftover: parity with Hail's hl.liftover on chain block edges, and with every golden run."""

from __future__ import annotations

import gzip
import os

import pytest

from seqr_ingest import golden, liftover, vcf_split

pq = pytest.importorskip('pyarrow.parquet')

DATA = os.path.join(os.path.dirname(__file__), 'data', 'liftover')
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))


@pytest.fixture(scope='module')
def chain():
    return liftover.Chain()


def _hail_rows(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        for line in fh:
            c, p, lc, lp = line.rstrip('\n').split('\t')
            yield c, int(p), (lc or None), (int(lp) if lp else None)


def test_packaged_chain_is_the_pipelines():
    pipeline = os.path.join(REPO, 'v03_pipeline', 'var', 'liftover', 'grch38_to_grch37.over.chain.gz')
    with open(liftover.DEFAULT_CHAIN, 'rb') as a, open(pipeline, 'rb') as b:
        assert a.read() == b.read()


def test_matches_hail_on_block_edges(chain):
    """Every 15th row of parity/liftover_hail.py's output: the first and last base of each chain
    block on chr1-22, X, Y, M and the bases either side, plus random positions. The full set
    (754k positions, 178k of them through - strand chains) also matched when it was made."""
    by_contig: dict[str, list] = {}
    for row in _hail_rows(os.path.join(DATA, 'hail_grch38_to_grch37.tsv.gz')):
        by_contig.setdefault(row[0], []).append(row)
    n = unmapped = 0
    for contig, rows in by_contig.items():
        lc, lp = chain.lift(contig, [r[1] for r in rows])
        for r, c, p in zip(rows, lc, lp, strict=False):
            assert (c, p) == (r[2], r[3]), r
            n += 1
            unmapped += c is None
    assert n > 50_000 and unmapped > 5_000


def test_overlapping_chains_are_unmapped_as_in_hail():
    """A position inside blocks of two chains is unmapped in Hail (htsjdk); the - strand chain
    maps from the far end of the target contig."""
    c = liftover.Chain(os.path.join(DATA, 'overlap.chain'))
    rows = list(_hail_rows(os.path.join(DATA, 'overlap.hail.tsv')))
    lc, lp = c.lift('chr21', [r[1] for r in rows])
    assert list(zip(lc, lp, strict=False)) == [(r[2], r[3]) for r in rows]
    assert (None, None) in list(zip(lc, lp, strict=False))[4:6]


def test_seqr_fields():
    assert liftover.seqr_fields('1', 5) == ('1', 5)
    assert liftover.seqr_fields('MT', 7) == ('M', 7)
    assert liftover.seqr_fields('chrX', 9) == ('X', 9)
    assert liftover.seqr_fields('GL000199.1', 3) == (None, None)
    assert liftover.seqr_fields(None, None) == (None, None)


def test_lift_sites_keeps_order_and_drops_non_standard(chain):
    # chrM maps to MT (exported as M); a position in a gap is unmapped; unknown contigs too.
    chroms = ['1', 'M', '1', 'X', 'Un']
    pos = [10_001, 100, 1, 1_000_000, 5]
    lc, lp = liftover.lift_sites(chain, chroms, pos)
    assert lc == ['1', 'M', None, 'X', None]
    assert lp[0] == 10_001 and lp[2] is None and lp[4] is None


def test_bad_chain_files_are_liftover_errors(tmp_path):
    p = tmp_path / 'bad.chain'
    p.write_text('chain 1 chr1 100 - 0 10 1 100 + 0 10 1\n10\n')
    with pytest.raises(liftover.LiftoverError, match='Source strand'):
        liftover.Chain(str(p))
    with pytest.raises(liftover.LiftoverError):
        liftover.Chain(str(tmp_path / 'missing.chain.gz'))


@pytest.mark.parametrize('case', [c['name'] for c in golden.cases()])
def test_matches_golden(case, tmp_path):
    """vcf_split -> liftover_file gives the golden run's liftedOverChrom and liftedOverPos."""
    c = next(x for x in golden.cases() if x['name'] == case)
    split_dir = tmp_path / 'split'
    projects = [vcf_split.read_pedigree(g, os.path.join(REPO, ped)) for g, ped in c['projects'].items()]
    vcf_split.split_vcf(os.path.join(REPO, c['vcf']), projects, c['sample_type'], str(split_dir))
    out = tmp_path / 'liftover.parquet'
    n = liftover.liftover_file(str(split_dir / 'sites.parquet'), str(out))
    got = {r['variantId']: (r['liftedOverChrom'], r['liftedOverPos']) for r in pq.read_table(out).to_pylist()}
    gold = golden.golden_liftover(case)
    assert n == len(gold)
    assert got == gold
