"""GRCh38 -> GRCh37 liftover of variant positions: the new_variants columns liftedOverChrom and
liftedOverPos, as the Hail pipeline computes them.

The Hail pipeline lifts each variant's locus with `hl.liftover(locus, 'GRCh37')` over
v03_pipeline/var/liftover/grch38_to_grch37.over.chain.gz (htsjdk's LiftOver underneath), then
exports (tasks/exports/fields.py):

    liftedOverChrom = the GRCh37 contig without 'chr', MT as M, or null unless it is a
                      standard contig (1-22, X, Y, M); unmapped loci are null
    liftedOverPos   = the GRCh37 position, null whenever liftedOverChrom is

Only the position is lifted: ref and alt are not checked against GRCh37.

The chain lookup is pyliftover's. On top of it, `Chain.lift` keeps htsjdk's rule that a position
inside blocks of more than one chain is unmapped (pyliftover returns every hit), and converts
between 1-based positions and pyliftover's 0-based ones. tests/test_liftover.py checks the result
against Hail on chain block edges, a made-up chain with overlapping chains, and every golden
(parity/liftover_hail.py makes the expected values).
"""

from __future__ import annotations

import os

from pyliftover import LiftOver

# Hail's ReferenceGenome.GRCh37.standard_contigs, with MT as M (exports/fields.py).
STANDARD_CONTIGS = frozenset([*(str(i) for i in range(1, 23)), 'X', 'Y', 'M'])

# A copy of v03_pipeline/var/liftover/grch38_to_grch37.over.chain.gz, shipped with the package.
DEFAULT_CHAIN = os.path.join(os.path.dirname(__file__), 'data', 'grch38_to_grch37.over.chain.gz')


class LiftoverError(Exception):
    """The chain file cannot be read."""


class Chain:
    """A UCSC chain file, for point lookups."""

    def __init__(self, path: str = DEFAULT_CHAIN):
        self.path = os.path.abspath(path)
        try:
            # A single file argument: pyliftover reads that file and never downloads one.
            self._lo = LiftOver(self.path)
        except Exception as e:  # pyliftover raises bare Exception for format errors
            raise LiftoverError(f'{path}: {e}') from e

    def lift(self, contig: str, positions) -> tuple[list[str | None], list[int | None]]:
        """Lift 1-based positions on a source contig ('chr1'). Returns (contigs, positions), None
        where a position is unmapped: in no block, or in blocks of more than one chain."""
        out_c: list[str | None] = []
        out_p: list[int | None] = []
        convert = self._lo.convert_coordinate
        for p in positions:
            hits = convert(contig, int(p) - 1)
            if hits and len(hits) == 1:
                out_c.append(hits[0][0])
                out_p.append(hits[0][1] + 1)
            else:
                out_c.append(None)
                out_p.append(None)
        return out_c, out_p


def seqr_fields(target_contig: str | None, target_pos: int | None) -> tuple[str | None, int | None]:
    """(liftedOverChrom, liftedOverPos) from a GRCh37 locus, as exports/fields.py makes them."""
    if target_contig is None:
        return None, None
    c = target_contig.removeprefix('chr').replace('MT', 'M')
    if c not in STANDARD_CONTIGS:
        return None, None
    return c, target_pos


def lift_sites(chain: Chain, chroms, positions) -> tuple[list[str | None], list[int | None]]:
    """liftedOverChrom and liftedOverPos for sites given as seqr chroms ('1', 'X', 'M') and
    GRCh38 positions, in input order."""
    out_c: list[str | None] = []
    out_p: list[int | None] = []
    for chrom, pos in zip(chroms, positions, strict=True):
        tc, tp = chain.lift(f'chr{chrom}', [pos])
        c, p = seqr_fields(tc[0], tp[0])
        out_c.append(c)
        out_p.append(p)
    return out_c, out_p


def columns_schema():
    import pyarrow as pa

    from seqr_ingest.schemas import LEGACY

    nv = LEGACY['new_variants']
    return pa.schema([pa.field('variantId', pa.string()), nv.field('liftedOverChrom'), nv.field('liftedOverPos')])


def liftover_file(sites_path: str, out_path: str, chain_path: str = DEFAULT_CHAIN, batch_rows: int = 500_000) -> int:
    """vcf_split's sites.parquet -> a parquet of variantId, liftedOverChrom, liftedOverPos.
    Returns the number of rows."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    chain = Chain(chain_path)
    schema = columns_schema()
    n = 0
    with pq.ParquetWriter(out_path, schema) as w:
        for batch in pq.ParquetFile(sites_path).iter_batches(
            batch_size=batch_rows, columns=['variantId', 'chrom', 'pos']
        ):
            d = batch.to_pydict()
            lc, lp = lift_sites(chain, d['chrom'], d['pos'])
            w.write_table(
                pa.Table.from_pydict({'variantId': d['variantId'], 'liftedOverChrom': lc, 'liftedOverPos': lp}, schema)
            )
            n += batch.num_rows
    return n
