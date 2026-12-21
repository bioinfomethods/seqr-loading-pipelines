"""Hail's GRCh38 -> GRCh37 liftover for a set of positions, as the pipeline runs it, to check
seqr_ingest.liftover against.

    liftover_hail.py positions CHAIN OUT.tsv.gz [--random N]
        positions at every block edge of CHAIN on chr1-22, X, Y, M (the first and last base of
        each block and the bases either side), plus N random positions (default 200000)
    liftover_hail.py lift CHAIN IN.tsv OUT.tsv.gz
        lift the contig/pos rows of IN.tsv (no header)

The output is a TSV (contig, pos, lifted contig, lifted pos; '' when unmapped) of what
`hl.liftover(locus, 'GRCh37')` returns once the chain is added to GRCh38, as
v03_pipeline/lib/annotations/liftover.py adds it. Needs the pipeline environment (Hail, Java 11).
"""

from __future__ import annotations

import argparse
import gzip
import os
import random
import sys
import tempfile

STANDARD = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM']


def edge_positions(chain: str, n_random: int, seed: int = 38) -> list[tuple[str, int]]:
    sizes: dict[str, int] = {}
    pts: set[tuple[str, int]] = set()
    with gzip.open(chain, 'rt') if chain.endswith('.gz') else open(chain) as fh:
        contig, t = None, 0
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == 'chain':
                contig, t = f[2], int(f[5])
                sizes[contig] = int(f[3])
                continue
            size = int(f[0])
            if contig in STANDARD:
                # 1-based: the block covers t+1 .. t+size
                for p in (t, t + 1, t + 2, t + size - 1, t + size, t + size + 1):
                    if 1 <= p <= sizes[contig]:
                        pts.add((contig, p))
            if len(f) == 3:
                t += size + int(f[1])
    rng = random.Random(seed)
    contigs = [c for c in STANDARD if c in sizes]
    weights = [sizes[c] for c in contigs]
    for c in rng.choices(contigs, weights, k=n_random):
        pts.add((c, rng.randint(1, sizes[c])))
    return sorted(pts, key=lambda x: (STANDARD.index(x[0]), x[1]))


def hail_lift(chain: str, points: list[tuple[str, int]], out: str) -> None:
    import hail as hl

    tmp = tempfile.mkdtemp(prefix='liftover_hail_')
    hl.init(tmp_dir=tmp, log=os.path.join(tmp, 'hail.log'), quiet=True)
    rg38, rg37 = hl.get_reference('GRCh38'), hl.get_reference('GRCh37')
    if not rg38.has_liftover(rg37):
        rg38.add_liftover(chain, rg37)
    inp = os.path.join(tmp, 'in.tsv')
    with open(inp, 'w') as fh:
        fh.write('contig\tpos\n')
        for c, p in points:
            fh.write(f'{c}\t{p}\n')
    ht = hl.import_table(inp, types={'pos': hl.tint32})
    ht = ht.annotate(locus=hl.locus(ht.contig, ht.pos, reference_genome='GRCh38'))
    ht = ht.annotate(rg37=hl.liftover(ht.locus, 'GRCh37'))
    ht = ht.select(
        'contig',
        'pos',
        lifted_contig=hl.or_else(ht.rg37.contig, ''),
        lifted_pos=hl.or_else(hl.str(ht.rg37.position), ''),
    )
    ht.export(out, header=False)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    sub = p.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('positions')
    s.add_argument('chain')
    s.add_argument('out')
    s.add_argument('--random', type=int, default=200_000)
    s = sub.add_parser('lift')
    s.add_argument('chain')
    s.add_argument('input')
    s.add_argument('out')
    a = p.parse_args(argv)
    if a.cmd == 'positions':
        pts = edge_positions(a.chain, a.random)
    else:
        with open(a.input) as fh:
            pts = [(c, int(x)) for c, x in (line.split()[:2] for line in fh if line.strip())]
    print(f'{len(pts)} positions', file=sys.stderr)
    hail_lift(a.chain, pts, a.out)
    return 0


if __name__ == '__main__':
    sys.exit(main())
