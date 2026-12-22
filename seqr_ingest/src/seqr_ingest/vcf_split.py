"""Read an SNV/indel VCF into seqr's sites and family entries, as the Hail pipeline does.

This replaces the genotype half of the Hail pipeline: import_vcf, split_multi_hts, the invalid
site filter, sample remapping and subsetting, and the family entries of new_entries. Annotation
(VEP, reference data, gene IDs) and keys come later and are not touched here.

The behaviour is Hail's, as pinned by the golden runs in tests/golden (see parity/README.md),
with MCRI's production settings (each skippable validation skipped by name, no sex or
relatedness check):

Sites
- Contigs `1`..`22`, `X`, `Y` are renamed `chr1`..; only chr1-22, chrX, chrY and chrM are kept
  (`MT`, alt contigs and positions past the contig end are dropped).
- Rows with no ALT, and bi-allelic rows whose ALT is `*`, are dropped.
- Multi-allelic rows are split into one row per ALT, `*` ALTs dropped, each minimally
  represented (min_rep). Bi-allelic rows are kept as written, not minimally represented.
- An ALT of 500 bp or more is dropped (the REF may be any length).
- Duplicates of the same variant keep only the first: rows split from multi-allelic sites
  before bi-allelic rows, each in file order. Non-ref counts are not consulted.
- A variant is kept if any loaded sample has a called genotype, even if none is non-ref.

Genotypes
- GT: partial calls (`./1`) are missing. Each split row downcodes the call: the split ALT is 1,
  every other allele 0. `gt` is the number of ALT alleles, so a haploid `1` is 1.
- AD, split: `[sum(AD) - AD[i], AD[i]]`, where the sum skips missing values; if `AD[i]` is
  missing, both are. GQ is copied, never recomputed from PL (PL is not read at all).
- dp = min(sum(AD), 32000) and ab = AD[1] / sum(AD) as float32, both only for called genotypes;
  ab is missing when the sum is 0 or AD has one value. gq is 0 for missing calls.
- Only GT, AD and GQ are read. Any other FORMAT field, and all of INFO, is ignored even when
  its values break its header declaration. That is deliberate (Hail fails the whole VCF on
  such a field); the three used fields must be declared Integer (AD, GQ) and match their
  declared count, or the VCF is rejected.

Samples and entries
- VCF sample names are renamed to Individual_ID through the pedigree's VCF_ID column.
- A family with any sample missing from the VCF is not loaded (reported, not an error); if no
  family can be loaded the VCF is rejected.
- A family gets an entry for a variant when any of its members is non-ref there. The entry
  holds every member's call, sorted by sample ID, and the row's FILTER: `PASS` is an empty
  list and `.` is missing.

The VCF must be sorted by contig and position (bcftools norm output is), which lets duplicates
be resolved while streaming.
"""

from __future__ import annotations

import csv
import os
from collections.abc import Iterator
from dataclasses import dataclass, field

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from seqr_ingest import schemas

MAX_ALLELE_LENGTH = 500
MAX_DP = 32000
INT32_MISSING = -(2**31)
INT32_VECTOR_END = -(2**31) + 1

GRCH38_CONTIG_LENGTHS = {
    **dict(
        zip(
            [f'chr{i}' for i in range(1, 23)],
            [
                248956422,
                242193529,
                198295559,
                190214555,
                181538259,
                170805979,
                159345973,
                145138636,
                138394717,
                133797422,
                135086622,
                133275309,
                114364328,
                107043718,
                101991189,
                90338345,
                83257441,
                80373285,
                58617616,
                64444167,
                46709983,
                50818468,
            ],
            strict=True,
        )
    ),
    'chrX': 156040895,
    'chrY': 57227415,
    'chrM': 16569,
}
CONTIG_RECODING = {**{str(i): f'chr{i}' for i in range(1, 23)}, 'X': 'chrX', 'Y': 'chrY'}
CONTIG_NUMBER = {**{f'chr{i}': i for i in range(1, 23)}, 'chrX': 23, 'chrY': 24, 'chrM': 25}

# Contract 2 shapes: no key yet, and no annotation-derived columns (geneIds,
# is_gnomad_gt_5_percent); assemble adds those.
SITES_SCHEMA = pa.schema(
    [
        pa.field('xpos', pa.int64()),
        pa.field('chrom', pa.string()),
        pa.field('pos', pa.int32()),
        pa.field('ref', pa.string()),
        pa.field('alt', pa.string()),
        pa.field('variantId', pa.string()),
        pa.field('rsid', pa.string()),
    ]
)
_ENTRY_TYPES = {f.name: f.type for f in schemas.contract2('new_entries')}
ENTRIES_SCHEMA = pa.schema(
    [
        pa.field(name, _ENTRY_TYPES[name])
        for name in ('variantId', 'project_guid', 'family_guid', 'sample_type', 'xpos', 'filters', 'calls', 'sign')
    ]
)


class VcfSplitError(Exception):
    """The VCF cannot be loaded (Hail would fail on it too)."""


@dataclass(frozen=True)
class Project:
    guid: str
    families: dict[str, list[str]]  # family_guid -> sorted Individual_IDs
    remap: dict[str, str]  # VCF sample name -> Individual_ID


@dataclass
class SplitSummary:
    family_samples: dict[str, list[str]] = field(default_factory=dict)
    missing_samples: dict[str, dict[str, list[str]]] = field(default_factory=dict)  # project -> family -> samples
    failed_families: dict[str, list[str]] = field(default_factory=dict)  # family -> all its samples, sorted
    rows_read: int = 0
    sites: int = 0
    entries: int = 0
    dropped: dict[str, int] = field(default_factory=dict)
    ignored_format_fields: list[str] = field(default_factory=list)


def read_pedigree(project_guid: str, path: str) -> Project:
    """A seqr pedigree TSV (Project_GUID, Family_GUID, Individual_ID, optional VCF_ID)."""
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    families: dict[str, list[str]] = {}
    remap: dict[str, str] = {}
    for r in rows:
        families.setdefault(r['Family_GUID'], []).append(r['Individual_ID'])
        vcf_id = (r.get('VCF_ID') or '').strip()
        if vcf_id:
            if vcf_id in remap:
                raise VcfSplitError(f'{path}: VCF_ID {vcf_id} is given for more than one individual')
            remap[vcf_id] = r['Individual_ID']
    seqr_ids = list(remap.values())
    if len(seqr_ids) != len(set(seqr_ids)):
        raise VcfSplitError(f'{path}: an Individual_ID has more than one VCF_ID')
    return Project(project_guid, {k: sorted(v) for k, v in families.items()}, remap)


def min_rep(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Hail's min_rep: trim the shared suffix, then the shared prefix, keeping one base each."""
    end = 0
    while len(ref) - end > 1 and len(alt) - end > 1 and ref[-1 - end] == alt[-1 - end]:
        end += 1
    if end:
        ref, alt = ref[:-end], alt[:-end]
    start = 0
    while len(ref) - start > 1 and len(alt) - start > 1 and ref[start] == alt[start]:
        start += 1
    return pos + start, ref[start:], alt[start:]


def variant_id(contig: str, pos: int, ref: str, alt: str) -> str:
    return f'{contig.removeprefix("chr")}-{pos}-{ref}-{alt}'


def xpos(contig: str, pos: int) -> int:
    return CONTIG_NUMBER[contig] * 1_000_000_000 + pos


@dataclass
class _Site:
    contig: str
    pos: int
    ref: str
    alt: str
    rsid: str | None
    filters: list[str] | None
    a_index: int
    split: bool
    gts: list  # per VCF sample: tuple of allele indices, or None when not fully called
    ad: list  # per VCF sample: list[int|None] or None
    gq: list  # per VCF sample: int or None
    order: tuple = ()


def _int_rows(arr, n_samples: int) -> list:
    """cyvcf2 int32 FORMAT array -> per sample list of values (None for '.'), or None if missing."""
    if arr is None:
        return [None] * n_samples
    out = []
    for row in arr.tolist():
        vals = [v for v in row if v != INT32_VECTOR_END]
        if not vals or (len(vals) == 1 and vals[0] == INT32_MISSING):
            out.append(None)
        else:
            out.append([None if v == INT32_MISSING else v for v in vals])
    return out


def _check_header(vcf) -> list[str]:
    declared = {}
    for h in vcf.header_iter():
        info = h.info()
        if info.get('HeaderType') == 'FORMAT':
            declared[info['ID']] = (info.get('Type'), info.get('Number'))
    for name in ('GT', 'AD', 'GQ'):
        if name not in declared:
            raise VcfSplitError(f'Your callset is missing a required field: {name}')
    for name, want in (('AD', 'Integer'), ('GQ', 'Integer')):
        if declared[name][0] != want:
            raise VcfSplitError(f'FORMAT/{name} is declared {declared[name][0]}, expected {want}')
    return sorted(set(declared) - {'GT', 'AD', 'GQ'})


def _records(vcf, n: int, summary: SplitSummary) -> Iterator[tuple[int, _Site]]:
    """(row POS, split site) in file order, with invalid sites dropped and a sortedness check.
    vcf: cyvcf2 records; n: the number of samples."""
    seen_contigs: set[str] = set()
    last = (None, 0)
    drop = summary.dropped
    for v in vcf:
        summary.rows_read += 1
        contig = CONTIG_RECODING.get(v.CHROM, v.CHROM)
        pos = v.POS
        if contig != last[0]:
            if contig in seen_contigs:
                raise VcfSplitError(f'VCF is not sorted: {v.CHROM} appears in more than one block')
            seen_contigs.add(contig)
        elif pos < last[1]:
            raise VcfSplitError(f'VCF is not sorted: {v.CHROM}:{pos} after {last[1]}')
        last = (contig, pos)
        length = GRCH38_CONTIG_LENGTHS.get(contig)
        if length is None or pos > length:
            drop['contig'] = drop.get('contig', 0) + 1
            continue
        alts = v.ALT
        if not alts or (len(alts) == 1 and alts[0] == '*'):
            drop['no_alt_or_star'] = drop.get('no_alt_or_star', 0) + 1
            continue
        gts = []
        for g in v.genotypes:
            alleles = g[:-1]
            gts.append(None if not alleles or any(a < 0 for a in alleles) else tuple(alleles))
        ad = _int_rows(v.format('AD'), n)
        gq_raw = _int_rows(v.format('GQ'), n)
        gq = []
        for x in gq_raw:
            if x is not None and len(x) > 1:
                raise VcfSplitError(f'{v.CHROM}:{pos}: FORMAT/GQ has {len(x)} values')
            gq.append(None if x is None else x[0])
        n_alleles = 1 + len(alts)
        for x in ad:
            if x is not None and len(alts) > 1 and len(x) < n_alleles:
                raise VcfSplitError(f'{v.CHROM}:{pos}: FORMAT/AD has {len(x)} values for {n_alleles} alleles')
        rsid = None if v.ID in (None, '.') else v.ID
        filt = v.FILTERS  # ['PASS'] for PASS, [] for '.'
        filters = None if not filt else [] if filt == ['PASS'] else sorted(set(filt))
        split = len(alts) > 1
        for i, alt in enumerate(alts, start=1):
            if alt == '*':
                continue
            p, r, a = min_rep(pos, v.REF, alt) if split else (pos, v.REF, alt)
            if len(a) >= MAX_ALLELE_LENGTH:
                drop['long_alt'] = drop.get('long_alt', 0) + 1
                continue
            yield pos, _Site(contig, p, r, a, rsid, filters, i, split, gts, ad, gq)


def _deduplicated(records: Iterator[tuple[int, _Site]], summary: SplitSummary) -> Iterator[_Site]:
    """Keep the first of each variant: split rows before bi-allelic rows, then file order.

    min_rep only moves a variant forward from its row's POS, and rows are sorted, so once a row
    at POS p is read no later row can produce a variant before p: the waiting variants before p
    are final and are released in position order.
    """
    pending: dict[tuple, _Site] = {}
    contig = None

    def release(before: int | None) -> Iterator[_Site]:
        ready = [k for k, s in pending.items() if before is None or s.pos < before]
        ready.sort(key=lambda k: (pending[k].pos, pending[k].order))
        for k in ready:
            yield pending.pop(k)

    for seq, (row_pos, s) in enumerate(records):
        if s.contig != contig:
            yield from release(None)
            contig = s.contig
        else:
            yield from release(row_pos)
        s.order = (0 if s.split else 1, seq)
        k = (s.pos, s.ref, s.alt)
        held = pending.get(k)
        if held is None:
            pending[k] = s
        else:
            summary.dropped['duplicate'] = summary.dropped.get('duplicate', 0) + 1
            if s.order < held.order:
                pending[k] = s
    yield from release(None)


def _downcode(gt: tuple | None, a_index: int) -> int | None:
    if gt is None:
        return None
    return sum(1 for a in gt if a == a_index)


def _call(sample_id: str, s: _Site, vcf_i: int) -> dict:
    n_alt = _downcode(s.gts[vcf_i], s.a_index)
    called = n_alt is not None
    ad = s.ad[vcf_i]
    if ad is not None and s.split:
        alt_ad = ad[s.a_index]
        if alt_ad is None:
            ad = [None, None]
        else:
            ad = [sum(x for x in ad if x is not None) - alt_ad, alt_ad]
    dp = ab = None
    if called and ad is not None:
        total = sum(x for x in ad if x is not None)
        dp = min(total, MAX_DP)
        if total != 0 and len(ad) > 1 and ad[1] is not None:
            ab = float(np.float32(ad[1] / total))
    gq = s.gq[vcf_i] if called else 0
    return {'sampleId': sample_id, 'gt': n_alt, 'gq': gq, 'ab': ab, 'dp': dp}


def split_vcf(
    vcf_path: str,
    projects: list[Project],
    sample_type: str,
    out_dir: str,
    batch_rows: int = 100_000,
    workers: int = 1,
) -> SplitSummary:
    """Write sites.parquet and entries.parquet for the VCF into out_dir; return what happened.

    With workers > 1 and an index beside the VCF (.tbi or .csi), contigs are read in parallel
    through the index (one process per contig; the contigs seqr does not load, all in one), and
    the parts are joined in the index's contig order: the same files as reading it in one pass.
    """
    from cyvcf2 import VCF  # imported here so the rest of seqr_ingest works without it

    vcf = VCF(vcf_path, gts012=False, lazy=True)
    summary = SplitSummary(ignored_format_fields=_check_header(vcf))
    plan, loaded_cols = _plan(vcf, projects, summary)
    os.makedirs(out_dir, exist_ok=True)
    sites_path, entries_path = os.path.join(out_dir, 'sites.parquet'), os.path.join(out_dir, 'entries.parquet')
    job = (vcf_path, plan, loaded_cols, sample_type, batch_rows)
    if workers > 1 and _has_index(vcf_path):
        counts = _split_parallel(job, vcf.seqnames, workers, out_dir, sites_path, entries_path)
    else:
        counts = _write_split(vcf, job, sites_path, entries_path)
    summary.rows_read, summary.sites, summary.entries = counts.rows_read, counts.sites, counts.entries
    summary.dropped = counts.dropped
    return summary


def _has_index(vcf_path: str) -> bool:
    return any(os.path.exists(vcf_path + ext) for ext in ('.tbi', '.csi'))


def _plan(vcf, projects: list[Project], summary: SplitSummary) -> tuple[list, list[int]]:
    """Per project (guid, {family: [(Individual_ID, VCF column)]}) for the loadable families,
    and the VCF columns loaded; families with samples missing are recorded in summary."""
    vcf_index = {name: i for i, name in enumerate(vcf.samples)}
    plan = []
    for p in projects:
        seqr_to_vcf = {}
        for name, i in vcf_index.items():
            seqr_to_vcf.setdefault(p.remap.get(name, name), i)
        loadable = {}
        for fam, members in sorted(p.families.items()):
            missing = [m for m in members if m not in seqr_to_vcf]
            if missing:
                summary.missing_samples.setdefault(p.guid, {})[fam] = missing
                summary.failed_families[fam] = sorted(members)
                continue
            loadable[fam] = [(m, seqr_to_vcf[m]) for m in members]
            summary.family_samples[fam] = sorted(members)  # as Hail's metadata.json lists them
        plan.append((p.guid, loadable))
    if not any(loadable for _, loadable in plan):
        raise VcfSplitError(
            f'All families failed validation checks: samples missing from the VCF {summary.missing_samples}'
        )
    return plan, sorted({i for _, fams in plan for ms in fams.values() for _, i in ms})


def _split_parallel(job, seqnames: list[str], workers: int, out_dir: str, sites_path: str, entries_path: str):
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor

    # One task per contig seqr loads, with every index name that is renamed to it ('1' and
    # 'chr1'), in index order, so that the one-pass checks (sortedness, duplicates) still apply;
    # one task for the rest (all dropped, but counted).
    by_contig: dict[str, list[str]] = {}
    rest = []
    for n in seqnames:
        c = CONTIG_RECODING.get(n, n)
        (by_contig.setdefault(c, []) if c in GRCH38_CONTIG_LENGTHS else rest).append(n)
    tasks = list(by_contig.values()) + ([rest] if rest else [])
    parts = os.path.join(out_dir, 'parts')
    os.makedirs(parts, exist_ok=True)
    paths = [
        (os.path.join(parts, f'{i}.sites.parquet'), os.path.join(parts, f'{i}.entries.parquet'))
        for i in range(len(tasks))
    ]
    # Longest contigs first, so that the last to finish is short.
    order = sorted(
        range(len(tasks)), key=lambda i: -GRCH38_CONTIG_LENGTHS.get(CONTIG_RECODING.get(tasks[i][0], tasks[i][0]), 0)
    )
    with ProcessPoolExecutor(min(workers, len(tasks)), mp_context=multiprocessing.get_context('fork')) as pool:
        futures = {i: pool.submit(_split_regions, job, tasks[i], *paths[i]) for i in order}
        results = [futures[i].result() for i in range(len(tasks))]
    total = SplitSummary()
    for r in results:
        total.rows_read += r.rows_read
        total.sites += r.sites
        total.entries += r.entries
        for k, n in r.dropped.items():
            total.dropped[k] = total.dropped.get(k, 0) + n
    _concat([p[0] for p in paths], sites_path, SITES_SCHEMA)
    _concat([p[1] for p in paths], entries_path, ENTRIES_SCHEMA)
    for p in paths:
        for f in p:
            os.remove(f)
    os.rmdir(parts)
    return total


def _split_regions(job, names: list[str], sites_path: str, entries_path: str) -> SplitSummary:
    """_write_split over the records of the named contigs, read through the index."""
    import itertools
    import warnings

    from cyvcf2 import VCF

    vcf = VCF(job[0], gts012=False, lazy=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')  # 'no intervals found' for a contig the index lists without records
        records = itertools.chain.from_iterable(vcf('{' + n + '}') for n in names)
        return _write_split(records, job, sites_path, entries_path, n_samples=len(vcf.samples))


def _concat(parts: list[str], out: str, schema: pa.Schema) -> None:
    with pq.ParquetWriter(out, schema) as w:
        for p in parts:
            f = pq.ParquetFile(p)
            for i in range(f.num_row_groups):
                w.write_table(f.read_row_group(i))


def _write_split(records, job, sites_path: str, entries_path: str, n_samples: int | None = None) -> SplitSummary:
    """Split the VCF records (a cyvcf2 VCF, or an iterator of its records) into the two files;
    returns the counts (rows_read, sites, entries, dropped)."""
    _, plan, loaded_cols, sample_type, batch_rows = job
    counts = SplitSummary()
    sites_w = pq.ParquetWriter(sites_path, SITES_SCHEMA)
    entries_w = pq.ParquetWriter(entries_path, ENTRIES_SCHEMA)
    sites_buf: list[dict] = []
    entries_buf: list[dict] = []

    def flush(force: bool = False):
        if sites_buf and (force or len(sites_buf) >= batch_rows):
            sites_w.write_table(pa.Table.from_pylist(sites_buf, SITES_SCHEMA))
            sites_buf.clear()
        if entries_buf and (force or len(entries_buf) >= batch_rows):
            entries_w.write_table(pa.Table.from_pylist(entries_buf, ENTRIES_SCHEMA))
            entries_buf.clear()

    n = n_samples if n_samples is not None else len(records.samples)
    try:
        for s in _deduplicated(_records(records, n, counts), counts):
            if not any(s.gts[i] is not None for i in loaded_cols):
                counts.dropped['no_called_sample'] = counts.dropped.get('no_called_sample', 0) + 1
                continue
            vid = variant_id(s.contig, s.pos, s.ref, s.alt)
            xp = xpos(s.contig, s.pos)
            sites_buf.append(
                {
                    'xpos': xp,
                    'chrom': s.contig.removeprefix('chr'),
                    'pos': s.pos,
                    'ref': s.ref,
                    'alt': s.alt,
                    'variantId': vid,
                    'rsid': s.rsid,
                }
            )
            counts.sites += 1
            for guid, families in plan:
                for fam, members in families.items():
                    calls = [_call(m, s, i) for m, i in members]
                    if not any(c['gt'] for c in calls):
                        continue
                    entries_buf.append(
                        {
                            'variantId': vid,
                            'project_guid': guid,
                            'family_guid': fam,
                            'sample_type': sample_type,
                            'xpos': xp,
                            'filters': s.filters,
                            'calls': calls,
                            'sign': 1,
                        }
                    )
                    counts.entries += 1
            flush()
        flush(force=True)
    finally:
        sites_w.close()
        entries_w.close()
    return counts
