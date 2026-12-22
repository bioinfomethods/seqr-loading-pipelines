"""VEP JSON -> seqr's VEP-derived columns, as the Hail pipeline makes them.

A port of the pipeline's hl.vep JSON import, v03_pipeline/lib/annotations/vep.py and
snv_indel.py (sorted transcript, motif and regulatory consequences), and the export steps that
reshape them for the parquet files (tasks/exports/misc.py). Pinned by the vep_synth golden,
which runs the real hl.vep against a fixture (parity/fake_vep.py).

For one variant it gives:
- sortedTranscriptConsequences, sortedMotifFeatureConsequences,
  sortedRegulatoryFeatureConsequences: the new_variants columns
- transcripts: the new_transcripts column
- geneIds: the new_entries column

Hail behaviours kept on purpose (each checked against Hail 0.2.136):
- JSON values are coerced to the config's vep_json_schema as Hail's JSON import does: an
  integer field takes a JSON integer (wrapping to 32 bits) or a quoted integer, and a quoted
  non-integer fails the run; a float field takes only a JSON float (so an AlphaMissense score
  printed as `1` is lost); a string field takes a string or a JSON integer; anything else is
  missing. Unknown keys are dropped.
- An unknown consequence term, biotype, LoF filter or 5'UTR consequence fails the run (Hail's
  dictionary lookup does), as does a missing biotype or most_severe_consequence where it is
  needed. The enums must be extended first.
- Only UTRAnnotator annotation "1" is kept, and a 5'UTR annotation without it fails the run.
"""

from __future__ import annotations

import os
import re

import numpy as np

from seqr_ingest import vep_enums as E

INT32_RE = re.compile(r'[+-]?[0-9]+')
OMIT_TERMS = {'upstream_gene_variant', 'downstream_gene_variant'}
EXTENDED_INTRONIC = 'extended_intronic_splice_region_variant'
UTR_INT_FIELDS = (
    'AltStopDistanceToCDS',
    'CapDistanceToStart',
    'DistanceToCDS',
    'DistanceToStop',
    'StartDistanceToCDS',
    'newSTOPDistanceToCDS',
    'alt_type_length',
    'ref_StartDistanceToCDS',
    'ref_type_length',
)

TERM_ID = {t: i for i, t in enumerate(E.TRANSCRIPT_CONSEQUENCE_TERMS)}
BIOTYPE_ID = {t: i for i, t in enumerate(E.BIOTYPES)}
MOTIF_TERM_ID = {t: i for i, t in enumerate(E.MOTIF_CONSEQUENCE_TERMS)}
REG_TERM_ID = {t: i for i, t in enumerate(E.REGULATORY_CONSEQUENCE_TERMS)}
REG_BIOTYPE_ID = {t: i for i, t in enumerate(E.REGULATORY_BIOTYPES)}
FIVEUTR_ID = {t: i for i, t in enumerate(E.FIVEUTR_CONSEQUENCES)}
LOF_FILTER_ID = {t: i for i, t in enumerate(E.LOF_FILTERS)}


# The pipeline's GENCODE v44 Ensembl transcript -> RefSeq map, shipped with the package.
DEFAULT_REFSEQ_MAP = os.path.join(os.path.dirname(__file__), 'data', 'gencode_v44_ensembl_to_refseq.tsv.gz')


def load_refseq_map(path: str | None) -> dict:
    """A TSV (optionally gzipped) of Ensembl transcript ID -> RefSeq ID; {} for None."""
    if not path:
        return {}
    import gzip

    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        return dict(line.rstrip('\n').split('\t')[:2] for line in fh if line.strip())


class VepTransformError(Exception):
    """A record Hail would fail the whole run on."""


# --- Hail types and JSON coercion ----------------------------------------------------------------


def parse_hail_type(s: str):
    """A Hail type string (as in vep_json_schema) -> nested tuples.

    ('struct', [(name, type), ...]) | ('array', t) | ('dict', key_t, value_t) | 'String' | ...
    """
    pos = 0

    def ident() -> str:
        nonlocal pos
        m = re.compile(r'[A-Za-z0-9_]+').match(s, pos)
        if not m:
            raise ValueError(f'bad Hail type at {pos}: {s[pos : pos + 20]!r}')
        pos = m.end()
        return m.group()

    def expect(c: str) -> None:
        nonlocal pos
        if s[pos] != c:
            raise ValueError(f'expected {c!r} at {pos}: {s[pos : pos + 20]!r}')
        pos += 1

    def typ():
        nonlocal pos
        name = ident()
        if name == 'Struct':
            expect('{')
            fields = []
            while s[pos] != '}':
                fname = ident()
                expect(':')
                fields.append((fname, typ()))
                if s[pos] == ',':
                    pos += 1
            expect('}')
            return ('struct', fields)
        if name == 'Array':
            expect('[')
            t = typ()
            expect(']')
            return ('array', t)
        if name == 'Dict':
            expect('[')
            k = typ()
            expect(',')
            v = typ()
            expect(']')
            return ('dict', k, v)
        return name

    out = typ()
    if pos != len(s):
        raise ValueError(f'trailing text in Hail type at {pos}')
    return out


def _java_parse_int(s: str, bits: int) -> int:
    if not INT32_RE.fullmatch(s):
        raise VepTransformError(f'NumberFormatException: For input string: "{s}"')
    v = int(s)
    if not -(2 ** (bits - 1)) <= v < 2 ** (bits - 1):
        raise VepTransformError(f'NumberFormatException: For input string: "{s}"')
    return v


def _wrap(v: int, bits: int) -> int:
    v &= (1 << bits) - 1
    return v - (1 << bits) if v >= 1 << (bits - 1) else v


def coerce(v, t):
    """A parsed JSON value -> the value Hail's JSON import gives for Hail type t."""
    if v is None:
        return None
    if isinstance(t, tuple):
        kind = t[0]
        if kind == 'struct':
            return {name: coerce(v.get(name), ft) for name, ft in t[1]} if isinstance(v, dict) else None
        if kind == 'array':
            return [coerce(x, t[1]) for x in v] if isinstance(v, list) else None
        if kind == 'dict':
            return {str(k): coerce(x, t[2]) for k, x in v.items()} if isinstance(v, dict) else None
    if isinstance(v, bool):
        return v if t == 'Boolean' else None
    if t == 'String':
        if isinstance(v, str):
            return v
        return str(v) if isinstance(v, int) else None
    if t in ('Int32', 'Int64'):
        bits = 32 if t == 'Int32' else 64
        if isinstance(v, int):
            return _wrap(v, bits)
        if isinstance(v, str):
            return _java_parse_int(v, bits)
        return None
    if t == 'Float32':
        if not isinstance(v, float):
            return None
        with np.errstate(over='ignore'):  # out of float32 range is inf, as in Hail
            return float(np.float32(v))
    if t == 'Float64':
        return v if isinstance(v, float) else None
    return None


def parse_int32(s: str | None) -> int | None:
    """hl.parse_int32: the integer, or missing when the string is not one."""
    if s is None or not INT32_RE.fullmatch(s):
        return None
    v = int(s)
    return v if -(2**31) <= v < 2**31 else None


def _lookup(table: dict, key, what: str):
    if key is None or key not in table:
        raise VepTransformError(f'{what} {key!r} is not in the pipeline enums (Hail fails the run on it)')
    return table[key]


def _java_split(s: str, pattern: str) -> list[str]:
    # Java's String.split drops trailing empty strings.
    parts = re.split(pattern, s)
    while len(parts) > 1 and parts[-1] == '':
        parts.pop()
    return parts


# --- the transform ---------------------------------------------------------------------------------


def _index_total(s: str | None):
    if s is None:
        return None
    parts = [parse_int32(p) for p in s.split('/')]
    if len(parts) < 2:
        raise VepTransformError(f'exon/intron {s!r} has no total (Hail fails on the index)')
    return {'index': parts[0], 'total': parts[1]}


def _fiveutr_annotation(d: dict | None) -> dict | None:
    if d is None:
        return None
    if '1' not in d:
        raise VepTransformError(f'5\'UTR annotation without key "1": {sorted(d)}')
    a = d['1']
    if a is None:
        return None
    out = dict(a)
    for f in UTR_INT_FIELDS:
        out[f] = parse_int32(a.get(f))
    ev = a.get('Evidence')
    out['Evidence'] = (ev == 'True') if ev in ('True', 'False') else None
    return out


def _transcript(c: dict, refseq_map: dict) -> dict | None:
    """One transcript consequence after the pipeline's select, or None if it is filtered out."""
    terms = c.get('consequence_terms')
    if terms is None:
        return None
    kept = [t for t in terms if t not in OMIT_TERMS]
    ids = [_lookup(TERM_ID, t, 'consequence term') for t in kept]
    biotype_id = _lookup(BIOTYPE_ID, c.get('biotype'), 'biotype')
    if not ids:
        return None
    lof, lof_filter, lof_flags = c.get('lof'), c.get('lof_filter'), c.get('lof_flags')
    lof_filters = None
    if lof == 'LC' and lof_filter is not None:
        lof_filters = [E.LOF_FILTERS[_lookup(LOF_FILTER_ID, f, 'LoF filter')] for f in _java_split(lof_filter, '&|,')]
    fiveutr = c.get('fiveutr_consequence')
    if fiveutr is not None:
        _lookup(FIVEUTR_ID, fiveutr, "5'UTR consequence")
    splice = c.get('spliceregion')
    return {
        'ids': ids,
        'biotype_id': biotype_id,
        'aminoAcids': c.get('amino_acids'),
        'canonical': c.get('canonical'),
        'codons': c.get('codons'),
        'geneId': c.get('gene_id'),
        'hgvsc': c.get('hgvsc'),
        'hgvsp': c.get('hgvsp'),
        'transcriptId': c.get('transcript_id'),
        'maneSelect': c.get('mane_select'),
        'manePlusClinical': c.get('mane_plus_clinical'),
        'biotype': E.BIOTYPES[biotype_id],
        'consequenceTerms': kept,
        'exon': _index_total(c.get('exon')),
        'intron': _index_total(c.get('intron')),
        'refseqTranscriptId': refseq_map.get(c.get('transcript_id')) if c.get('transcript_id') is not None else None,
        'alphamissense': {'pathogenicity': c.get('am_pathogenicity')},
        'loftee': {
            'isLofNagnag': None if lof_flags is None else lof_flags == 'NAGNAG_SITE',
            'lofFilters': lof_filters,
        },
        'spliceregion': {EXTENDED_INTRONIC: splice is not None and EXTENDED_INTRONIC in splice},
        'utrannotator': {
            'existingInframeOorfs': c.get('existing_inframe_oorfs'),
            'existingOutofframeOorfs': c.get('existing_outofframe_oorfs'),
            'existingUorfs': c.get('existing_uorfs'),
            'fiveutrConsequence': fiveutr,
            'fiveutrAnnotation': _fiveutr_annotation(c.get('fiveutr_annotation')),
        },
    }


def _rank(t: dict, most_severe_id: int | None) -> int:
    coding = t['biotype_id'] == BIOTYPE_ID['protein_coding']
    most_severe = most_severe_id in t['ids']
    canonical = (t['canonical'] or 0) == 1
    base = 1 if coding else 5
    return base + (0 if most_severe else 2) + (0 if canonical else 1)


def _features(items, term_ids: dict, what: str, src_id: str, id_field: str, biotype_ids: dict | None = None):
    if items is None:
        return None
    out = []
    for f in items:
        if f is None or f.get('consequence_terms') is None:
            continue
        terms = f['consequence_terms']
        ids = [_lookup(term_ids, t, what) for t in terms]
        if not ids:
            continue
        row = {id_field: f.get(src_id)}
        if biotype_ids is not None:
            row['biotype'] = E.REGULATORY_BIOTYPES[_lookup(biotype_ids, f.get('biotype'), 'regulatory biotype')]
        row['consequenceTerms'] = list(terms)
        out.append((min(ids), row))
    out.sort(key=lambda x: x[0])
    return [row for _, row in out]


def transform(vep: dict | None, refseq_map: dict | None = None) -> dict:
    """One coerced VEP record (or None when VEP gave nothing) -> the seqr columns."""
    refseq_map = refseq_map or {}
    if vep is None:
        return {
            'sortedTranscriptConsequences': None,
            'sortedMotifFeatureConsequences': None,
            'sortedRegulatoryFeatureConsequences': None,
            'transcripts': None,
            'geneIds': None,
        }
    tcs = vep.get('transcript_consequences')
    sorted_tcs = None
    if tcs is not None:
        selected = [t for t in (_transcript(c, refseq_map) for c in tcs if c is not None) if t is not None]
        if selected:
            msc = _lookup(TERM_ID, vep.get('most_severe_consequence'), 'most_severe_consequence')
            selected.sort(key=lambda t: _rank(t, msc))  # stable, as hl.sorted is
        sorted_tcs = selected
    out = {
        'sortedMotifFeatureConsequences': _features(
            vep.get('motif_feature_consequences'),
            MOTIF_TERM_ID,
            'motif consequence term',
            'motif_feature_id',
            'motifFeatureId',
        ),
        'sortedRegulatoryFeatureConsequences': _features(
            vep.get('regulatory_feature_consequences'),
            REG_TERM_ID,
            'regulatory consequence term',
            'regulatory_feature_id',
            'regulatoryFeatureId',
            REG_BIOTYPE_ID,
        ),
    }
    if sorted_tcs is None:
        out.update(sortedTranscriptConsequences=None, transcripts=None, geneIds=None)
        return out
    out['sortedTranscriptConsequences'] = [
        {
            'alphamissensePathogenicity': t['alphamissense']['pathogenicity'],
            'canonical': t['canonical'],
            'consequenceTerms': t['consequenceTerms'],
            'extendedIntronicSpliceRegionVariant': t['spliceregion'][EXTENDED_INTRONIC],
            'fiveutrConsequence': t['utrannotator']['fiveutrConsequence'],
            'geneId': t['geneId'],
        }
        for t in sorted_tcs
    ]
    out['transcripts'] = [
        {
            **{k: v for k, v in t.items() if k not in ('ids', 'biotype_id')},
            'majorConsequence': t['consequenceTerms'][0],
            'transcriptRank': i,
        }
        for i, t in enumerate(sorted_tcs)
    ]
    genes = {t['geneId'] for t in sorted_tcs}
    out['geneIds'] = sorted(g for g in genes if g is not None) + ([None] if None in genes else [])
    return out


# --- files -------------------------------------------------------------------------------------


def columns_schema():
    """variantId plus the VEP-derived columns, typed as in the pinned run schemas."""
    import pyarrow as pa

    from seqr_ingest import schemas

    v, t, e = (schemas.LEGACY[n] for n in ('new_variants', 'new_transcripts', 'new_entries'))
    return pa.schema(
        [
            pa.field('variantId', pa.string()),
            v.field('sortedTranscriptConsequences'),
            v.field('sortedMotifFeatureConsequences'),
            v.field('sortedRegulatoryFeatureConsequences'),
            t.field('transcripts'),
            e.field('geneIds'),
        ]
    )


def transform_file(
    vep_path, schema_str: str, out_path: str, refseq_map: dict | None = None, batch_rows: int = 20_000
) -> int:
    """vep_runner's vep.jsonl.gz (one path or several) -> a parquet of the VEP columns per
    variantId. Returns rows."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from seqr_ingest.vep_runner import read_vep_records

    vep_type = parse_hail_type(schema_str)
    schema = columns_schema()
    n = 0
    buf: list[dict] = []
    with pq.ParquetWriter(out_path, schema) as w:
        records = (r for p in ([vep_path] if isinstance(vep_path, str) else vep_path) for r in read_vep_records(p))
        for vid, raw in records:
            try:
                cols = transform(coerce(raw, vep_type), refseq_map)
            except VepTransformError as e:
                raise VepTransformError(f'{vid}: {e}') from e
            buf.append({'variantId': vid, **cols})
            n += 1
            if len(buf) >= batch_rows:
                w.write_table(pa.Table.from_pylist(buf, schema))
                buf.clear()
        if buf:
            w.write_table(pa.Table.from_pylist(buf, schema))
    return n
