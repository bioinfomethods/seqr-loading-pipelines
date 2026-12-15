"""Pinned parquet schemas of the run contract.

LEGACY_* are the schemas the Hail pipeline writes and the loader reads today (run contract 1),
generated from a real Hail run (test_data/20260120-151854-844517, January 2026).

PROVISIONAL: that run predates later pipeline changes. Phase 0 re-pins these from a current run
(`seqr-ingest inspect-run --json` records each table's schema), and CI then checks them against
`DESCRIBE TABLE file()` in ClickHouse.

Contract 2 (Hail-free, key-free) is derived: the run-specific `key` column is removed from
new_variants, and replaced in place by `variantId` in new_transcripts and new_entries.
"""

import pyarrow as pa

LEGACY_NEW_VARIANTS = pa.schema([
    pa.field('key', pa.int64()),
    pa.field('xpos', pa.int64()),
    pa.field('chrom', pa.string()),
    pa.field('pos', pa.int32()),
    pa.field('ref', pa.string()),
    pa.field('alt', pa.string()),
    pa.field('variantId', pa.string()),
    pa.field('rsid', pa.string()),
    pa.field('CAID', pa.string()),
    pa.field('liftedOverChrom', pa.string()),
    pa.field('liftedOverPos', pa.int32()),
    pa.field('hgmd', pa.struct([pa.field('accession', pa.string()), pa.field('classification', pa.string())])),
    pa.field('screenRegionType', pa.string()),
    pa.field('predictions', pa.struct([pa.field('cadd', pa.float32()), pa.field('eigen', pa.float32()), pa.field('fathmm', pa.float32()), pa.field('gnomad_noncoding', pa.float32()), pa.field('mpc', pa.float32()), pa.field('mut_pred', pa.float32()), pa.field('mut_tester', pa.string()), pa.field('polyphen', pa.float32()), pa.field('primate_ai', pa.float32()), pa.field('revel', pa.float32()), pa.field('sift', pa.float32()), pa.field('splice_ai', pa.float32()), pa.field('splice_ai_consequence', pa.string()), pa.field('vest', pa.float32())])),
    pa.field('populations', pa.struct([pa.field('exac', pa.struct([pa.field('ac', pa.int32()), pa.field('af', pa.float32()), pa.field('an', pa.int32()), pa.field('filter_af', pa.float32()), pa.field('hemi', pa.int32()), pa.field('het', pa.int32()), pa.field('hom', pa.int32())])), pa.field('gnomad_exomes', pa.struct([pa.field('ac', pa.int32()), pa.field('af', pa.float32()), pa.field('an', pa.int32()), pa.field('filter_af', pa.float32()), pa.field('hemi', pa.int32()), pa.field('hom', pa.int64())])), pa.field('gnomad_genomes', pa.struct([pa.field('ac', pa.int32()), pa.field('af', pa.float32()), pa.field('an', pa.int32()), pa.field('filter_af', pa.float32()), pa.field('hemi', pa.int32()), pa.field('hom', pa.int32())])), pa.field('topmed', pa.struct([pa.field('ac', pa.int32()), pa.field('af', pa.float32()), pa.field('an', pa.int32()), pa.field('het', pa.int32()), pa.field('hom', pa.int32())]))])),
    pa.field('sortedMotifFeatureConsequences', pa.list_(pa.field('element', pa.struct([pa.field('motifFeatureId', pa.string()), pa.field('consequenceTerms', pa.list_(pa.field('element', pa.string())))])))),
    pa.field('sortedRegulatoryFeatureConsequences', pa.list_(pa.field('element', pa.struct([pa.field('regulatoryFeatureId', pa.string()), pa.field('biotype', pa.string()), pa.field('consequenceTerms', pa.list_(pa.field('element', pa.string())))])))),
    pa.field('sortedTranscriptConsequences', pa.list_(pa.field('element', pa.struct([pa.field('alphamissensePathogenicity', pa.float32()), pa.field('canonical', pa.int32()), pa.field('consequenceTerms', pa.list_(pa.field('element', pa.string()))), pa.field('extendedIntronicSpliceRegionVariant', pa.bool_()), pa.field('fiveutrConsequence', pa.string()), pa.field('geneId', pa.string())])))),
])

LEGACY_NEW_TRANSCRIPTS = pa.schema([
    pa.field('key', pa.int64()),
    pa.field('transcripts', pa.list_(pa.field('element', pa.struct([pa.field('alphamissense', pa.struct([pa.field('pathogenicity', pa.float32())])), pa.field('aminoAcids', pa.string()), pa.field('biotype', pa.string()), pa.field('canonical', pa.int32()), pa.field('codons', pa.string()), pa.field('consequenceTerms', pa.list_(pa.field('element', pa.string()))), pa.field('exon', pa.struct([pa.field('index', pa.int32()), pa.field('total', pa.int32())])), pa.field('geneId', pa.string()), pa.field('hgvsc', pa.string()), pa.field('hgvsp', pa.string()), pa.field('intron', pa.struct([pa.field('index', pa.int32()), pa.field('total', pa.int32())])), pa.field('loftee', pa.struct([pa.field('isLofNagnag', pa.bool_()), pa.field('lofFilters', pa.list_(pa.field('element', pa.string())))])), pa.field('majorConsequence', pa.string()), pa.field('manePlusClinical', pa.string()), pa.field('maneSelect', pa.string()), pa.field('refseqTranscriptId', pa.string()), pa.field('spliceregion', pa.struct([pa.field('extended_intronic_splice_region_variant', pa.bool_())])), pa.field('transcriptId', pa.string()), pa.field('transcriptRank', pa.int32()), pa.field('utrannotator', pa.struct([pa.field('existingInframeOorfs', pa.int32()), pa.field('existingOutofframeOorfs', pa.int32()), pa.field('existingUorfs', pa.int32()), pa.field('fiveutrAnnotation', pa.struct([pa.field('AltStop', pa.string()), pa.field('AltStopDistanceToCDS', pa.int32()), pa.field('CapDistanceToStart', pa.int32()), pa.field('DistanceToCDS', pa.int32()), pa.field('DistanceToStop', pa.int32()), pa.field('Evidence', pa.bool_()), pa.field('FrameWithCDS', pa.string()), pa.field('KozakContext', pa.string()), pa.field('KozakStrength', pa.string()), pa.field('StartDistanceToCDS', pa.int32()), pa.field('alt_type', pa.string()), pa.field('alt_type_length', pa.int32()), pa.field('newSTOPDistanceToCDS', pa.int32()), pa.field('ref_StartDistanceToCDS', pa.int32()), pa.field('ref_type', pa.string()), pa.field('ref_type_length', pa.int32()), pa.field('type', pa.string())])), pa.field('fiveutrConsequence', pa.string())]))])))),
])

LEGACY_NEW_ENTRIES = pa.schema([
    pa.field('key', pa.int64()),
    pa.field('project_guid', pa.string()),
    pa.field('family_guid', pa.string()),
    pa.field('sample_type', pa.string()),
    pa.field('xpos', pa.int64()),
    pa.field('is_gnomad_gt_5_percent', pa.bool_()),
    pa.field('geneIds', pa.list_(pa.field('element', pa.string()))),
    pa.field('filters', pa.list_(pa.field('element', pa.string()))),
    pa.field('calls', pa.list_(pa.field('element', pa.struct([pa.field('sampleId', pa.string()), pa.field('gt', pa.int32()), pa.field('gq', pa.int32()), pa.field('ab', pa.float32()), pa.field('dp', pa.int32())])))),
    pa.field('sign', pa.int32()),
])

LEGACY = {
    'new_variants': LEGACY_NEW_VARIANTS,
    'new_transcripts': LEGACY_NEW_TRANSCRIPTS,
    'new_entries': LEGACY_NEW_ENTRIES,
}


def contract2(table: str) -> pa.Schema:
    """The key-free schema of a table under run contract 2."""
    legacy = LEGACY[table]
    if table == 'new_variants':
        return pa.schema([f for f in legacy if f.name != 'key'])
    fields = [pa.field('variantId', pa.string()) if f.name == 'key' else f for f in legacy]
    return pa.schema(fields)
