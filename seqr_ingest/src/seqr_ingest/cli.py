"""seqr-ingest command line.

Phase 0 commands (assumption checks; none of them writes to ClickHouse):

  profile-vcf      profile VCFs for the patterns that decide Hail parity
  profile-summary  group many profiles into fixture pattern groups
  inspect-run      check a run directory against the contract and the plan's assumptions
  diff-runs        field-by-field diff of two run directories, by variantId
  runs-index       index run directories; with --loaded-families, map the baseline to runs
  ch               ClickHouse: check, baseline-export, key-diagnose, ps, hold-query, find-query (read-only)
  cache-stress     shard-cache stress test: writer | reader | compactor | verify | local
"""

from __future__ import annotations

import argparse
import json
import os
import sys


def _print_json(obj) -> None:
    json.dump(obj, sys.stdout, indent=1, default=str)
    sys.stdout.write('\n')


def _write_json(obj, path: str | None) -> None:
    if path:
        with open(path, 'w') as fh:
            json.dump(obj, fh, indent=1, default=str)


def cmd_profile_vcf(a) -> int:
    from seqr_ingest.vcf_profile import main_profile
    paths = list(a.vcf)
    if a.list:
        with open(a.list) as fh:
            lines = [ln.strip() for ln in fh if ln.strip() and not ln.startswith('#')]
        if a.task_index is not None:
            # one slice per array task: lines i, i+n, i+2n ... for n tasks
            lines = lines[a.task_index::a.task_count]
        paths += lines
    if not paths:
        print('no VCFs given', file=sys.stderr)
        return 2
    return main_profile(paths, a.out_dir, a.max_records, anonymise_output=a.anonymise)


def cmd_profile_summary(a) -> int:
    import glob

    from seqr_ingest.vcf_profile import summarize, summary_markdown
    paths = sorted(glob.glob(os.path.join(a.profile_dir, '*.profile.json')))
    s = summarize(paths)
    _write_json(s, a.json)
    md = summary_markdown(s)
    if a.markdown:
        with open(a.markdown, 'w') as fh:
            fh.write(md)
    print(md)
    return 0


def cmd_inspect_run(a) -> int:
    from seqr_ingest.run_dir import LEVELS, inspect_run, worst_level
    worst = 'pass'
    reports = []
    for path in a.run_dir:
        rep = inspect_run(path)
        reports.append(rep)
        worst = worst_level([{'level': worst}, {'level': rep['worst']}])
        print(f"{rep['worst'].upper():5} {path}", file=sys.stderr)
        for f in rep['findings']:
            if LEVELS.index(f['level']) >= LEVELS.index(a.show):
                print(f"   {f['level']:5} {f['code']}: {f['message']}", file=sys.stderr)
    out = reports[0] if len(reports) == 1 else reports
    _write_json(out, a.json)
    if not a.json:
        _print_json(out)
    return 1 if worst == 'fail' else 0


def cmd_diff_runs(a) -> int:
    from seqr_ingest.run_diff import diff_runs, diff_text
    rep = diff_runs(a.a, a.b, strict_order=a.strict_order, max_examples=a.examples, ignore=a.ignore)
    _write_json(rep, a.json)
    print(diff_text(rep))
    return 0 if rep['identical'] else 1


def cmd_diff_fields(a) -> int:
    from seqr_ingest.run_diff import field_differences, field_text

    for column in a.column:
        rep = field_differences(a.a, a.b, column, max_examples=a.examples, limit=a.limit)
        print(field_text(rep))
    return 0


def cmd_split_vcf(a) -> int:
    import dataclasses

    from seqr_ingest.vcf_split import VcfSplitError, read_pedigree, split_vcf

    try:
        projects = [read_pedigree(*p.split('=', 1)) for p in a.project]
        summary = split_vcf(a.vcf, projects, a.sample_type, a.out, workers=a.workers)
    except VcfSplitError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    rep = dataclasses.asdict(summary)
    _write_json(rep, os.path.join(a.out, 'split_summary.json'))
    if summary.ignored_format_fields:
        print(f"ignored FORMAT fields: {', '.join(summary.ignored_format_fields)}", file=sys.stderr)
    for project, fams in summary.missing_samples.items():
        for fam, samples in fams.items():
            print(f'warning: {project}/{fam} not loaded, samples missing from the VCF: {samples}', file=sys.stderr)
    print(f'{summary.rows_read} rows -> {summary.sites} sites, {summary.entries} family entries; dropped {summary.dropped}')
    return 0


def cmd_vep_run(a) -> int:
    import dataclasses

    import pyarrow.parquet as pq

    from seqr_ingest.vep_runner import VepConfig, VepRunError, default_workers, run_vep

    cfg = VepConfig.load(a.config)
    cols = ['variantId', 'chrom', 'pos', 'ref', 'alt']
    sites = (r for b in pq.ParquetFile(a.sites).iter_batches(columns=cols) for r in b.to_pylist())
    try:
        summary = run_vep(cfg, sites, a.out, chunk_size=a.chunk_size, workers=a.workers or default_workers())
    except VepRunError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _write_json(dataclasses.asdict(summary), a.out + '.summary.json')
    missing = [k for k, n in summary.plugin_key_counts.items() if n == 0]
    if summary.variants >= 1000 and missing:
        print(f'warning: no record has output from plugin(s) {missing}: are they loaded?', file=sys.stderr)
    print(f'{summary.variants} variants, {summary.with_record} with a VEP record, {summary.chunks} VEP runs')
    return 0


def cmd_vep_transform(a) -> int:
    from seqr_ingest.vep_runner import VepConfig
    from seqr_ingest.vep_transform import VepTransformError, load_refseq_map, transform_file

    refseq = load_refseq_map(a.refseq_map)
    try:
        n = transform_file(a.vep, VepConfig.load(a.config).schema, a.out, refseq)
    except VepTransformError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    print(f'{n} variants')
    return 0


def cmd_liftover(a) -> int:
    from seqr_ingest.liftover import DEFAULT_CHAIN, LiftoverError, liftover_file

    try:
        n = liftover_file(a.sites, a.out, a.chain or DEFAULT_CHAIN)
    except LiftoverError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    print(f'{n} variants')
    return 0


def cmd_refjoin(a) -> int:
    from seqr_ingest.refjoin import RefJoinError, refjoin_file

    try:
        stats = refjoin_file(
            a.sites,
            a.ref,
            a.out,
            a.hgmd,
            threads=a.threads,
            memory_limit=a.memory_limit,
            temp_dir=a.temp_dir,
            io_threads=a.io_threads,
        )
    except RefJoinError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _write_json(stats, a.json)
    if any(stats['order_dependent'].values()):
        print(
            f"warning: interval matches whose answer depends on Hail's internal order: {stats['order_dependent']}",
            file=sys.stderr,
        )
    print(f'{stats["variants"]} variants')
    return 0


def cmd_refjoin_check(a) -> int:
    from seqr_ingest.refjoin import RefJoinError, check_intervals, find_export

    try:
        export = find_export(a.ref, a.hgmd)
        report = {
            'datasets': {
                name: {'path': path, 'version': m['version'], 'counts': m.get('counts')}
                for name, (path, m) in export.items()
            },
            'intervals': check_intervals(a.ref),
        }
    except RefJoinError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _print_json(report)
    return 0


def cmd_refjoin_compact(a) -> int:
    from seqr_ingest.refjoin import RefJoinError
    from seqr_ingest.refstore import compact

    def log(msg):
        print(msg, file=sys.stderr, flush=True)

    try:
        report = compact(
            a.ref,
            a.out,
            a.dataset,
            row_group_bytes=a.row_group_bytes,
            row_group_rows=a.row_group_rows,
            threads=a.threads,
            memory_limit=a.memory_limit,
            temp_dir=a.temp_dir,
            log=log,
        )
    except RefJoinError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _print_json(report)
    return 0


def cmd_versions(a) -> int:
    from seqr_ingest import annotation_version as av
    from seqr_ingest.liftover import DEFAULT_CHAIN
    from seqr_ingest.refjoin import RefJoinError, find_export

    try:
        export = find_export(a.ref, a.hgmd)
    except RefJoinError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    vep, vep_desc = av.vep_version(a.vep_config, a.vep_file or [], a.vep_dir or [])
    ann, ann_desc = av.annotation_version(vep, export, a.hgmd, a.refseq_map, a.chain or DEFAULT_CHAIN)
    out = {'vep_version': vep, 'annotation_version': ann, 'vep': vep_desc, 'annotation': ann_desc}
    _write_json(out, a.json)
    print(f'vep_version={vep}')
    print(f'annotation_version={ann}')
    return 0


def _cache(a, level=None):
    from seqr_ingest.variant_cache import VariantCache

    return VariantCache(a.cache, level or a.level, a.version, local_tmp=getattr(a, 'local_tmp', None))


def cmd_cache_lookup(a) -> int:
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    from seqr_ingest.variant_cache import write_vep_jsonl

    cache = _cache(a)
    sites = pq.read_table(a.sites)
    rows, stats = cache.lookup(sites['variantId'], threads=a.io_threads)
    if a.hits.endswith('.jsonl.gz'):
        if cache.level != 'vep':
            print('error: a .jsonl.gz hits file is for the vep level', file=sys.stderr)
            return 2
        write_vep_jsonl(rows, a.hits)
    else:
        pq.write_table(rows, a.hits)
    misses = sites.filter(pc.invert(pc.is_in(sites['variantId'], value_set=rows['variantId'])))
    pq.write_table(misses, a.misses)
    stats['misses'] = misses.num_rows
    _write_json(stats, a.json)
    print(f'{stats["found"]} of {stats["requested"]} variants cached, {misses.num_rows} sites missed')
    return 0


def cmd_cache_publish(a) -> int:
    import json as _json

    import pyarrow.parquet as pq

    from seqr_ingest.variant_cache import CacheError, vep_rows

    cache = _cache(a)
    if a.description:
        with open(a.description) as fh:
            desc = _json.load(fh)
        cache.describe(desc.get(cache.level, desc))
    if bool(a.rows) == bool(a.vep_jsonl):
        print('error: give --rows or --vep-jsonl', file=sys.stderr)
        return 2
    rows = vep_rows(a.vep_jsonl) if a.vep_jsonl else pq.read_table(a.rows)
    try:
        shards = cache.publish(rows)
    except CacheError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    print(f'{rows.num_rows} rows published in {len(shards)} shards')
    return 0


def cmd_cache_rows(a) -> int:
    import pyarrow.parquet as pq

    from seqr_ingest.variant_cache import CacheError, annotation_rows

    try:
        rows = annotation_rows(pq.read_table(a.vep_columns), pq.read_table(a.refjoin), pq.read_table(a.liftover))
    except CacheError as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    pq.write_table(rows, a.out)
    print(f'{rows.num_rows} annotation rows')
    return 0


def cmd_cache_compact(a) -> int:
    cache = _cache(a)
    report = cache.compact(min_shards=a.min_shards, max_merge_bytes=a.max_merge_mb << 20, grace_s=a.grace)
    _print_json({'compacted': report, 'now': cache.summary()})
    return 0


# Errors a pipeline stage reports as "error: ..." (exit 2) rather than a traceback.
def _stage_errors():
    from seqr_ingest.assemble import AssembleError
    from seqr_ingest.refjoin import RefJoinError
    from seqr_ingest.variant_cache import CacheError
    from seqr_ingest.vcf_split import VcfSplitError
    from seqr_ingest.vep_runner import VepRunError
    from seqr_ingest.vep_transform import VepTransformError

    return (AssembleError, CacheError, RefJoinError, VcfSplitError, VepRunError, VepTransformError)


def _pipeline_settings(a):
    from seqr_ingest.pipeline import Settings
    from seqr_ingest.vep_transform import DEFAULT_REFSEQ_MAP

    return Settings(
        runs_root=a.runs,
        cache_root=a.cache,
        ref_root=a.ref,
        vep_config=a.vep_config,
        work_dir=a.work,
        vep_files=a.vep_file or [],
        vep_dirs=a.vep_dir or [],
        refseq_map=None if a.refseq_map == 'none' else (a.refseq_map or DEFAULT_REFSEQ_MAP),
        include_hgmd=a.hgmd,
        io_threads=a.io_threads,
        vep_chunk_size=a.vep_chunk_size,
        vep_workers=a.vep_workers,
        contig_workers=getattr(a, 'contig_workers', 0),
    )


def _log(msg):
    print(msg, file=sys.stderr, flush=True)


def cmd_annotate(a) -> int:
    from seqr_ingest.pipeline import annotate_vcf

    projects = dict(p.split('=', 1) for p in a.project)
    try:
        report = annotate_vcf(a.vcf, projects, a.sample_type, a.run_id, _pipeline_settings(a), a.assay, log=_log)
    except _stage_errors() as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _write_json(report, a.json)
    print(f"{report['run_dir']} in {report['seconds']} s")
    return 0


def cmd_vep_config(a) -> int:
    from seqr_ingest.vep_runner import write_wrapped_config

    write_wrapped_config(a.config, a.wrapper, a.out)
    return 0


def cmd_prepare(a) -> int:
    from seqr_ingest.pipeline import prepare
    from seqr_ingest.vep_runner import default_workers

    projects = dict(p.split('=', 1) for p in a.project)
    settings = _pipeline_settings(a)
    try:
        state = prepare(
            a.vcf,
            projects,
            a.sample_type,
            a.run_id,
            settings,
            a.work,
            a.assay,
            log=_log,
            split_workers=a.split_workers or default_workers(),
        )
    except _stage_errors() as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    print(' '.join(state['contigs']))
    return 0


def cmd_annotate_contig(a) -> int:
    from seqr_ingest.pipeline import annotate_contig

    try:
        stats = annotate_contig(a.work, a.contig, tmp=a.tmp, vep_workers=a.vep_workers)
    except _stage_errors() as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    print(f'{a.contig}: {json.dumps(stats)}')
    return 0


def cmd_finish(a) -> int:
    from seqr_ingest.pipeline import finish

    try:
        report = finish(a.work, keep_state=a.keep_state)
    except _stage_errors() as e:
        print(f'error: {e}', file=sys.stderr)
        return 2
    _write_json(report, a.json)
    print(report['run_dir'])
    return 0


def cmd_runs_index(a) -> int:
    import pyarrow as pa
    import pyarrow.parquet as pq

    from seqr_ingest.run_dir import index_runs, match_baseline
    runs = index_runs(a.runs_root)
    ok = [r for r in runs if not r.get('error')]
    print(f'{len(runs)} run directories ({len(runs) - len(ok)} unreadable), '
          f"{sum(r['has_clickhouse_success'] for r in ok)} with {'_CLICKHOUSE_LOAD_SUCCESS'}", file=sys.stderr)
    if a.out:
        pq.write_table(pa.Table.from_pylist([dict(r) for r in ok]), a.out)
    result = {'n_runs': len(runs), 'unreadable': [r for r in runs if r.get('error')]}
    if a.loaded_families:
        loaded = pq.read_table(a.loaded_families).to_pylist()
        m = match_baseline(ok, loaded)
        result['baseline'] = m['counts']
        result['loaded_runs_with_no_family_in_clickhouse'] = m['loaded_runs_with_no_family_in_clickhouse']
        if a.baseline_out:
            pq.write_table(pa.Table.from_pylist(m['families']), a.baseline_out)
        print(json.dumps(m['counts']), file=sys.stderr)
        missing = [f for f in m['families'] if f['status'] == 'no_run']
        for f in missing[:20]:
            print(f"   no run for {f['project_guid']}/{f['family_guid']}/{f['sample_type']}", file=sys.stderr)
        if a.suggest:
            # the latest loaded runs per sample type: a small sample to download in full
            by_type: dict = {}
            for f in sorted(m['families'], key=lambda f: f['run_id'] or '', reverse=True):
                ids = by_type.setdefault(f['sample_type'], [])
                if f['status'] == 'matched' and f['run_id'] not in ids and len(ids) < a.suggest:
                    ids.append(f['run_id'])
            result['suggested_runs'] = by_type
            for st, ids in by_type.items():
                for rid in ids:
                    print(f'suggest\t{st}\t{rid}')
    _write_json(result, a.json)
    if not a.json:
        _print_json(result)
    return 0


def _ch_cfg(a) -> dict:
    from seqr_ingest.clickhouse import env_config
    cfg = env_config()
    for k in ('host', 'port', 'user', 'database'):
        v = getattr(a, k, None)
        if v is not None:
            cfg[k] = v
    return cfg


def cmd_ch(a) -> int:
    from seqr_ingest import clickhouse as ch
    cfg = _ch_cfg(a)
    if a.ch_cmd == 'check':
        out = ch.ch_check(cfg)
        _print_json(out)
        return 0 if out['passed'] else 1
    if a.ch_cmd == 'baseline-export':
        m = ch.baseline_export(cfg, a.out_dir)
        print(f"loaded families: {m['loaded_families']}, gt_stats rows: {m['gt_stats_rows']}, "
              f"key_lookup rows: {m['key_checks']['key_lookup_rows']}", file=sys.stderr)
        for f in m['findings']:
            print(f"   {f['level']:5} {f['code']}: {f['message']}", file=sys.stderr)
        print(f'wrote {a.out_dir}', file=sys.stderr)
        return 1 if any(f['level'] == 'fail' for f in m['findings']) else 0
    if a.ch_cmd == 'key-diagnose':
        d = ch.key_diagnose(cfg, a.out_dir)
        for line in d['reading']:
            print(f'   {line}', file=sys.stderr)
        print(f'wrote {a.out_dir}/key_diagnose.json', file=sys.stderr)
        return 0
    if a.ch_cmd == 'hold-query':
        _print_json(ch.hold_query(cfg, a.seconds))
        return 0
    if a.ch_cmd == 'ps':
        _print_json(ch.running_queries(cfg, a.all))
        return 0
    if a.ch_cmd == 'find-query':
        _print_json(ch.find_query(cfg, a.query_id))
        return 0
    return 2


def cmd_cache_stress(a) -> int:
    from seqr_ingest import cache_stress as cs
    if a.role == 'writer':
        _print_json(cs.run_writer(a.root, a.id, a.duration, a.interval, a.rows, a.local_tmp))
        return 0
    if a.role == 'reader':
        _print_json(cs.run_reader(a.root, a.id, a.duration, a.interval))
        return 0
    if a.role == 'compactor':
        _print_json(cs.run_compactor(a.root, a.duration, a.interval, a.grace, a.min_shards))
        return 0
    if a.role == 'verify':
        out = cs.verify(a.root)
    else:
        out = cs.run_local(a.root, a.writers, a.readers, a.duration, a.rows, a.interval, a.grace, a.min_shards)
    _print_json(out)
    return 0 if out.get('passed') else 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='seqr-ingest', description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)

    s = sub.add_parser('profile-vcf', help='profile VCFs')
    s.add_argument('vcf', nargs='*')
    s.add_argument('--list', help='file with one VCF path per line')
    s.add_argument('--task-index', type=int, help='array task index: profile every Nth line of --list')
    s.add_argument('--task-count', type=int, default=1)
    s.add_argument('--out-dir', help='write <name>.<hash>.profile.json files here (default: print JSON)')
    s.add_argument('--max-records', type=int, default=0, help='stop after N records (0 = whole file)')
    s.add_argument('--anonymise', action='store_true', help='replace sample names, drop example locations')
    s.set_defaults(func=cmd_profile_vcf)

    s = sub.add_parser('profile-summary', help='group VCF profiles into fixture pattern groups')
    s.add_argument('profile_dir')
    s.add_argument('--json')
    s.add_argument('--markdown')
    s.set_defaults(func=cmd_profile_summary)

    s = sub.add_parser('inspect-run', help='check run directories')
    s.add_argument('run_dir', nargs='+')
    s.add_argument('--json', help='write the full report here')
    s.add_argument('--show', default='info', choices=['pass', 'info', 'warn', 'fail'],
                   help='lowest finding level to print')
    s.set_defaults(func=cmd_inspect_run)

    s = sub.add_parser('diff-runs', help='diff two run directories by variantId')
    s.add_argument('a')
    s.add_argument('b')
    s.add_argument('--json')
    s.add_argument('--strict-order', action='store_true', help='compare set-valued lists in stored order')
    s.add_argument('--examples', type=int, default=5)
    s.add_argument('--ignore', action='append', default=[], metavar='TABLE.COLUMN',
                   help="leave a column out (repeatable); 'golden-mocks' leaves out the columns a "
                        'hail_golden.py run takes from its mocks')
    s.set_defaults(func=cmd_diff_runs)

    s = sub.add_parser('diff-fields', help='break the differences in a column of two runs down by field')
    s.add_argument('a')
    s.add_argument('b')
    s.add_argument('--column', action='append', required=True, metavar='TABLE.COLUMN',
                   help='e.g. new_transcripts.transcripts (repeatable)')
    s.add_argument('--examples', type=int, default=3, help='examples per field')
    s.add_argument('--limit', type=int, help='look at only this many differing rows')
    s.set_defaults(func=cmd_diff_fields)

    s = sub.add_parser('split-vcf', help='VCF -> sites and family entries, as the Hail pipeline splits them')
    s.add_argument('--vcf', required=True)
    s.add_argument('--project', action='append', required=True, metavar='GUID=PEDIGREE_TSV')
    s.add_argument('--sample-type', required=True, choices=['WES', 'WGS'])
    s.add_argument('--out', required=True, help='directory for sites.parquet, entries.parquet, split_summary.json')
    s.add_argument('--workers', type=int, default=1, help='contigs read at once, through the VCF index (default 1)')
    s.set_defaults(func=cmd_split_vcf)

    s = sub.add_parser('vep-run', help='run VEP on sites as hl.vep does; keep the raw JSON')
    s.add_argument('--config', required=True, help="the pipeline's vep-GRCh38.json (command, env, schema)")
    s.add_argument('--sites', required=True, help='sites.parquet from split-vcf (or any variantId/chrom/pos/ref/alt)')
    s.add_argument('--out', required=True, help='vep.jsonl.gz to write')
    s.add_argument('--chunk-size', type=int, default=20_000, help='variants per VEP process')
    s.add_argument('--workers', type=int, default=0, help='VEP processes at once (default: the CPUs available, at most 16)')
    s.set_defaults(func=cmd_vep_run)

    s = sub.add_parser('vep-transform', help="raw VEP JSON -> seqr's VEP columns (parquet)")
    s.add_argument('--config', required=True, help='the same vep-GRCh38.json (for the JSON schema)')
    s.add_argument('--vep', required=True, nargs='+', help='vep.jsonl.gz from vep-run or cache-lookup (one or more)')
    s.add_argument('--out', required=True)
    s.add_argument('--refseq-map', help='TSV of Ensembl transcript ID -> RefSeq ID (default: none)')
    s.set_defaults(func=cmd_vep_transform)

    s = sub.add_parser('liftover', help='sites -> liftedOverChrom/liftedOverPos (GRCh37), as the Hail pipeline lifts them')
    s.add_argument('--sites', required=True, help='sites.parquet from split-vcf')
    s.add_argument('--out', required=True)
    s.add_argument('--chain', help="GRCh38 -> GRCh37 chain (default: the pipeline's, shipped with seqr-ingest)")
    s.set_defaults(func=cmd_liftover)

    s = sub.add_parser(
        'refjoin',
        help='sites -> the reference-data columns (predictions, populations, ...), as the Hail pipeline joins them',
    )
    s.add_argument('--sites', required=True, help='sites.parquet from split-vcf')
    s.add_argument('--ref', required=True, help='the reference export root (export_reference_data.py --out)')
    s.add_argument('--out', required=True)
    s.add_argument('--hgmd', action='store_true', help="join HGMD (MCRI's runs do not: it stays missing)")
    s.add_argument('--threads', type=int, help='DuckDB threads (default: all cores)')
    s.add_argument('--memory-limit', help="DuckDB memory limit, e.g. '16GB' (default: 80%% of RAM)")
    s.add_argument('--temp-dir', help='DuckDB spill directory (node-local disk)')
    s.add_argument(
        '--io-threads', type=int, default=32, help='row-group reads in flight (default 32; GPFS scales to ~32)'
    )
    s.add_argument('--json', help='write the stats (matches per dataset, versions, reads) here')
    s.set_defaults(func=cmd_refjoin)

    s = sub.add_parser(
        'refjoin-compact',
        help='rewrite a reference export into small (~1 MiB) sorted row groups, for row-group lookups',
    )
    s.add_argument('--ref', required=True, help='the reference export root (export_reference_data.py --out)')
    s.add_argument('--out', required=True, help='the compacted root (same layout; refjoin --ref takes either)')
    s.add_argument('--dataset', nargs='+', help='only these datasets (default: every one the export has)')
    s.add_argument(
        '--row-group-bytes', type=int, default=1 << 20, help='target compressed row-group size (default 1 MiB)'
    )
    s.add_argument('--row-group-rows', type=int, help='fixed rows per row group instead (tests)')
    s.add_argument('--threads', type=int, help='DuckDB threads for the sort (default: all cores)')
    s.add_argument('--memory-limit', help="DuckDB memory limit, e.g. '48GB' (default: 80%% of RAM)")
    s.add_argument('--temp-dir', help='DuckDB spill directory for the sort (node-local disk)')
    s.set_defaults(func=cmd_refjoin_compact)

    s = sub.add_parser(
        'refjoin-check', help='check a reference export: one finished version per dataset, interval overlaps'
    )
    s.add_argument('--ref', required=True, help='the reference export root')
    s.add_argument('--hgmd', action='store_true', help='require HGMD too')
    s.set_defaults(func=cmd_refjoin_check)

    def run_args(s, work_help):
        """The VCF, the run, and the settings fixed for the run (prepare, annotate)."""
        s.add_argument('--vcf', required=True)
        s.add_argument('--project', action='append', required=True, metavar='GUID=PEDIGREE_TSV')
        s.add_argument('--sample-type', required=True, choices=['WES', 'WGS'], help='LRS runs load as WGS')
        s.add_argument('--assay', default='', choices=['', 'LRS'], help="'LRS' for long read (metadata.json)")
        s.add_argument('--run-id', required=True)
        s.add_argument('--runs', required=True, help='runs root: the run is written to <runs>/<run-id>')
        s.add_argument('--cache', required=True, help='variant cache root')
        s.add_argument('--ref', required=True, help='reference data root (the compacted export)')
        s.add_argument('--vep-config', required=True, help="the pipeline's vep-GRCh38.json")
        s.add_argument(
            '--vep-file', action='append', help='a file the VEP command uses (image, wrapper): for vep_version'
        )
        s.add_argument('--vep-dir', action='append', help='VEP cache or plugin data directory: for vep_version')
        s.add_argument(
            '--refseq-map', help="Ensembl -> RefSeq TSV (default: the pipeline's GENCODE v44 map; 'none' for none)"
        )
        s.add_argument('--hgmd', action='store_true', help="join HGMD (MCRI's runs do not)")
        s.add_argument('--work', required=True, help=work_help)
        s.add_argument('--io-threads', type=int, default=32)
        s.add_argument('--vep-chunk-size', type=int, default=20_000, help='most variants per VEP process')

    vep_workers_help = 'VEP processes at once (default: the CPUs available, at most 16)'

    s = sub.add_parser(
        'annotate', help='VCF -> run directory: every stage (split, cache, VEP, refjoin, liftover, assemble) on one node'
    )
    run_args(s, 'working directory (node-local disk)')
    s.add_argument('--vep-workers', type=int, default=0, help=vep_workers_help + ', across all contigs')
    s.add_argument(
        '--contig-workers',
        type=int,
        default=0,
        help='contigs at once, one process each (default: half the VEP workers, 1 to 4)',
    )
    s.add_argument('--json', help='write the report (per-contig counts and times) here')
    s.set_defaults(func=cmd_annotate)

    s = sub.add_parser('vep-config', help="the pipeline's VEP config with its command replaced by a wrapper script")
    s.add_argument('--config', required=True, help="the pipeline's vep-GRCh38.json")
    s.add_argument('--wrapper', required=True, help='e.g. hpc/vep_seqr_ingest.sh')
    s.add_argument('--out', required=True)
    s.set_defaults(func=cmd_vep_config)

    s = sub.add_parser(
        'prepare',
        help='stage 1 of annotate: split the VCF and fix the run (settings, versions) for annotate-contig and finish',
    )
    run_args(s, "the run's working directory, on a filesystem every stage's node sees (e.g. <runs>/.work/<run-id>)")
    s.add_argument('--split-workers', type=int, default=0, help='contigs split at once (default: the CPUs available)')
    s.set_defaults(func=cmd_prepare, vep_workers=0)

    s = sub.add_parser('annotate-contig', help='stage 2 of annotate: one contig of a prepared run')
    s.add_argument('--work', required=True, help="the run's working directory (prepare --work), or its run.json")
    s.add_argument('--contig', required=True, help="e.g. chr1; one the VCF has no sites on is recorded as done")
    s.add_argument('--tmp', help='node-local scratch for intermediate files (default: under --work)')
    s.add_argument('--vep-workers', type=int, default=0, help=vep_workers_help)
    s.set_defaults(func=cmd_annotate_contig)

    s = sub.add_parser('finish', help='stage 3 of annotate: check every contig, write metadata.json, publish the run')
    s.add_argument('--work', required=True, help="the run's working directory (prepare --work), or its run.json")
    s.add_argument('--json', help='write the report (per-contig counts and times) here')
    s.add_argument(
        '--keep-state', action='store_true', help='remove only the split, keeping run.json and contig stats'
    )
    s.set_defaults(func=cmd_finish)

    s = sub.add_parser('versions', help='the vep_version and annotation_version naming the variant cache levels')
    s.add_argument('--vep-config', required=True, help="the pipeline's vep-GRCh38.json")
    s.add_argument('--vep-file', action='append', help='a file the VEP command uses (image, wrapper); repeatable')
    s.add_argument('--vep-dir', action='append', help='VEP cache or plugin data directory; repeatable')
    s.add_argument('--ref', required=True, help='the reference data root refjoin uses')
    s.add_argument('--hgmd', action='store_true', help='HGMD is joined (as refjoin --hgmd)')
    s.add_argument('--refseq-map', help='the RefSeq map vep-transform uses (default: none)')
    s.add_argument('--chain', help="liftover chain (default: the pipeline's, shipped with seqr-ingest)")
    s.add_argument('--json', help='write both versions and their descriptions here (for cache-publish)')
    s.set_defaults(func=cmd_versions)

    def cache_args(s, level=True):
        s.add_argument('--cache', required=True, help='the cache root (<root>/<genome>/<level>/<version>/...)')
        if level:
            s.add_argument('--level', required=True, choices=['vep', 'annotation'])
        s.add_argument('--version', required=True, help="the level's version (seqr-ingest versions)")

    s = sub.add_parser('cache-lookup', help='sites -> the cached rows for them, and the sites not cached')
    cache_args(s)
    s.add_argument('--sites', required=True, help='parquet with variantId (sites.parquet or misses of the level above)')
    s.add_argument('--hits', required=True, help='cached rows (parquet; .jsonl.gz for the vep level gives vep-run format)')
    s.add_argument('--misses', required=True, help='the sites rows not cached (parquet)')
    s.add_argument('--io-threads', type=int, default=32)
    s.add_argument('--json', help='write lookup stats here')
    s.set_defaults(func=cmd_cache_lookup)

    s = sub.add_parser('cache-publish', help='add rows to the cache as new shards (one per contig)')
    cache_args(s)
    s.add_argument('--rows', help='rows of the level (annotation: from cache-rows)')
    s.add_argument('--vep-jsonl', nargs='+', help='vep level: vep.jsonl.gz from vep-run')
    s.add_argument('--description', help="versions --json output: written as the version's version.json once")
    s.add_argument('--local-tmp', help='where shards are built before copying (node-local disk)')
    s.set_defaults(func=cmd_cache_publish)

    s = sub.add_parser('cache-rows', help='vep-transform + refjoin + liftover outputs -> annotation rows')
    s.add_argument('--vep-columns', required=True, help='vep-transform output')
    s.add_argument('--refjoin', required=True, help='refjoin output')
    s.add_argument('--liftover', required=True, help='liftover output')
    s.add_argument('--out', required=True)
    s.set_defaults(func=cmd_cache_rows)

    s = sub.add_parser('cache-compact', help='merge small shards per contig (run as a single instance)')
    cache_args(s)
    s.add_argument('--min-shards', type=int, default=8, help='merge a contig once it has this many small shards')
    s.add_argument('--max-merge-mb', type=int, default=256, help='shards this big or bigger are left alone')
    s.add_argument('--grace', type=float, default=180.0, help='seconds before merged shards are deleted')
    s.add_argument('--local-tmp', help='where merged shards are built before copying (node-local disk)')
    s.set_defaults(func=cmd_cache_compact)

    s = sub.add_parser('runs-index', help='index run directories and map the baseline to them')
    s.add_argument('runs_root')
    s.add_argument('--out', help='runs index parquet')
    s.add_argument('--loaded-families', help='loaded_families.parquet from `ch baseline-export`')
    s.add_argument('--baseline-out', help='parquet: each loaded family and the run that loaded it')
    s.add_argument('--suggest', type=int, default=0, help='print the N latest loaded runs per sample type')
    s.add_argument('--json')
    s.set_defaults(func=cmd_runs_index)

    s = sub.add_parser('ch', help='ClickHouse checks and baseline export (read-only)')
    s.add_argument('--host')
    s.add_argument('--port', type=int)
    s.add_argument('--user')
    s.add_argument('--database')
    chs = s.add_subparsers(dest='ch_cmd', required=True)
    chs.add_parser('check', help='connectivity, tables, and the query_id guard K2 relies on')
    x = chs.add_parser('baseline-export', help='save loaded families, gt_stats, schema, key checks')
    x.add_argument('out_dir')
    x = chs.add_parser('key-diagnose', help='why keys map to several variants or none, and which families')
    x.add_argument('out_dir')
    x = chs.add_parser('hold-query', help='run one long query (tunnel-drop experiment)')
    x.add_argument('--seconds', type=float, default=120)
    x = chs.add_parser('ps', help='queries running now (default: only seqr-ingest ones)')
    x.add_argument('--all', action='store_true', help='every client, not only seqr-ingest')
    x = chs.add_parser('find-query', help='is a query still running, and how did it end?')
    x.add_argument('query_id')
    s.set_defaults(func=cmd_ch)

    s = sub.add_parser('cache-stress', help='shard-cache stress test')
    s.add_argument('role', choices=['writer', 'reader', 'compactor', 'verify', 'local'])
    s.add_argument('--root', required=True, help='test directory on the shared filesystem')
    s.add_argument('--id', type=int, default=0)
    s.add_argument('--duration', type=float, default=300)
    s.add_argument('--interval', type=float, default=2.0, help='max seconds between operations')
    s.add_argument('--rows', type=int, default=2000, help='rows per shard (writer)')
    s.add_argument('--grace', type=float, default=180, help='compactor: seconds before deleting retired shards')
    s.add_argument('--min-shards', type=int, default=8, help='compactor: merge when this many shards exist')
    s.add_argument('--local-tmp', help='writer: node-local scratch for building shards')
    s.add_argument('--writers', type=int, default=4, help='local: writer processes')
    s.add_argument('--readers', type=int, default=2, help='local: reader processes')
    s.set_defaults(func=cmd_cache_stress)
    return p


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == '__main__':
    sys.exit(main())
