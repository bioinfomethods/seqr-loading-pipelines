"""Profile a VCF for the patterns that decide Hail parity.

The Hail-free pipeline must give the same output as Hail for the same VCF. What Hail does with
a row depends on what the caller put in it: ploidy, AD/PL/GQ presence, multi-allelic and `*`
rows, phasing, partial calls, and whether values match their header declarations. This module
measures those things so that golden fixtures can be chosen to cover every pattern that occurs
in the real backlog.

Standard library only, so it runs with any Python 3.10+ on HPC.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import socket
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field

PROFILE_VERSION = 1

# Header substrings that identify a caller. Order matters only for the primary guess.
CALLER_HINTS = [
    ('dragen', re.compile(r'DRAGEN', re.I)),
    ('deepvariant', re.compile(r'DeepVariant', re.I)),
    ('pepper', re.compile(r'PEPPER', re.I)),
    ('clair3', re.compile(r'Clair3', re.I)),
    ('longshot', re.compile(r'longshot', re.I)),
    ('nanocaller', re.compile(r'NanoCaller', re.I)),
    ('sentieon', re.compile(r'Sentieon|DNAscope', re.I)),
    ('gatk', re.compile(r'GATKCommandLine|HaplotypeCaller|GenotypeGVCFs', re.I)),
    ('freebayes', re.compile(r'freebayes', re.I)),
    ('strelka', re.compile(r'strelka', re.I)),
    ('octopus', re.compile(r'octopus', re.I)),
    ('sniffles', re.compile(r'Sniffles', re.I)),  # an SV caller: wrong pipeline
    ('cutesv', re.compile(r'cuteSV', re.I)),       # an SV caller: wrong pipeline
]
SV_CALLERS = {'sniffles', 'cutesv'}

VALID_BASES = re.compile(r'^[ACGTN]+$')
MAX_EXAMPLES = 5
TOP_N = 20


def chrom_class(chrom: str) -> str:
    c = chrom[3:] if chrom.lower().startswith('chr') else chrom
    if c.isdigit() and 1 <= int(c) <= 22:
        return 'auto'
    if c in ('X', 'Y'):
        return c
    if c in ('M', 'MT'):
        return 'M'
    return 'other'


def _parse_header_struct(value: str) -> dict:
    """Parse the <ID=..,Number=..,Type=..,Description=".."> part of a header line."""
    inner = value.strip()
    if inner.startswith('<') and inner.endswith('>'):
        inner = inner[1:-1]
    out = {}
    for m in re.finditer(r'(\w+)=("(?:[^"\\]|\\.)*"|[^,]*)', inner):
        out[m.group(1)] = m.group(2).strip('"')
    return out


def _is_int(s: str) -> bool:
    try:
        int(s)
        return True
    except ValueError:
        return False


def _is_float(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _value_ok(v: str, vcf_type: str) -> bool:
    if v == '.' or v == '':
        return True
    if vcf_type == 'Integer':
        return _is_int(v)
    if vcf_type == 'Float':
        return _is_float(v)
    if vcf_type == 'Character':
        return len(v) == 1
    return True  # String / Flag / undeclared types


def _expected_len(number: str, n_alts: int, ploidy: int | None) -> int | None:
    if number == 'A':
        return n_alts
    if number == 'R':
        return n_alts + 1
    if number == 'G':
        if ploidy == 1:
            return n_alts + 1
        if ploidy == 2:
            return (n_alts + 1) * (n_alts + 2) // 2
        return None
    if number.isdigit():
        return int(number)
    return None  # '.', or unknown


@dataclass
class Examples:
    """Keeps the first few example locations for each finding."""

    by_key: dict = field(default_factory=lambda: defaultdict(list))

    def add(self, key: str, example: str) -> None:
        lst = self.by_key[key]
        if len(lst) < MAX_EXAMPLES:
            lst.append(example)

    def to_dict(self) -> dict:
        return dict(self.by_key)


def _new_sample_stats() -> dict:
    return {
        'calls': 0,
        'no_call': 0,
        'partial_call': 0,          # e.g. ./1
        'phased': 0,
        'nonref': 0,
        'nonref_ad_missing': 0,     # AD absent or '.': seqr DP and AB become missing/0
        'nonref_ad_partial': 0,     # some AD elements '.'
        'nonref_ad_sum_zero': 0,
        'nonref_gq_missing': 0,
        'nonref_pl_missing': 0,
        'nonref_dp_missing': 0,     # FORMAT/DP missing (seqr uses sum(AD), noted for context)
        'gt_allele_out_of_range': 0,
        'ploidy': defaultdict(Counter),  # chrom class -> Counter(ploidy)
        'nonref_ploidy': defaultdict(Counter),
    }


class VcfProfiler:
    def __init__(self, path: str, max_records: int = 0):
        self.path = path
        self.max_records = max_records
        self.header_lines = 0
        self.meta: dict[str, list[str]] = defaultdict(list)
        self.info_defs: dict[str, dict] = {}
        self.format_defs: dict[str, dict] = {}
        self.filter_defs: set[str] = set()
        self.contig_defs: list[str] = []
        self.samples: list[str] = []
        self.examples = Examples()

        self.n_records = 0
        self.records_by_chrom: Counter = Counter()
        self.records_by_class: Counter = Counter()
        self.row = Counter()            # row-level pattern counts
        self.filters: Counter = Counter()
        self.format_strings: Counter = Counter()
        self.format_keys: Counter = Counter()
        self.info_undeclared: Counter = Counter()
        self.format_undeclared: Counter = Counter()
        self.info_type_violations: Counter = Counter()
        self.format_type_violations: Counter = Counter()
        self.format_number_violations: Counter = Counter()
        self.sample_stats: dict[str, dict] = {}
        self.unsorted = 0
        self.chroms_seen_order: list[str] = []

    # ---------------------------------------------------------------- header
    def _parse_meta(self, line: str) -> None:
        body = line[2:].rstrip('\n')
        if '=' not in body:
            self.meta['_bare'].append(body)
            return
        key, value = body.split('=', 1)
        if key in ('INFO', 'FORMAT', 'FILTER', 'contig'):
            d = _parse_header_struct(value)
            ident = d.get('ID', '')
            if key == 'INFO':
                self.info_defs[ident] = d
            elif key == 'FORMAT':
                self.format_defs[ident] = d
            elif key == 'FILTER':
                self.filter_defs.add(ident)
            else:
                self.contig_defs.append(ident)
        else:
            self.meta[key].append(value)

    def _callers(self) -> list[str]:
        text = '\n'.join(f'{k}={v}' for k, vs in self.meta.items() for v in vs)
        return [name for name, rx in CALLER_HINTS if rx.search(text)]

    # ---------------------------------------------------------------- records
    def _check_info(self, info: str, where: str) -> None:
        if info == '.' or not info:
            return
        for item in info.split(';'):
            if '=' in item:
                key, val = item.split('=', 1)
            else:
                key, val = item, None
            d = self.info_defs.get(key)
            if d is None:
                self.info_undeclared[key] += 1
                self.examples.add(f'info_undeclared:{key}', where)
                continue
            if val is None:
                continue
            t = d.get('Type', 'String')
            for v in val.split(','):
                if not _value_ok(v, t):
                    self.info_type_violations[key] += 1
                    self.examples.add(f'info_type:{key}', f'{where} {key}={val}')
                    break

    def _record(self, fields: list[str]) -> None:
        chrom, pos_s, _id, ref, alt = fields[:5]
        flt = fields[6] if len(fields) > 6 else '.'
        info = fields[7] if len(fields) > 7 else '.'
        where = f'{chrom}:{pos_s}'
        try:
            pos = int(pos_s)
        except ValueError:
            self.row['bad_pos'] += 1
            self.examples.add('bad_pos', where)
            return
        cls = chrom_class(chrom)
        self.n_records += 1
        self.records_by_chrom[chrom] += 1
        self.records_by_class[cls] += 1

        # sort order and duplicates
        if not self.chroms_seen_order or self.chroms_seen_order[-1] != chrom:
            if chrom in self.chroms_seen_order:
                self.unsorted += 1
                self.examples.add('unsorted', where)
            self.chroms_seen_order.append(chrom)
            self._last_pos = 0
            self._alleles_at_pos = set()
        if pos < self._last_pos:
            self.unsorted += 1
            self.examples.add('unsorted', where)
        if pos != self._last_pos:
            self._alleles_at_pos = set()
        self._last_pos = pos

        alts = alt.split(',')
        n_alts = len(alts)
        for a in alts:
            k = (ref, a)
            if k in self._alleles_at_pos:
                self.row['duplicate_variant'] += 1
                self.examples.add('duplicate_variant', f'{where} {ref}>{a}')
            self._alleles_at_pos.add(k)

        if alt == '.':
            self.row['no_alt'] += 1
            self.examples.add('no_alt', where)
        if n_alts > 1:
            self.row['multiallelic'] += 1
            self.examples.add('multiallelic', f'{where} {ref}>{alt}')
        if '*' in alts:
            self.row['star_allele'] += 1
            self.examples.add('star_allele', f'{where} {ref}>{alt}')
        if any(a.startswith('<') or '[' in a or ']' in a for a in alts):
            self.row['symbolic_allele'] += 1
            self.examples.add('symbolic_allele', f'{where} {ref}>{alt}')
        if not VALID_BASES.match(ref.upper()):
            self.row['ref_not_acgtn'] += 1
            self.examples.add('ref_not_acgtn', f'{where} {ref}')
        if ref != ref.upper() or alt != alt.upper():
            self.row['lowercase_allele'] += 1
            self.examples.add('lowercase_allele', f'{where} {ref}>{alt}')
        real_alts = [a for a in alts if a not in ('*', '.') and not a.startswith('<')]
        for a in real_alts:
            if not VALID_BASES.match(a.upper()):
                self.row['alt_not_acgtn'] += 1
                self.examples.add('alt_not_acgtn', f'{where} {a}')
        if n_alts == 1 and real_alts:
            a = real_alts[0]
            if len(ref) == 1 and len(a) == 1:
                self.row['snv'] += 1
            elif len(ref) == len(a):
                self.row['mnv'] += 1
            else:
                self.row['indel'] += 1
            # Hail does not min-rep biallelic rows, so padding survives into the variant ID.
            if len(ref) > 1 and len(a) > 1 and ref[-1] == a[-1]:
                self.row['biallelic_trimmable_padding'] += 1
                self.examples.add('biallelic_trimmable_padding', f'{where} {ref}>{a}')

        for f in (flt.split(';') if flt not in ('', '.') else ['.']):
            self.filters[f] += 1

        self._check_info(info, where)

        if len(fields) <= 8:
            return
        fmt = fields[8]
        self.format_strings[fmt] += 1
        keys = fmt.split(':')
        for k in keys:
            self.format_keys[k] += 1
            if k not in self.format_defs:
                self.format_undeclared[k] += 1
                self.examples.add(f'format_undeclared:{k}', where)
        idx = {k: i for i, k in enumerate(keys)}
        any_nonref = False
        for s_i, sample_value in enumerate(fields[9:]):
            name = self.samples[s_i] if s_i < len(self.samples) else f'_extra{s_i}'
            st = self.sample_stats.get(name)
            if st is None:
                st = self.sample_stats[name] = _new_sample_stats()
            values = sample_value.split(':')
            nonref = self._call(st, keys, idx, values, n_alts, cls, where)
            any_nonref = any_nonref or nonref
        if not any_nonref:
            self.row['no_nonref_call'] += 1

    def _call(self, st, keys, idx, values, n_alts, cls, where) -> bool:
        st['calls'] += 1

        def get(k):
            i = idx.get(k)
            if i is None or i >= len(values):
                return None
            return values[i]

        gt = get('GT')
        ploidy = None
        nonref = False
        if gt is not None:
            phased = '|' in gt
            alleles = re.split(r'[/|]', gt)
            ploidy = len(alleles)
            st['ploidy'][cls][ploidy] += 1
            if phased:
                st['phased'] += 1
            missing = [a == '.' for a in alleles]
            if all(missing):
                st['no_call'] += 1
            elif any(missing):
                st['partial_call'] += 1
                self.examples.add('partial_call', f'{where} GT={gt}')
            for a in alleles:
                if a != '.' and (not a.isdigit() or int(a) > n_alts):
                    st['gt_allele_out_of_range'] += 1
                    self.examples.add('gt_allele_out_of_range', f'{where} GT={gt}')
                    break
            nonref = any(a not in ('.', '0') for a in alleles)
        if nonref:
            st['nonref'] += 1
            st['nonref_ploidy'][cls][ploidy] += 1
            ad = get('AD')
            if ad is None or ad == '.':
                st['nonref_ad_missing'] += 1
            else:
                parts = ad.split(',')
                if any(p == '.' for p in parts):
                    st['nonref_ad_partial'] += 1
                elif all(_is_int(p) for p in parts) and sum(int(p) for p in parts) == 0:
                    st['nonref_ad_sum_zero'] += 1
            gq = get('GQ')
            if gq is None or gq == '.':
                st['nonref_gq_missing'] += 1
            pl = get('PL')
            if pl is None or pl == '.':
                st['nonref_pl_missing'] += 1
            dp = get('DP')
            if dp is None or dp == '.':
                st['nonref_dp_missing'] += 1

        # Declared Type and Number for every FORMAT value
        for k, i in idx.items():
            if i >= len(values):
                continue
            v = values[i]
            if v == '.' or k == 'GT':
                continue
            d = self.format_defs.get(k)
            if d is None:
                continue
            t = d.get('Type', 'String')
            parts = v.split(',')
            if not all(_value_ok(p, t) for p in parts):
                self.format_type_violations[k] += 1
                self.examples.add(f'format_type:{k}', f'{where} {k}={v}')
            exp = _expected_len(d.get('Number', '.'), n_alts, ploidy)
            if exp is not None and len(parts) != exp:
                self.format_number_violations[k] += 1
                self.examples.add(f'format_number:{k}', f'{where} {k}={v} (expected {exp})')
        return nonref

    # ---------------------------------------------------------------- driver
    def run(self) -> dict:
        t0 = time.time()
        opener = gzip.open if self.path.endswith(('.gz', '.bgz')) else open
        truncated = False
        with opener(self.path, 'rt', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if line.startswith('##'):
                    self.header_lines += 1
                    self._parse_meta(line)
                    continue
                if line.startswith('#'):
                    self.samples = line.rstrip('\n').split('\t')[9:]
                    continue
                if not line.strip():
                    continue
                self._record(line.rstrip('\n').split('\t'))
                if self.max_records and self.n_records >= self.max_records:
                    truncated = True
                    break
        return self._report(time.time() - t0, truncated)

    def _report(self, elapsed: float, truncated: bool) -> dict:
        callers = self._callers()
        samples = {}
        agg = _new_sample_stats()
        for name, st in self.sample_stats.items():
            samples[name] = _jsonable_stats(st)
            for k, v in st.items():
                if isinstance(v, int):
                    agg[k] += v
                else:
                    for cls, c in v.items():
                        agg[k][cls].update(c)
        contig_style = Counter(
            'chr' if c.lower().startswith('chr') else 'bare' for c in self.records_by_chrom
        )
        try:
            size = os.path.getsize(self.path)
        except OSError:
            size = None
        report = {
            'profile_version': PROFILE_VERSION,
            'path': os.path.abspath(self.path),
            'size_bytes': size,
            'profiled_on': socket.gethostname(),
            'elapsed_s': round(elapsed, 2),
            'truncated': truncated,
            'header': {
                'fileformat': (self.meta.get('fileformat') or [None])[0],
                'reference': self.meta.get('reference', []),
                'source': self.meta.get('source', []),
                'callers': callers,
                'primary_caller': callers[0] if callers else 'unknown',
                'bcftools_norm': [v for k, vs in self.meta.items() if k.startswith('bcftools_norm') for v in vs],
                'meta_keys': sorted(k for k in self.meta if k != '_bare'),
                'format_defs': {k: {'Number': d.get('Number'), 'Type': d.get('Type')} for k, d in self.format_defs.items()},
                'info_defs_count': len(self.info_defs),
                'contig_defs_count': len(self.contig_defs),
                'samples': self.samples,
            },
            'records': {
                'n': self.n_records,
                'by_class': dict(self.records_by_class),
                'by_chrom': dict(self.records_by_chrom.most_common()),
                'contig_style': dict(contig_style),
                'unsorted': self.unsorted,
                'patterns': dict(self.row),
                'filters': dict(self.filters.most_common(TOP_N)),
                'format_strings': dict(self.format_strings.most_common(TOP_N)),
                'format_keys': dict(self.format_keys),
            },
            'violations': {
                'info_undeclared': dict(self.info_undeclared),
                'format_undeclared': dict(self.format_undeclared),
                'info_type': dict(self.info_type_violations),
                'format_type': dict(self.format_type_violations),
                'format_number': dict(self.format_number_violations),
            },
            'calls': {'all_samples': _jsonable_stats(agg), 'by_sample': samples},
            'examples': self.examples.to_dict(),
        }
        report['signature'] = signature(report)
        report['findings'] = findings(report)
        return report


def _jsonable_stats(st: dict) -> dict:
    out = {}
    for k, v in st.items():
        if isinstance(v, int):
            out[k] = v
        else:
            out[k] = {cls: {str(p): n for p, n in c.items()} for cls, c in v.items()}
    return out


def _rate(n: int, d: int) -> float:
    return n / d if d else 0.0


def _bucket(rate: float) -> str:
    if rate == 0:
        return 'none'
    if rate < 0.01:
        return '<1%'
    if rate < 0.10:
        return '1-10%'
    return '>=10%'


def signature(report: dict) -> dict:
    """The properties that decide which golden fixture a VCF needs. VCFs with equal signatures
    exercise the same code paths."""
    rec = report['records']
    calls = report['calls']['all_samples']
    pat = rec['patterns']
    ploidy_xy = {}
    for cls in ('X', 'Y'):
        c = calls['nonref_ploidy'].get(cls, {})
        ploidy_xy[cls] = sorted(int(p) for p in c if p != 'None')
    haploid_auto = '1' in calls['ploidy'].get('auto', {})
    return {
        'caller': report['header']['primary_caller'],
        'format_keys': sorted(rec['format_keys']),
        'contig_style': sorted(rec['contig_style']),
        'multiallelic': pat.get('multiallelic', 0) > 0,
        'star_allele': pat.get('star_allele', 0) > 0,
        'symbolic_allele': pat.get('symbolic_allele', 0) > 0,
        'nonref_ploidy_X': ploidy_xy['X'],
        'nonref_ploidy_Y': ploidy_xy['Y'],
        'haploid_autosome': haploid_auto,
        'phased': calls['phased'] > 0,
        'partial_calls': calls['partial_call'] > 0,
        'ad_missing_nonref': _bucket(_rate(calls['nonref_ad_missing'], calls['nonref'])),
        'pl_missing_nonref': _bucket(_rate(calls['nonref_pl_missing'], calls['nonref'])),
        'gq_missing_nonref': _bucket(_rate(calls['nonref_gq_missing'], calls['nonref'])),
        'header_violations': any(report['violations'][k] for k in ('format_type', 'format_number', 'format_undeclared', 'info_type')),
    }


def findings(report: dict) -> list[dict]:
    """Breaches of the pipeline's input assumptions. 'fail' would stop or change the
    pipeline; 'warn' needs a fixture or a decision; 'info' is context."""
    out = []
    rec = report['records']
    pat = rec['patterns']
    calls = report['calls']['all_samples']
    v = report['violations']

    def add(level, code, msg):
        out.append({'level': level, 'code': code, 'message': msg})

    if set(report['header']['callers']) & SV_CALLERS:
        add('fail', 'sv_caller', f"header names an SV caller ({report['header']['callers']}): wrong pipeline?")
    if rec['n'] == 0:
        add('fail', 'empty', 'no records')
    if rec['unsorted']:
        add('fail', 'unsorted', f"{rec['unsorted']} out-of-order records")
    if pat.get('duplicate_variant'):
        add('warn', 'duplicate_variant', f"{pat['duplicate_variant']} duplicate variants (validate_no_duplicate_variants)")
    if pat.get('multiallelic'):
        add('warn', 'multiallelic', f"{pat['multiallelic']} multi-allelic rows: input is not fully split")
    if pat.get('star_allele'):
        add('warn', 'star_allele', f"{pat['star_allele']} rows with '*' alleles")
    if pat.get('symbolic_allele'):
        add('warn', 'symbolic_allele', f"{pat['symbolic_allele']} rows with symbolic alleles (gVCF or SV records)")
    if pat.get('no_alt'):
        add('warn', 'no_alt', f"{pat['no_alt']} rows with ALT '.'")
    if pat.get('ref_not_acgtn') or pat.get('alt_not_acgtn'):
        add('warn', 'non_acgtn', 'alleles with characters other than ACGTN')
    if pat.get('lowercase_allele'):
        add('warn', 'lowercase_allele', f"{pat['lowercase_allele']} rows with lowercase alleles")
    if 'other' in rec['by_class']:
        add('info', 'other_contigs', f"{rec['by_class']['other']} records on non-standard contigs")
    if 'bare' in rec['contig_style']:
        add('warn', 'bare_contigs', 'contigs without the chr prefix')
    for k in ('format_type', 'format_number', 'info_type'):
        if v[k]:
            add('warn', f'header_{k}', f'values not matching header declarations: {v[k]}')
    if v['format_undeclared']:
        add('warn', 'format_undeclared', f"FORMAT keys not declared in the header: {sorted(v['format_undeclared'])}")
    if calls['gt_allele_out_of_range']:
        add('fail', 'gt_allele_out_of_range', f"{calls['gt_allele_out_of_range']} GT alleles beyond the ALT count")
    n = calls['nonref']
    if n:
        for key, label in (('nonref_ad_missing', 'AD missing'), ('nonref_ad_partial', 'AD partly missing'),
                           ('nonref_gq_missing', 'GQ missing'), ('nonref_pl_missing', 'PL missing')):
            if calls[key]:
                add('info' if key == 'nonref_pl_missing' else 'warn', key,
                    f'{label} on {calls[key]} of {n} non-ref calls ({_rate(calls[key], n):.2%})')
    for cls in ('X', 'Y'):
        if '1' in calls['nonref_ploidy'].get(cls, {}):
            add('info', f'haploid_{cls}', f'haploid non-ref calls on chr{cls}: needs a haploid fixture')
    if '1' in calls['ploidy'].get('auto', {}):
        add('warn', 'haploid_autosome', 'haploid calls on autosomes')
    if calls['partial_call']:
        add('info', 'partial_calls', f"{calls['partial_call']} partial calls such as ./1")
    if pat.get('biallelic_trimmable_padding'):
        add('info', 'biallelic_padding', f"{pat['biallelic_trimmable_padding']} biallelic rows keep trimmable padding (Hail keeps it too)")
    if report['truncated']:
        add('info', 'truncated', 'profile stopped at --max-records')
    return out


def profile_vcf(path: str, max_records: int = 0) -> dict:
    return VcfProfiler(path, max_records=max_records).run()


# -------------------------------------------------------------------- summary across VCFs
def _sig_key(sig: dict) -> str:
    return json.dumps(sig, sort_keys=True)


def summarize(profile_paths: list[str]) -> dict:
    groups: dict[str, dict] = {}
    finding_counts: Counter = Counter()
    errors = []
    for p in profile_paths:
        try:
            with open(p) as fh:
                rep = json.load(fh)
        except (OSError, json.JSONDecodeError) as e:
            errors.append({'profile': p, 'error': str(e)})
            continue
        if 'error' in rep:
            errors.append({'profile': p, 'error': rep['error']})
            continue
        key = _sig_key(rep['signature'])
        g = groups.setdefault(key, {'signature': rep['signature'], 'n_vcfs': 0, 'n_records': 0, 'examples': [], 'finding_codes': Counter()})
        g['n_vcfs'] += 1
        g['n_records'] += rep['records']['n']
        if len(g['examples']) < 3:
            g['examples'].append(rep['path'])
        for f in rep['findings']:
            g['finding_codes'][f"{f['level']}:{f['code']}"] += 1
            finding_counts[f"{f['level']}:{f['code']}"] += 1
    ordered = sorted(groups.values(), key=lambda g: -g['n_vcfs'])
    for i, g in enumerate(ordered, 1):
        g['group'] = i
        g['finding_codes'] = dict(g['finding_codes'])
    return {
        'n_profiles': len(profile_paths),
        'n_groups': len(ordered),
        'groups': ordered,
        'finding_counts': dict(finding_counts.most_common()),
        'errors': errors,
    }


def summary_markdown(summary: dict) -> str:
    lines = [
        f"# VCF profile summary\n",
        f"{summary['n_profiles']} profiles, {summary['n_groups']} pattern groups, {len(summary['errors'])} errors.\n",
        'Choose at least one golden fixture from each group.\n',
        '| Group | VCFs | Caller | Ploidy X / Y (non-ref) | Multi-allelic | AD missing | Phased | Partial | Header issues | Example |',
        '|---|---|---|---|---|---|---|---|---|---|',
    ]
    for g in summary['groups']:
        s = g['signature']
        lines.append(
            f"| {g['group']} | {g['n_vcfs']} | {s['caller']} | {s['nonref_ploidy_X']} / {s['nonref_ploidy_Y']} | "
            f"{'yes' if s['multiallelic'] or s['star_allele'] else 'no'} | {s['ad_missing_nonref']} | "
            f"{'yes' if s['phased'] else 'no'} | {'yes' if s['partial_calls'] else 'no'} | "
            f"{'yes' if s['header_violations'] else 'no'} | `{g['examples'][0]}` |"
        )
    lines += ['', '## Findings across all VCFs', '', '| Finding | VCFs |', '|---|---|']
    for code, n in summary['finding_counts'].items():
        lines.append(f'| `{code}` | {n} |')
    if summary['errors']:
        lines += ['', '## Errors', '']
        lines += [f"- `{e['profile']}`: {e['error']}" for e in summary['errors']]
    return '\n'.join(lines) + '\n'


def anonymise(rep: dict) -> dict:
    """Replace sample names with S1..Sn and drop example locations, so a profile can be shared."""
    names = rep['header']['samples']
    mapping = {n: f'S{i + 1}' for i, n in enumerate(names)}
    rep['header']['samples'] = [mapping[n] for n in names]
    rep['calls']['by_sample'] = {mapping.get(k, k): v for k, v in rep['calls']['by_sample'].items()}
    rep['examples'] = {k: [f'{len(v)} example(s) removed'] for k, v in rep['examples'].items()}
    rep['anonymised'] = True
    return rep


def main_profile(paths: list[str], out_dir: str | None, max_records: int, anonymise_output: bool = False) -> int:
    """Profile each VCF. Writes <out_dir>/<basename>.profile.json, or prints JSON."""
    worst = 0
    for path in paths:
        try:
            rep = profile_vcf(path, max_records=max_records)
            if anonymise_output:
                rep = anonymise(rep)
        except Exception as e:  # report and carry on: one bad file must not stop an array task
            rep = {'profile_version': PROFILE_VERSION, 'path': os.path.abspath(path), 'error': f'{type(e).__name__}: {e}'}
            worst = 1
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
            name = os.path.basename(path)
            # disambiguate identically named VCFs from different batches (stable across runs)
            tag = hashlib.sha1(os.path.abspath(path).encode()).hexdigest()[:8]
            out = os.path.join(out_dir, f'{name}.{tag}.profile.json')
            tmp = out + '.tmp'
            with open(tmp, 'w') as fh:
                json.dump(rep, fh, indent=1, sort_keys=True)
            os.replace(tmp, out)
            levels = Counter(f['level'] for f in rep.get('findings', []))
            status = rep.get('error') or f"{rep['records']['n']} records, {dict(levels)}"
            print(f'{path}\t{status}\t{out}', file=sys.stderr)
        else:
            json.dump(rep, sys.stdout, indent=1, sort_keys=True)
            sys.stdout.write('\n')
    return worst
