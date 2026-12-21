#!/usr/bin/env python3
"""A stand-in for the VEP command, for parity runs where real VEP cannot run.

Used as the `command` of a Hail VEP config (and of vep_runner): reads the VCF that the caller
writes on stdin and prints one VEP JSON record per variant line, as `vep --json` does. Each
record comes from a fixture of VEP output, keyed by the fixture's own `input` VCF line
(only CHROM, POS, REF and ALT are matched); `input` is then replaced by the line actually
received, which is what real VEP echoes back. Variants missing from the fixture get the
DEFAULT record (intergenic, no consequences).

    fake_vep.py FIXTURE.jsonl [CAPTURE_FILE]

CAPTURE_FILE, if given, receives a copy of stdin: the exact input the caller gave VEP.
Header lines (#...) are not echoed, as with real VEP.
"""

from __future__ import annotations

import json
import sys

DEFAULT = {'most_severe_consequence': 'intergenic_variant', 'intergenic_consequences': [{'consequence_terms': ['intergenic_variant']}]}


def _key(line: str) -> tuple:
    f = line.rstrip('\n').split('\t')
    return f[0], f[1], f[3], f[4]


def main() -> int:
    fixture = {}
    with open(sys.argv[1]) as fh:
        for raw in fh:
            if raw.strip():
                rec = json.loads(raw)
                fixture[_key(rec['input'])] = rec
    capture = open(sys.argv[2], 'a') if len(sys.argv) > 2 else None  # noqa: SIM115
    try:
        for line in sys.stdin:
            if capture:
                capture.write(line)
            if line.startswith('#') or not line.strip():
                continue
            rec = dict(fixture.get(_key(line), DEFAULT))
            rec['input'] = line.rstrip('\n')
            sys.stdout.write(json.dumps(rec) + '\n')
    finally:
        if capture:
            capture.close()
    return 0


if __name__ == '__main__':
    sys.exit(main())
