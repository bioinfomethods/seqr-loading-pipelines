"""The versions that name the variant cache's two levels.

- vep_version: everything that decides VEP's raw output - the VEP config (command, env, JSON
  schema), any files the command depends on (the image, a wrapper script), and the VEP cache and
  plugin data directories.
- annotation_version: everything that decides a finished annotation row - the vep_version, the
  reference data (each dataset's export manifest), the RefSeq map, the liftover chain, whether
  HGMD is joined, and TRANSFORM_VERSION.

A version is the first 16 hex digits of a SHA-256 over a canonical JSON description of its
inputs; the description itself is kept beside the cache (version.json) so a version can be
explained later.

Inputs are fingerprinted by content where that is cheap and by name and size where it is not:
a file up to 64 MiB by its SHA-256; a larger file (an Apptainer image) by its size plus the
SHA-256 of its first and last MiB; a directory (the 34 GB VEP cache) by the relative path and
size of every file in it. Copying data elsewhere keeps the version; changing a file's size or
content (for the small files) changes it. Modification times are ignored on purpose.

TRANSFORM_VERSION is bumped by hand whenever the code changes what an annotation row holds
(vep_transform, refjoin, liftover or the row assembly). Code changes that do not change rows
keep it, and the cache stays valid. tests/test_annotation_version.py fingerprints the rows
built for the golden fixtures: it fails when they change, as a reminder to bump the constant
and then update the fingerprint.
"""

from __future__ import annotations

import hashlib
import json
import os

TRANSFORM_VERSION = 1
GENOME = 'GRCh38'
_SMALL = 64 << 20
_EDGE = 1 << 20


def _sha256_file(path: str, limit: int | None = None) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        if limit is None:
            for block in iter(lambda: fh.read(1 << 20), b''):
                h.update(block)
        else:
            h.update(fh.read(limit))
            fh.seek(max(0, os.fstat(fh.fileno()).st_size - limit))
            h.update(fh.read(limit))
    return h.hexdigest()


def fingerprint(path: str) -> dict:
    """A description of a file or directory that changes when its content does (see above)."""
    if os.path.isdir(path):
        h = hashlib.sha256()
        files = 0
        total = 0
        for root, dirs, names in os.walk(path):
            dirs.sort()
            for n in sorted(names):
                p = os.path.join(root, n)
                size = os.path.getsize(p)
                h.update(f'{os.path.relpath(p, path)}\0{size}\n'.encode())
                files += 1
                total += size
        return {'kind': 'dir', 'files': files, 'bytes': total, 'listing_sha256': h.hexdigest()}
    size = os.path.getsize(path)
    if size <= _SMALL:
        return {'kind': 'file', 'bytes': size, 'sha256': _sha256_file(path)}
    return {'kind': 'large_file', 'bytes': size, 'edges_sha256': _sha256_file(path, _EDGE)}


def _digest(description: dict) -> str:
    canonical = json.dumps(description, sort_keys=True, separators=(',', ':'))
    return hashlib.sha256(canonical.encode()).hexdigest()[:16]


def vep_version(
    config_path: str, files: list[str] = (), dirs: list[str] = (), genome: str = GENOME
) -> tuple[str, dict]:
    """(version, description) of VEP's raw output. files: whatever the config's command runs
    (image, wrapper script); dirs: VEP cache and plugin data. Each is named by its base name, so
    the same data at another path gives the same version."""
    with open(config_path) as fh:
        config = json.load(fh)
    description = {
        'level': 'vep',
        'genome': genome,
        'config': config,
        'files': {os.path.basename(os.path.normpath(p)): fingerprint(p) for p in files},
        'dirs': {os.path.basename(os.path.normpath(p)): fingerprint(p) for p in dirs},
    }
    return _digest(description), description


def reference_description(export: dict) -> dict:
    """The reference data's part: each dataset's export manifest, without the fields that do
    not change rows (export time, host, compaction layout)."""
    drop = {'exported_at', 'host', 'source', 'compacted'}
    return {name: {k: v for k, v in m.items() if k not in drop} for name, (_p, m) in sorted(export.items())}


def annotation_version(
    vep: str,
    export: dict,
    include_hgmd: bool,
    refseq_map: str | None,
    chain: str,
    genome: str = GENOME,
) -> tuple[str, dict]:
    """(version, description) of the finished annotation rows. vep: vep_version(); export:
    refjoin.find_export() of the reference data the rows are joined with."""
    description = {
        'level': 'annotation',
        'genome': genome,
        'transform_version': TRANSFORM_VERSION,
        'vep_version': vep,
        'reference': reference_description(export),
        'include_hgmd': bool(include_hgmd),
        'refseq_map': fingerprint(refseq_map) if refseq_map else None,
        'liftover_chain': fingerprint(chain),
    }
    return _digest(description), description
