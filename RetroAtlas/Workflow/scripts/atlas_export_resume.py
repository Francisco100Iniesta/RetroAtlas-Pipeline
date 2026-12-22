"""Durable window-export checkpoints; rendering changes do not invalidate them."""
import csv
import fcntl
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path

SCHEMA = 2
FILES = {'catalog': 'catalog.rds', 'records': 'records.tsv', 'sources': 'sources.tsv'}


def identity(path, relative_to=None):
    path = Path(path).resolve()
    st = path.stat()
    # Content identities work across mounts with different timestamp precision
    # and survive Snakemake touching outputs. Stream large files with bounded RAM.
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    after = path.stat()
    if (st.st_size, st.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise OSError('File changed while computing Atlas identity: ' + str(path))
    result = dict(size=st.st_size, sha256=digest.hexdigest())
    if relative_to is not None:
        result['path'] = os.path.relpath(path, relative_to)
    return result


def signature(spec, originals, prepared, normalizer, par=None):
    """Use original inputs, not disposable normalized VCFs or rendered outputs."""
    private = Path(spec['private'])
    prepared = Path(prepared)
    with (prepared / 'samples.tsv').open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    paths = [spec['internal'], spec['catalog'], spec['mapping'], prepared / 'samples.tsv']
    for row in rows:
        paths.extend([row['quality_regions'], prepared / (row['sample_id'] + '.mapping.tsv')])
    for caller in sorted(originals):
        paths.extend(originals[caller])
    for sources in spec['sources'].values():
        paths.extend(s['path'] for s in sources if s['source'] == 'rescue')
    # Manifest paths can use a different mount prefix during an explicit refresh.
    for old, new in spec.get('path_maps', []):
        paths = [new + str(p)[len(old):] if str(p).startswith(old) else p for p in paths]
    inputs = [identity(p, private) for p in paths]
    code = [spec[k] for k in ('module', 'engine', 'sex_module', 'helpers')] + [normalizer]
    if par is not None:
        code.append(par)
    code_hashes = {os.path.relpath(p, private): hashlib.sha256(Path(p).read_bytes()).hexdigest()
                   for p in code}
    keys = ('assembly', 'min_depth', 'upper_ratio', 'min_svlen', 'primary_support', 'rescue_support')
    settings = {k: v for k, v in spec['settings'].items() if k != 'workers'}
    payload = dict(schema=SCHEMA, inputs=inputs, code=code_hashes,
                   settings=settings, parameters={k: spec[k] for k in keys})
    key = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    return key, payload


def cache_dir(private, key):
    return Path(private) / 'resume_PRIVATE' / 'export' / key


def load_cache(private, key):
    directory = cache_dir(private, key)
    try:
        meta = json.loads((directory / 'complete.json').read_text())
        if meta['schema'] != SCHEMA or meta['key'] != key:
            return None
        for name in FILES.values():
            if identity(directory / name) != meta['files'][name]:
                return None
        return {key: str(directory / name) for key, name in FILES.items()}
    except (OSError, ValueError, KeyError, TypeError):
        return None


def atomic_copy(source, destination):
    """Independent atomic snapshot: reflink when supported, otherwise copy."""
    source, destination = Path(source), Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.' + destination.name + '.', dir=destination.parent)
    os.close(fd)
    try:
        try:
            with source.open('rb') as src, open(temporary, 'wb') as dst:
                fcntl.ioctl(dst.fileno(), 0x40049409, src.fileno())  # Linux FICLONE
        except OSError:
            shutil.copyfile(source, temporary)
        with open(temporary, 'rb') as handle:
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def publish_cache(spec, key, payload):
    directory = cache_dir(spec['private'], key)
    directory.mkdir(parents=True, exist_ok=True)
    paths = dict(catalog=Path(spec['public']) / 'Atlas_merge.rds',
                 records=Path(spec['private']) / 'window_evidence_PRIVATE.tsv',
                 sources=Path(spec['private']) / 'window_sources_PRIVATE.tsv')
    # Publish completion last. A failed/interrupted export cannot become reusable.
    marker = directory / 'complete.json'
    marker.unlink(missing_ok=True)
    for kind, filename in FILES.items():
        atomic_copy(paths[kind], directory / filename)
    meta = dict(schema=SCHEMA, key=key, signature=payload,
                files={name: identity(directory / name) for name in FILES.values()})
    fd, temp = tempfile.mkstemp(prefix='.complete.', dir=directory)
    try:
        with os.fdopen(fd, 'w') as handle:
            json.dump(meta, handle, sort_keys=True)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp, marker)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)


def restore_evidence(spec, cache):
    for kind, filename in [('records', 'window_evidence_PRIVATE.tsv'),
                           ('sources', 'window_sources_PRIVATE.tsv')]:
        atomic_copy(cache[kind], Path(spec['private']) / filename)
    spec['window_reuse_catalog'] = cache['catalog']
