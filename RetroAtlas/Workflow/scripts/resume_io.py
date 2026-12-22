"""Atomic, input-bound checkpoints kept outside Snakemake output directories."""
import hashlib
import json
import os
from pathlib import Path
import tempfile


def file_identity(path, content=False):
    p = Path(path).resolve()
    st = p.stat()
    result = dict(path=str(p), size=st.st_size, mtime_ns=st.st_mtime_ns)
    if content:
        result['sha256'] = checksum(p)
    return result


def checksum(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def atomic_json(path, value):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=p.name + '.', suffix='.tmp', dir=p.parent)
    try:
        with os.fdopen(fd, 'w') as handle:
            json.dump(value, handle, sort_keys=True)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, p)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def read_json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def write_if_changed(path, text):
    p = Path(path)
    if p.exists() and p.read_text() == text:
        return
    p.write_text(text)
