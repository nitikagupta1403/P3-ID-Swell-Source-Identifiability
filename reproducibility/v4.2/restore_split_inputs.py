"""Restore two byte-exact frozen input archives from GitHub-transfer parts.

Run with Python 3 from any directory; files resolve relative to this script.
No scientific computation or decompression is performed.
"""
import hashlib
import json
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parent

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda: source.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def restore(root):
    for record in json.loads((root / 'split_input_manifest.json').read_text()):
        target = root / record['target']
        if target.exists():
            if target.stat().st_size != record['size'] or digest(target) != record['sha256']:
                raise RuntimeError(f'Refusing to overwrite non-matching file: {target}')
            print(f'Already verified: {target.name}')
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(prefix=target.name + '.', dir=target.parent)
        tmp = Path(tmp_name)
        try:
            with os.fdopen(fd, 'wb') as out:
                for part in record['parts']:
                    file = root / part['path']
                    if file.stat().st_size != part['size'] or digest(file) != part['sha256']:
                        raise RuntimeError(f'Part failed verification: {file}')
                    with file.open('rb') as src:
                        for block in iter(lambda: src.read(1024 * 1024), b''):
                            out.write(block)
            if tmp.stat().st_size != record['size'] or digest(tmp) != record['sha256']:
                raise RuntimeError(f'Restored file failed verification: {target}')
            # Hard link avoids overwriting an existing file even in a concurrent restore.
            os.link(tmp, target)
            print(f'Restored and verified: {target.name}')
        finally:
            tmp.unlink(missing_ok=True)

if __name__ == '__main__':
    restore(ROOT)
