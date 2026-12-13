"""Combine the private Drive observations only. Fail safely, never overwrite files."""
from pathlib import Path
import json, hashlib, sys, zipfile

def restore(folder, destination, names):
    manifest = Path(__file__).resolve().parents[1] / 'data' / 'volumes.json'
    records = json.loads(manifest.read_text())
    unknown = names - {r['volume'] for r in records}
    if unknown:
        raise ValueError(unknown)
    destination.mkdir(exist_ok=True, parents=True)
    for r in records:
        if names and r['volume'] not in names:
            continue
        dst = destination / r['name']
        if dst.name != r['name'] or dst.exists():
            raise ValueError('Unsafe output name or output exists: ' + str(dst))
        parts = []
        for part in r['parts']:
            src = folder / part['name']
            if src.name != part['name'] or src.stat().st_size != part['size']:
                raise ValueError(src)
            with src.open('rb') as f:
                if hashlib.file_digest(f, 'sha256').hexdigest() != part['sha256']:
                    raise ValueError('Invalid part: ' + src.name)
            parts.append(src)
        temp = dst.with_suffix('.partial')
        digest = hashlib.sha256()
        with temp.open('xb') as out:
            for part in parts:
                with part.open('rb') as src:
                    for block in iter(lambda: src.read(2**20), b''):
                        digest.update(block)
                        out.write(block)
        if temp.stat().st_size != r['size'] or digest.hexdigest() != r['sha256']:
            raise ValueError('Invalid volume: ' + r['name'])
        with zipfile.ZipFile(temp) as z:
            if len(z.infolist()) != r['files'] or sum(v.file_size for v in z.infolist()) != r['raw_bytes']:
                raise ValueError('File count or uncompressed size mismatch')
            if z.testzip() is not None:
                raise ValueError('Invalid ZIP CRC')
        # Link only on success, without replacing an existing archive.
        dst.hardlink_to(temp)
        temp.unlink()
        print('Verified', dst.name, r['files'], 'archive products')

if __name__ == '__main__':
    if len(sys.argv)<3:
        raise SystemExit('python restore.py PARTS_DIRECTORY OUTPUT_DIRECTORY [VOLUME ...]')
    restore(Path(sys.argv[1]),Path(sys.argv[2]),set(sys.argv[3:]))
