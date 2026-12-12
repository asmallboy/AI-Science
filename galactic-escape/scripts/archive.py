"""Immutable downloads, append-only audit trail and replay for public GET requests."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
import os
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'raw-data'
LOG = ROOT / 'manifests' / 'requests.jsonl'
lock = Lock()
def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def record(row):
    with lock, LOG.open('a') as out:
        out.write(json.dumps(row, ensure_ascii=False)+'\n')

def get(key, url, timeout=45, limit=150_000_000):
    dest = RAW / key
    if dest.exists():
        return dest
    dest.parent.mkdir(exist_ok=True, parents=True)
    part = dest.with_suffix(dest.suffix+'.part')
    offset = part.stat().st_size if part.exists() else 0
    headers = {'Accept-Encoding':'identity'}
    if offset:
        headers['Range']=f'bytes={offset}-'
    info = dict(file=key,url=url,start=timestamp())
    count=0
    try:
        with requests.get(url, headers=headers, stream=True, timeout=(12,timeout)) as r:
            info.update(status=r.status_code, date=r.headers.get('Date'),type=r.headers.get('Content-Type'))
            if not r.ok:
                reason = next(r.iter_content(500),b'').decode(errors='replace')
                count=len(reason.encode())
                raise ValueError(f'{r.status_code} {reason[:300]}')
            if r.status_code==206 and not r.headers['Content-Range'].startswith(f'bytes {offset}-'):
                raise ValueError('unexpected byte range')
            if int(r.headers.get('Content-Length',0))>limit:
                raise ValueError('size budget exceeded')
            with part.open('ab' if r.status_code==206 else 'wb') as f:
                for block in r.iter_content(1024*256):
                    count+=len(block)
                    f.write(block)
                    if count>limit:
                        raise ValueError('size budget exceeded in stream')
            if r.status_code==206 and part.stat().st_size!=int(r.headers['Content-Range'].split('/')[-1]):
                raise ValueError('partial response')
            if dest.suffix=='.csv':
                with part.open('rb') as f:
                    body=f.read(800)
                if b'QUERY_STATUS' in body or b'<html' in body.lower() or b'<?xml' in body:
                    raise ValueError('non-CSV: '+str(body[-330:]))
            if dest.suffix=='.fits':
                with part.open('rb') as f:
                    if f.read(6)!=b'SIMPLE' or part.stat().st_size%2880:
                        raise ValueError('invalid FITS header or length')
            info.update(bytes=part.stat().st_size,sha256=digest(part))
            os.replace(part,dest)
            print(key, info['bytes'],flush=True)
            return dest
    except Exception as exc:
        info['error']=str(exc)[:500]
        print(key,info['error'][:120],flush=True)
    finally:
        info.update(end=timestamp(),received=count)
        record(info)

def batch(urls,workers=5,**kwargs):
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(lambda item:get(*item,**kwargs),urls.items()))

def manifest(replay=False):
    entries=[json.loads(line) for line in LOG.read_text().splitlines() if line.strip()]
    rows=[e for e in entries if 'sha256' in e]
    for e in rows:
        f=RAW/e['file']
        if replay and not f.exists():
            get(e['file'],e['url'],timeout=240,limit=max(150_000_000,e['bytes']+1024))
        if not f.exists() or digest(f)!=e['sha256']:
            raise ValueError(str(f)+' absent or digest mismatch')
    with (ROOT/'manifests'/'sources.csv').open('w') as out:
        w=csv.DictWriter(out,['file','url','start','end','date','bytes','sha256','type'],extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    print('verified',len(rows),sum(e['bytes'] for e in rows),'errors',len(entries)-len(rows))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--restore',action='store_true')
    manifest(p.parse_args().restore)
