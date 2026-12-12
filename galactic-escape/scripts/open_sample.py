"""Re-query anonymous public service for the open controls and aggregate sample.
The archived TOP results need the original private snapshot for an exact replay.
"""
from scripts.archive import ROOT, RAW, get,digest
import csv
def run():
    for d in ['raw-data','processed-data','candidates','validation','manifests']:
        (ROOT/d).mkdir(exist_ok=True)
    rows=list(csv.DictReader((ROOT/'manifests/open-sources.csv').open()))
    for r in rows:
        name=r['file']
        if not name.startswith('tap/') or 'roman' in name: continue
        path=get(name,r['url'],timeout=180)
        if not path:raise RuntimeError('archive unavailable for '+name)
        print(name,'exact' if digest(path)==r['sha256'] else 'CHANGED: treat this as a new sample')
if __name__=='__main__':run()
