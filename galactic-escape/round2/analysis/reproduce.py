"""Validate the public aggregates offline. Python 3.11+, standard library only."""
import csv, hashlib, json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
def table(name):
    with (ROOT / 'data' / name).open(encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src))

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def verify_files():
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        f = (ROOT / name).resolve()
        require(f.is_relative_to(ROOT), name)
        with f.open('rb') as src:
            require(hashlib.file_digest(src, 'sha256').hexdigest() == digest, name)

def main():
    verify_files()
    coverage = table('coverage.csv')
    seen = set()
    sizes = Counter()
    for r in coverage:
        k = (r['origin'], int(r['pix']))
        require(k not in seen and float(r['fraction']) == 1 and r['retrieved'] == 'True', k)
        seen.add(k)
        sizes[k[0]] += int(r['rows'])
    require(seen == {(t, i) for t in ('new5', 'new6', 'blue5') for i in range(48)}, 'footprint')
    require(sum(sizes.values()) == 8967, 'query totals')
    print('Queries (before removing overlaps)', dict(sizes))
    injections = table('injections.csv')
    keys = {(r['case'], float(r['mag']), int(float(r['rate']))) for r in injections}
    require(len(keys) == len(injections) == 288, 'trial strata')
    for r in injections:
        for k in ['old', 'wide']:
            chain = list(map(int, [r['n'],r['covered'],r['both'],r[k+'2'],r[k+'3'],r[k+'4']]))
            require(chain == sorted(chain, reverse=True) and chain[-1] >= 0, 'invalid counts')
        require(int(r['old4']) <= int(r['wide4']), 'nested windows')
    totals = {k: sum(int(r[k]) for r in injections) for k in ('n','covered','old4','wide4','wrong4')}
    require(totals['n'] == 2282688 and totals['covered'] == 2197794, 'injection totals')
    require(totals['wide4']==532577 and totals['old4']==227622, 'recovered totals')
    print('Synthetic injections', totals)
    ref = next(r for r in injections if r['case']=='field' and float(r['mag'])==23.5 and float(r['rate'])==30)
    for k in ['old4','wide4']:
        n, m = int(ref[k]), int(ref['covered'])
        print('23.5 mag / 30 mas yr^-1', k, n, '/', m, f'{n/m:.4%}')
    for r in table('angle-summary.csv'):
        require(abs(float(r['ge_3_p0'])-float(r['ge_3_p1'])) < .0002, 'orientation quadrature')
        print('Irrgang',r['model'],'sigma',r['sigma'],'P(N>=observed)',r['ge_actual_p'])
    for col in ['full','floor','rvs','steady']:
        counts = [int(r[col]) for r in table('thresholds.csv')]
        require(counts==sorted(counts,reverse=True), col)
    for row in table('thresholds.csv'):
        require(int(row['steady'])<=int(row['rvs'])<=int(row['full']), row)
    volumes = json.loads((ROOT/'data'/'volumes.json').read_text())
    require({v['volume'] for v in volumes}=={'hst','images','spectra-plates','sky'}, 'archives')
    for v in volumes:
        require(sum(p['size'] for p in v['parts'])==v['size'], v['name'])
        for i, p in enumerate(v['parts'], start=1):
            require(p['name']==v['name']+f'.{i:03d}', 'sequence')
    print('Archive manifest', sum(v['files'] for v in volumes), 'products',
          sum(v['size'] for v in volumes), 'bytes compressed')
    print('Aggregate and file checks passed.')

if __name__ == '__main__':
    main()
