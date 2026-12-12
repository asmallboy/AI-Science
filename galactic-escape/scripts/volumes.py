"""Split large originals into independently verifiable 90 MiB transport parts."""
from pathlib import Path
from scripts.archive import ROOT,RAW,digest
import csv
import sys
def divide(out):
    out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for f in sorted([*RAW.glob('roman/*_cal.asdf'),*RAW.glob('hst/j*fits'),*RAW.glob('jwst/*fits')]):
        whole=digest(f)
        with f.open('rb') as stream:
            i=0
            while data:=stream.read(90*1024**2):
                i+=1
                part=out/(f.name+f'.{i:03d}')
                part.write_bytes(data)
                rows.append([part.name,len(data),digest(part),str(f.relative_to(ROOT)),whole])
    with (ROOT/'manifests/volumes.csv').open('w') as fp:
        w=csv.writer(fp)
        w.writerow(['piece','bytes','sha256','original','original_sha256'])
        w.writerows(rows)
def join(out):
    with (ROOT/'manifests/volumes.csv').open() as fp:
        rows=list(csv.DictReader(fp))
    for name in sorted({r['original'] for r in rows}):
        target=ROOT/name
        chunks=[r for r in rows if r['original']==name]
        if not target.exists():
            target.parent.mkdir(exist_ok=True,parents=True)
            temp=target.with_suffix(target.suffix+'.assembling')
            with temp.open('wb') as stream:
                for row in chunks:
                    p=out/row['piece']
                    if digest(p)!=row['sha256']: raise ValueError(p)
                    stream.write(p.read_bytes())
            if digest(temp)!=chunks[0]['original_sha256']: raise ValueError(temp)
            temp.rename(target)
        if digest(target)!=chunks[0]['original_sha256']: raise ValueError(target)
        print('verified',name)
if __name__=='__main__':
    {'split':divide,'join':join}[sys.argv[1]](Path(sys.argv[2]))
