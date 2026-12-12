"""Archive small raw products separately. Read-only verification after extraction."""
from pathlib import Path
from scripts.archive import ROOT, RAW, digest
from zipfile import ZipFile,ZIP_DEFLATED
import csv,sys
def pack(out):
    out.mkdir(parents=True,exist_ok=True)
    big={r['original'] for r in csv.DictReader((ROOT/'manifests/volumes.csv').open())}
    batches=[[]]
    length=0
    for f in sorted(RAW.rglob('*')):
        if f.is_file() and str(f.relative_to(ROOT)) not in big:
            size=f.stat().st_size
            if length+size>90*2**20:
                batches.append([])
                length=0
            batches[-1].append(f)
            length+=size
    with (ROOT/'manifests/bundles.csv').open('w') as outcsv:
        rows=csv.writer(outcsv)
        rows.writerow(['piece','bytes','sha256','files'])
        for i,group in enumerate(batches):
            path=out/f'archives-{i+1:02}.zip'
            with ZipFile(path,'w',compression=ZIP_DEFLATED,compresslevel=3) as z:
                for p in group:
                    z.write(p,p.relative_to(ROOT))
            with ZipFile(path) as z:
                assert z.testzip() is None
            rows.writerow([path.name,path.stat().st_size,digest(path),len(group)])
            print(path,len(group),path.stat().st_size)
def restore(out):
    from scripts.volumes import join
    from scripts.archive import manifest
    for r in csv.DictReader((ROOT/'manifests/bundles.csv').open()):
        path=out/r['piece']
        if digest(path)!=r['sha256']: raise ValueError(path)
        with ZipFile(path) as z:
            for name in z.namelist():
                if not (ROOT/name).resolve().is_relative_to(RAW): raise ValueError(name)
                if not (ROOT/name).exists(): z.extract(name,ROOT)
    join(out)
    manifest()
if __name__=='__main__':
    {'pack':pack,'restore':restore}[sys.argv[1]](Path(sys.argv[2]))
