import os
from pathlib import Path
import pandas as pd,numpy as np,subprocess,sys
import concurrent.futures as cf
dat=Path(os.environ.get('GCDIR','/tmp/nirc'));dat.mkdir(exist_ok=True)
def koatab():
 a=pd.read_csv("koagc.csv")
 a['date']=a.koaid.str[3:11]
 a['source']='Keck'
 a['url']='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?filehand='+a.filehand
 a['id']=a.koaid
 a['sep']=np.hypot((a.ra-266.416833)*.875,a.dec+29.00781)*3600
 return a[(a['filter']=='Kp + clear') & (a.sep<8)&a.object.fillna('').str.contains('^GC|sgr|galcen|isoplanatic',case=False)]
def select(a,limit):
 out=[]
 for d,g in a.groupby('date'):
  if len(g)<2:continue
  if len(g)>limit:g=g.iloc[np.linspace(0,len(g)-1,limit).round().astype(int)]
  out.append(g)
 return pd.concat(out)
def fetch(r):
 key=r['id'];f=dat/key
 if f.exists() and f.stat().st_size>50000:return True
 t=f.with_suffix(f.suffix+'.tmp')
 ret=subprocess.run(['curl','-LsSf','--max-time','55','--retry','1',r['url'],'-o',str(t)],capture_output=True)
 if ret.returncode or t.stat().st_size<50000:
  print('failed',key,ret.stderr[:120],flush=True);return False
 t.replace(f);return True
def run(a):
 with cf.ThreadPoolExecutor(4) as pool:
  for date,g in a.groupby('date'):
   print(date,len(g),sum(pool.map(fetch,g.to_dict('records'))),flush=True)
if __name__=='__main__':
 a=select(koatab(),int(sys.argv[1]));print(len(a),a.date.nunique(),flush=True)
 a.to_csv('initial_k.csv',index=False)
 run(a)
