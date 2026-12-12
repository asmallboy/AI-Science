from pathlib import Path
import pandas as pd,numpy as np,subprocess,hashlib,concurrent.futures as cf,io,re
from astropy.io import fits
def one(r):
 k=r.dp_id
 assert re.fullmatch('ADP.[0-9T.:-]+',k)
 p=Path('/tmp/oi/'+k+'.fits')
 url='https://dataportal.eso.org/dataPortal/file/'+k
 o={'date':r.date,'id':k,'t_min':r.t_min,'t_exptime':r.t_exptime,'url':url,'cache':p.exists()}
 if not p.exists():
  q=subprocess.run(['curl','-sSL','-m','26','--max-filesize','600000','-r','0-126719',url,'-w','%{http_code}'],capture_output=True)
  o.update(status=q.stdout[-3:].decode('ascii',errors='ignore'))
  if q.returncode or not q.stdout.startswith(b'SIMPLE'):return o
  d=q.stdout[:-3]
 else:
  d=p.read_bytes();o.update(status='local')
 try:
  h=fits.Header.fromfile(io.BytesIO(d))
  o.update(sha256=hashlib.sha256(d).hexdigest())
  for kw in ('SOBJ NAME','SOBJ X','SOBJ Y','SOBJ OFFX','SOBJ OFFY','FT NAME','FT ROBJ NAME','SOBJ MAG'):
   o[kw]=h.get('ESO INS '+kw)
  for kw in ['OBJ','OBJECT','RA','DEC']:o[kw]=h.get(kw)
 except Exception as e:o['status']=str(e)[:75]
 return o
if __name__=='__main__':
 a=pd.read_csv('../long/archive.csv');q=a[a.obs_creator_did.str.contains('GR_(?:SVCD|SSVD)_.*U1234_DUAL_LO_SPL')&(a.t_min>=60676)&(a.t_exptime>=120)].copy()
 q['date']=q.obs_creator_did.str.split('_').str[3].str[:10]
 q=q.sort_values(['dataproduct_subtype','t_min']).drop_duplicates('t_min').sort_values('t_min')
 p=q.groupby('date').apply(lambda x:x.iloc[[len(x)//2]].index[0]);g=q.loc[p.values]
 with cf.ThreadPoolExecutor(4) as pool:rows=list(pool.map(one,g.itertuples()))
 z=pd.DataFrame(rows);z.to_csv('grcheck.csv',index=False);print(z.groupby(['status','cache']).size())
