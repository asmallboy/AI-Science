from sources import *
import re,glob
def run():
 a=pd.read_csv('../long/archive.csv');a=a[a.obs_creator_did.str.contains('GR_(?:SVCD|SSVD)_.*U1234_DUAL_LO_SPL')]
 rows=[]
 for r in a.itertuples():
  p=Path('/tmp/oi/'+r.dp_id+'.fits')
  if not p.exists():continue
  with open(p,'rb') as f:h=f.read(290000)
  def val(k):
   u=re.search(rb'HIERARCH ESO INS SOBJ '+k.encode()+rb'\s*=\s*([^/]+?)(?: /| +HIERARCH)',h)
   if u is None:return None
   return u[1].decode().strip().strip("'").strip()
  name=val('NAME')
  if name and name.upper().replace(' ','') in ('SGRA','SGRA*','SAGRA','SAGRA*'):
   try:x,y,X,Y=map(lambda k:float(val(k)),['OFFX','OFFY','X','Y'])
   except:continue
   t=2000+(r.t_min-51544.5)/365.25
   if not (abs((X-x)+903-9.8*(t-2025.36))<25 and abs((Y-y)+659+6.7*(t-2025.36))<25):continue
   rows.append(dict(id=r.dp_id,t=t,mjd=r.t_min,day=r.obs_creator_did.split('_')[3][:10],name=name,offx=x,offy=y,refx=X-x,refy=Y-y))
 q=pd.DataFrame(rows).drop_duplicates('mjd')
 for tag in train:
  q[tag]=abs(pos(tag,q.t.to_numpy())-(q.offx+1j*q.offy))
  print(tag,q.nsmallest(1,tag)[['day','offx','offy',tag]].to_string(index=False))
 print(q.groupby(q.day.str[:4]).agg({'id':'size','day':'nunique','M07':'min','T01':'min'}))
 q.to_csv('gfields.csv.gz',index=False,float_format='%.10f')
if __name__=='__main__':run()
