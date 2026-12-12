from extra import get,run
from inv import *
def select():
 a=getkeck()
 done=pd.read_csv('input11.csv')
 b=a[(a.date==20200731)&(a.source=='OI')&(a.elaptime>=10)&(a.band.isin(['Kp','Hbb']))&(~a.id.isin(done.id))&a.object.eq('GC')].drop_duplicates('id').sort_values('id')
 b=b[['source','id','date','band','url','sep']]
 assert not b.id.isin(existing).any()
 b.to_csv('heldlist.csv',index=False);print(b.groupby('band').size(),flush=True)
 return b
if __name__=='__main__':
 b=select()
 for band in ['Kp','Hbb']:
  g=b[b.band==band]
  if len(g):run(g,'hold'+band)
