from pathlib import Path
import pandas as pd,numpy as np
def assess(a,rl,r):
 a=a[a.repeat&(a.off==0)].copy()
 idx=['key','inst','tag','m']
 a=a.set_index(idx).sort_index();r=r.set_index(idx).sort_index()
 assert a.index.is_unique and r.index.is_unique
 assert set(a[~(a.ok1&a.ok2)].index)==set(r.index)
 a['retry']=False
 if len(r):a.loc[r.index,'retry']=True
 a['okold']=a.ok1&a.ok2
 a['oldpass']=a.passcheck
 a.update(r)
 a['ok']=a.ok1&a.ok2
 a=a.reset_index()
 a['E']=(a.e1+a.e2)/2;a['Nfit']=(a.n1+a.n2)/2
 h=a.groupby(['key','inst','date','band','tag','trained','new','fresh','N']).agg(models=('passcheck','sum'),converged=('ok','sum'),original=('oldpass','sum'),converged0=('okold','sum'),retried=('retry','sum'),max_offset=('d1','max'),E=('E','median'),North=('Nfit','median')).reset_index()
 v=rl[(rl.off==0)&rl.step.isin([10,25,50])].copy()
 z=v.groupby(['key','inst','tag','step']).agg({'dist':'max','px':np.ptp,'py':np.ptp,'half':'size'}).reset_index()
 z=z[z['half']==2].copy();z['split']=np.hypot(z.px,z.py);z['ok']=(z.dist<=12)&(z.split<=8)
 for s in [10,25,50]:
  q=z[z.step==s][['key','inst','tag','ok','dist','split']].rename(columns={k:k+str(s) for k in ['ok','dist','split']})
  h=h.merge(q,on=['key','inst','tag'],validate='1:1')
 h['rlpass']=h.ok25&h.ok50;h['allpass']=h.rlpass&(h.models==2)
 return h,a
def compileall(extra=True):
 a=pd.read_csv('results.csv.gz');rl=pd.read_csv('blind.csv.gz');r=pd.read_csv('retry.csv')
 if extra:
  a=pd.concat([a,pd.read_csv('hr.csv')]);r=pd.concat([r,pd.read_csv('ht.csv')]);rl=pd.concat([rl,pd.read_csv('hb.csv')])
 return assess(a,rl,r)
if __name__=='__main__':
 h,a=compileall()
 h=h.drop(columns='max_offset')
 assert len(h)==366
 for df,name in [(h,'review.csv'),(a,'central.csv.gz')]:df.to_csv(name,index=False,float_format='%.9g')
 for tag,g in h.groupby('tag'):
  print(tag,len(g),g.date.nunique(),g[g.converged==2].date.nunique(),g[g.models==2].date.nunique(),g[g.rlpass].date.nunique(),g[g.allpass].date.nunique())
  if tag!='T02': print(g[(g.models==2)|(g.rlpass)][['key','converged','models','rlpass','trained']].to_string(index=False))
 print(h[h.key.str.contains('hold')][['tag','key','converged','models','dist25','split25','dist50','split50','rlpass']].round(2).to_string(index=False))
