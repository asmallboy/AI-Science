"""Derive bad columns only from full detector readout. Interpolate horizontally & repeat same fit. A control later keeps only files with no affected column within 500 mas."""
from select_more import *
import register as reg,prepare,combine
import hashlib,time
from scipy import ndimage as ndi
def fill(h):
 f=h.copy()
 mask=np.zeros(h.shape,bool)
 for sl in [slice(None,len(f)//2),slice(len(f)//2,None)]:
  arr=f[sl];bad=np.mean(arr==0,axis=0)>.9
  col=np.arange(len(bad));li=col[bad];base=col[~bad]
  if not len(li):continue
  left=np.interp(li,base,base,left=base[0],right=base[-1])
  j=np.searchsorted(base,li)
  l=base[np.maximum(j-1,0)];r=base[np.minimum(j,len(base)-1)]
  w=(li-l)/np.maximum(1,r-l)
  arr[:,li]=(1-w)*arr[:,l]+w*arr[:,r]
  mask[sl,:]=bad[None,:]
 return f,mask
def apply(r):
 u=r['id'];a,q=reg.read(u)
 y,bad=fill(a)
 key=r['source']+str(r['date'])+'_'+r['band']
 o=dict(id=u,key=key,date=r['date'],band=r['band'],ok=False,h1=int(bad[50].sum()),h2=int(bad[-50].sum()))
 r2=reg.align(y,reg.epoch(r['date']),q)
 if r2 is None:return o
 r2.update(id=u,date=r['date'],nx=a.shape[1],ny=a.shape[0],source='NACO')
 o.update(r2)
 x0,y0=round(r2['x']),round(r2['y'])
 p=bad[max(y0-39,0):y0+40,max(x0-39,0):x0+40]
 o['fraction']=p.mean() if p.size else 1.
 original=prepare.read
 prepare.dest=Path('filled')
 prepare.read=lambda k:(y,q)
 try:
  if prepare.grab(r2):
   o['ok']=True
   m=np.load('filled/'+u+'.npz')
   assert str(m['sha256'])==r['sha256']
   if key=='NACO20190420_Ks' and o['fraction']>.3:
    bx=slice(x0-78,x0+79);by=slice(y0-78,y0+79)
    np.savez_compressed('filled/'+u+'_before.npz',original=a[by,bx],filled=y[by,bx],bad=bad[by,bx])
 finally:prepare.read=original
 return o
def imgstack(df):
 combine.dest=Path('filled');prepare.dest=Path('filled')
 for root,tab in [('fixed',df[df.ok]),('intact',df[df.ok&(df.fraction==0)])]:
  for k,g in tab.groupby('key'):
   if len(g)<4:continue
   path=Path(root)/(k+'.npz')
   gg=g.sort_values('id')
   if path.exists() and np.array_equal(np.load(path)['ids'],gg.id.values):continue
   s=combine.make(gg)
   if s:np.savez_compressed(path,**s);print(root,k,len(g),round(float(s['fwhm']),2),flush=True)
def main():
 a=pd.concat([old,pd.read_csv('archive2.csv'),pd.read_csv('archive3.csv')],ignore_index=True)
 a=a[(a.source=='NACO')&(a.date>=20150101)&a.band.isin(['Ks','H'])].copy()
 a['key']=a.source+a.date.astype(str)+'_'+a.band
 a=a[a.key.map(a.key.value_counts())>=4].sort_values('date',ascending=False)
 assert a.id.nunique()==len(a) and not a.sha256.isna().any()
 print('files',len(a),flush=True)
 seen=pd.read_csv('redo.csv').to_dict('records') if Path('redo.csv').exists() else []
 known=set(r['id'] for r in seen)
 tasks=a[~a.id.isin(known)].to_dict('records')
 with cf.ProcessPoolExecutor(3) as pool:
  for i,r in enumerate(pool.map(apply,tasks)):
   seen.append(r)
   if i%15==0:
    pd.DataFrame(seen).to_csv('redo.csv',index=False);print(len(seen),sum(s['ok'] for s in seen),flush=True)
    if i%75==0 and i>0:imgstack(pd.DataFrame(seen))
 df=pd.DataFrame(seen);df.to_csv('redo.csv',index=False)
 imgstack(df)
 a[['id','key','date','band','url','prog_id','sha256']].to_csv('all_naco.csv',index=False)
if __name__=='__main__':main()
