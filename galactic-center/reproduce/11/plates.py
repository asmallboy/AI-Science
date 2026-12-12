from sources import *
from scipy import ndimage as ndi
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
roots=[Path(v) for v in ('../archive/crops','../deep/crops','../follow2026/imaging/crops','../m07/crops','../focus/crops','../follow2026/hold/crops','../follow2026/hold','../reopen/crops')]
filemap={i.name[:-4]:i for root in roots for i in root.glob('*.npz')}
def allfiles():
 a=pd.concat([pd.read_csv(k+'.csv').assign(batch=k) for k in ['new','oiKp','oiHbb']])
 a=a.sort_values('ok').drop_duplicates('id',keep='last')
 assert not a.sha256.isin(F.sha256).any()
 a.loc[a.id.str.endswith('_unp.fits'),'status']='same 2 s exposure, FRAMENO 32, separate reads in extension 1'
 a['old_date']=a.date.isin(G.date)
 a['in_stack']=a.ok&(a.groupby(['date','band']).ok.transform('sum')>=4)
 assert a[a.ok].sha256.is_unique and a[a.ok].pixels.is_unique
 a.to_csv('input11.csv',index=False)
 return a
def jobs():
 a=allfiles()
 todo=[]
 for (d,b,src),g in a[a.in_stack|((a.date==20250518)&a.ok)].sort_values('id').groupby(['date','band','source']):
  name=g.batch.iloc[0]+str(d)
  if d==20250518:name='may25'
  todo.append((str(d)+'_'+b+'_new',d,b,src,len(g),name,None))
 u=G[(G.fwhm<=65)&G.band.isin(['Kp','Ks','BrGamma','H'])].merge(F,on='key')
 rows=[]
 for (d,b,src),g in u[u.id.isin(filemap)].sort_values('id').groupby(['date','band','inst']):
  if len(g)<8:continue
  todo.append((str(d)+'_'+b+'_old',d,b,src,len(g),None,g[['id','sha256']].values))
  g=g.copy();g['half']=np.where(np.arange(len(g))<(len(g)+1)//2,1,2);rows.append(g)
 pd.concat(rows)[['id','key','sha256','half','url']].to_csv('oldinputs.csv.gz',index=False)
 return todo
def load(job):
 *_,name,entries=job
 if name is not None:return np.load(name+'.npz')['im'].astype(float)
 frames=[]
 for k,h in entries:
  with np.load(filemap[k]) as a:
   assert str(a['sha256'])==h
   frames.append(a['im'])
 return np.stack([np.nanmedian(seg,axis=0) for seg in np.array_split(np.array(frames),2)]).astype(float)
def refpsf(im,t):
 c=field(t);j,i=np.indices((25,25));g=i-12+1j*(j-12);r=abs(g)
 refs=[];st=[];flux=[]
 for name,v in c.sort_values('K').iterrows():
  z=v.pos;K=v.K.real
  if not (12.4<=K<15.7 and 460<abs(z)<995):continue
  if np.sum(abs(c.pos-z)<83)>1:continue
  pix=115+115j+z/10+g
  a=ndi.map_coordinates(im,[pix.imag,pix.real],order=1,cval=np.nan)
  if not np.isfinite(a).all():continue
  bg=np.median(a[(r>=8)&(r<=11)])
  a-=bg
  if a[12,12]<.04:continue
  def fun(x):
   u=g[mask]-complex(x[0],x[1])
   return (a[mask]-(x[2]*np.exp(-.5*(abs(u)/x[3])**2)+x[4]))/a[12,12]
  mask=r<5.8
  x=least_squares(fun,[0,0,a[12,12],2.4,0],method='lm',max_nfev=28).x
  if np.hypot(x[0],x[1])>1.55 or not (1.3<x[3]<4.8):continue
  p=pix+x[0]+1j*x[1]
  w=ndi.map_coordinates(im,[p.imag,p.real],order=3,prefilter=False,mode='nearest')
  w-=np.median(w[(r>=8)&(r<=11)])
  if w[12,12]<.055:continue
  st.append(w/w[12,12]);refs.append(name);flux.append(w[12,12]*10**(.4*(K-14)))
 if len(refs)<3:raise ValueError('fewer than three PSF stars')
 st=np.median(st,axis=0); sel=r<8.5;u=g[sel];f=st[sel]
 def model(p):
  a,b,h,beta,A,B=p
  return A*(1+((u.real/a)**2+2*h*u.real*u.imag/a/b+(u.imag/b)**2)/beta)**(-beta)+B
 sol=[]
 for m in [0,1]:
  betas=(1.05,12) if m==0 else (100.,101.)
  x=least_squares(lambda p:model(p)-f,[3.4,3.4,0,np.mean(betas),1.,0],bounds=([1.7,1.7,-.55,betas[0],.65,-.3],[8.,8.,.55,betas[1],1.55,.2]),loss='soft_l1',f_scale=.02).x
  a,b,h,beta,A,B=x;ps=(10*a,10*b,h,beta)
  w=20*np.sqrt(a*b*beta*(2**(1/beta)-1)/np.sqrt(1-h*h))
  sol.append((ps,w,np.std(model(x)-f)))
 return np.median(flux),' '.join(refs),sol,st
if __name__=='__main__':
 for job in jobs()[:11]:
  print(job[:5],end=' ')
  try:
   for im in load(job):
    sc,n,v,s=refpsf(im,epoch(job[1]));print(round(sc,2),len(n.split()),round(v[0][1],1),end='; ')
  except Exception as e:print(e,end='')
  print()
