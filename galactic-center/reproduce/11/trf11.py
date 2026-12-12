from plates import *
from concurrent.futures import ProcessPoolExecutor
import sys,time
class Patch:
 def __init__(self,im,center,ps,m,t):
  self.m=m;self.s=8. if m==0 else 20.
  self.a,self.b,self.h,self.beta=ps
  self.center=center
  x=int(round(center.real/10));y=int(round(center.imag/10));j,i=np.indices((25,25));z=((x+i-12)+1j*(y+j-12))*10.
  choose=abs(z-center)<108.
  self.z=z[choose];self.data=im[115+y+j[choose]-12,115+x+i[choose]-12]
  u=(self.z-center)/100
  c=field(t);v=c[abs(c.pos-center)<=179]
  self.names=list(v.index)
  self.ng=v.pos.to_numpy();self.am=10**(-.4*(v.K.to_numpy()-14))
  self.n=len(v)
  self.P=np.stack([np.ones(len(u)),u.real,u.imag,u.real**2,u.real*u.imag,u.imag**2],axis=1)[:,:(3 if m==0 else 6)]
  self.k=self.P.shape[1]
  self.penalty=.022
  self.sunny=abs(self.z-center)<=50.
  self.initial=np.r_[self.am,np.zeros(self.n*2),np.median(self.data),np.zeros(self.k-1)]
 def psf(self,at):
  u=self.z[None,:]-at[:,None];x,y=u.real/self.a,u.imag/self.b
  r=1+(x*x+y*y+2*self.h*x*y)/self.beta
  p=r**(-self.beta);g=2*p/r
  return p,g*(x+self.h*y)/self.a,g*(y+self.h*x)/self.b
 def fit(self,mode='base',fixed=0.,start=None):
  n=self.n;k=self.k;free=mode=='free'
  prior=self.penalty;cut=n*3+k
  start=self.initial.copy() if start is None else start[:cut].copy()
  if mode=='forced':start=np.r_[start,.03]
  if free:start=np.r_[start,max(fixed,.008),0.,0.]
  unit=self.psf(np.array([self.center]))[0][0]
  def core(par,jac=False):
   f=par[:n];ng=self.ng+(par[n:2*n]+1j*par[2*n:3*n])*self.s
   p,dx,dy=self.psf(ng)
   if free:
    z=self.center+(par[-2]+1j*par[-1])*30.
    cp,cx,cy=self.psf(np.array([z]))
   if jac:
    J=np.zeros((len(self.z)+2*n+2*free,len(par)))
    T=np.concatenate([p,self.s*f[:,None]*dx,self.s*f[:,None]*dy,self.P.T])
    J[:len(self.z),:cut]=T.T
    ix=np.arange(2*n);J[len(self.z)+ix,n+ix]=prior
    if mode=='forced':J[:len(self.z),-1]=unit
    if free:
     J[:len(self.z),-3:]=np.stack([cp[0],30*par[-3]*cx[0],30*par[-3]*cy[0]],axis=1)
     J[-2:,-2:]=np.eye(2)*.016
    return J
   y=f@p+self.P@par[3*n:cut]-self.data
   if mode=='forced':y+=unit*par[-1]
   if mode=='fixed':y+=unit*fixed
   if free:y+=cp[0]*par[-3]
   return np.concatenate([y,prior*par[n:3*n],.016*par[-2:] if free else []])
  low=np.full(len(start),-np.inf);low[:n]=0.
  if free:low[-3]=0
  if mode=='forced':low[-1]=0
  v=least_squares(core,start,bounds=(low,np.inf),jac=lambda par:core(par,True),method='trf',x_scale=1.,ftol=1.e-6,xtol=2e-7,gtol=1.e-6,max_nfev=230)
  a=v.x
  delta=self.s*(a[n:2*n]+1j*a[2*n:3*n])
  peak=self.center+30*(a[-2]+1j*a[-1]) if free else self.center
  residual=-v.fun[:len(self.z)]
  return dict(conv=v.success,p=v.x,obj=v.fun@v.fun,rss=residual@residual,core=sum(residual[self.sunny]**2),delta=delta,peak=peak,F=a[-3] if free else (a[-1] if mode=='forced' else fixed),res=residual)
def runfit(ims,ps,m,tag,shift,t):
 ct=pos(tag,t)+shift;rows=[];data=[]
 for im,ker in zip(ims,ps):
  p=Patch(im,ct,ker,m,t)
  b=p.fit()
  fr=p.fit('forced',start=b['p'])
  u=p.fit('free',fr['F'],fr['p'])
  data.append((p,b,fr,u))
 for i,(p,b,fr,u) in enumerate(data):
  tr=data[1-i][2]['F'] if len(ims)==2 else fr['F']
  f=p.fit('fixed',tr,b['p'])
  peak=u['peak']
  near=np.argmin(abs(p.ng-ct)) if p.n else None
  named=p.names[near] if p.n else ''
  dd=abs(p.ng[near]-ct) if p.n else 1e3
  df=abs(fr['delta'][near]) if p.n else 0
  rows.append(dict(a=fr['F'],d=abs(peak-ct),e=peak.real,n=peak.imag,free=u['F'],g=1-f['rss']/b['rss'],cg=1-f['core']/b['core'],ok=all(s['conv'] for s in [b,fr,u,f]),motion=df,major=max(abs(fr['delta']),default=0)))
 z=dict(tag=tag,m=m,off=shift,px=ct.real,py=ct.imag,near=named,sep=dd,num=p.n)
 for h,r in enumerate(rows):
  for k,val in r.items():z[k+str(h+1)]=val
 z['repeat']=len(rows)==2;z['passcheck']=False
 if z['repeat']:
  z['split']=np.hypot(z['e1']-z['e2'],z['n1']-z['n2'])
  z['passcheck']=z['ok1'] and z['ok2'] and min(z['a1'],z['a2'])>max(.02,.6*max(z['a1'],z['a2'])) and min(z['g1'],z['g2'])>.1 and max(z['d1'],z['d2'])<=12 and z['split']<=8 and min(z['free1'],z['free2'])>0
 return z
def work(job):
 key,d,band,ins,n,fn,_=job;t=epoch(d)
 meta=dict(key=key,date=d,band=band,inst=ins,N=n,t=t,new=bool(fn),fresh=d not in set(G.date))
 try:
  a=load(job)
  q=[refpsf(im,t) for im in a]
  normed=[im/j[0] for im,j in zip(a,q)]
  rows=[];info=[]
  for m in (0,1):
   ps=[j[2][m][0] for j in q]
   for h,(sc,nm,v,emp) in enumerate(q):
    param,w,rms=v[m];info.append(dict(**meta,m=m,half=h+1,norm=sc,refs=nm,fwhm=w,rms=rms,width=param[0],height=param[1],cov=param[2],beta=param[3]))
   for tag in train:
    if (key,ins,tag,m) not in todo:continue
    for shift in [0]:
     row=runfit(normed,ps,m,tag,shift,t)
     rows.append(dict(**meta,trained=d in train[tag],**row))
  return rows,info
 except Exception as e:
  import traceback
  print('failed',key,traceback.format_exc()[-460:],flush=True);return [],[]

def retry(js,src,name):
 global todo
 a=pd.read_csv(src)
 failed=a[a.repeat&(a.off==0)&~(a.ok1&a.ok2)]
 todo=set(zip(failed.key,failed.inst,failed.tag,failed.m))
 print('Retry',len(todo),flush=True)
 js=[j for j in js if j[0] in set(failed.key)]
 rows=[]
 with ProcessPoolExecutor(3) as pool:
  for i,(r,v) in enumerate(pool.map(work,js)):
   rows.extend(r)
   if i%20==0:print(len(rows),flush=True)
 assert len(rows)==len(todo)
 if rows:pd.DataFrame(rows).to_csv(name,index=False,float_format='%.9g')
 else:a.iloc[:0].to_csv(name,index=False)
if __name__=='__main__':retry(jobs(),'results.csv.gz','retry.csv')
