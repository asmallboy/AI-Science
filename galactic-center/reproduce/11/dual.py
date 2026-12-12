from heldtest import testjobs
from trf11 import Patch
from plates import *
from scipy.optimize import least_squares
def area(im,center,ps,prior,t,rad,bg):
 p=Patch(im,center,ps,prior,t)
 x=int(round(center.real/10));y=int(round(center.imag/10));j,i=np.indices((33,33));z=((x+i-16)+1j*(y+j-16))*10.
 sel=abs(z-center)<rad
 p.z=z[sel];p.data=im[115+y+j[sel]-16,115+x+i[sel]-16]
 u=(p.z-center)/100
 c=field(t);v=c[abs(c.pos-center)<=rad+73]
 p.ng=v.pos.to_numpy();p.am=10**(-.4*(v.K.to_numpy()-14))
 p.n=len(v)
 p.P=np.stack([np.ones(len(u)),u.real,u.imag,u.real**2,u.real*u.imag,u.imag**2],axis=1)[:,:3*bg]
 return p
def two(p,sites,train):
 n=p.n;ng=p.ng;scale=p.s;data=p.data.copy()
 T=p.psf(sites)[0]
 if train is None:
  x0=np.r_[p.am,np.zeros(2*n),np.median(data),np.zeros(p.P.shape[1]-1),.03,.03];lo=np.full(len(x0),-np.inf);lo[-2:]=0
 else:
  x0=np.r_[p.am,np.zeros(2*n),np.median(data),np.zeros(p.P.shape[1]-1)];lo=np.full(len(x0),-np.inf)
  data-=train@T
 lo[:n]=0
 def obj(a,jac=False):
  q=ng+scale*(a[n:2*n]+1j*a[2*n:3*n]);pt,dx,dy=p.psf(q);f=a[:n];gl=p.penalty
  if jac:
   mat=np.zeros((len(data)+2*n,len(a)))
   top=[pt,scale*f[:,None]*dx,scale*f[:,None]*dy,p.P.T]
   if train is None:top.append(T)
   mat[:len(data),:]=np.vstack(top).T;k=np.arange(2*n);mat[len(data)+k,n+k]=gl
   return mat
  signal=f@pt+p.P@a[3*n:3*n+p.P.shape[1]]-data
  if train is None:signal+=a[-2:]@T
  return np.r_[signal,gl*a[n:3*n]]
 v=least_squares(obj,x0,jac=lambda x:obj(x,True),bounds=(lo,np.inf),method='trf',max_nfev=240,ftol=1e-6,xtol=2.e-7,gtol=1.e-6)
 res=v.fun[:len(data)]**2
 return v.success,np.sum(res),v.x[-2:],np.sum(res[abs(p.z-p.center)<108]),np.sum(res[abs(p.z-p.center)<50])
def run():
 a=pd.read_csv('central.csv.gz');o=[]
 for j in testjobs():
  t=epoch(j[1]);ims=load(j);sc=[refpsf(im,t) for im in ims]
  for tag in ('M07','T01'):
   q=a[(a.key=='20200731_Kp_new')&(a.tag==tag)&(a.m==int(tag=='T01'))].iloc[0]
   z=pos(tag,t);alt=.5*(q.e1+q.e2+1j*(q.n1+q.n2));sites=np.array([z,alt])
   for psf in [0,1]:
    for prior in [0,1]:
     for rad in [108,145]:
      for bg in [1,2]:
       patches=[area(im/k[0],z,k[2][psf][0],prior,t,rad,bg) for im,k in zip(ims,sc)]
       ff=[two(p,sites,None) for p in patches]
       for h,p in enumerate(patches):
        f=ff[1-h][2]
        score=[two(p,sites,f*np.array(mask)) for mask in [[1.,1.],[0.,1.],[1.,0.]]]
        o.append(dict(band=j[2],tag=tag,psf=psf,prior=prior,rad=rad,bg=bg,evalhalf=h+1,tx=z.real,ty=z.imag,otherE=alt.real,otherN=alt.imag,distance=abs(z-alt),rho=np.corrcoef(p.psf(sites)[0])[0,1],A=f[0],B=f[1],gainA=1-score[0][1]/score[1][1],gainB=1-score[0][1]/score[2][1],gain108=1-score[0][3]/score[1][3],gain50=1-score[0][4]/score[1][4],ok=all(v[0] for v in score+ff)))
 a=pd.DataFrame(o);a.to_csv('dual.csv',index=False,float_format='%.10g')
 for (band,tag),v in a.groupby(['band','tag']):
  b=v.groupby(['psf','prior','rad','bg']).agg(conv=('ok','all'),Amin=('A','min'),Amax=('A','max'),ga=('gainA','min'),gb=('gainB','min'))
  ok=b.conv&(b.Amin>.02)&(b.Amin>.6*b.Amax)&(b.ga>.1)
  print(band,tag,b.conv.sum(),ok.sum(),(b.ga>.1).sum(),(b.gb>.1).sum(),v[['A','B','gainA','gainB','distance','rho']].median().round(4).to_dict(),flush=True)
if __name__=='__main__':run()
