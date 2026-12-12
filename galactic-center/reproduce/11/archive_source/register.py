"""Find S-cluster by voting with the observed PSF peaks and bright reference stars."""
from chart import cat
from get import *
from astropy.io import fits
from scipy import ndimage as ndi
from datetime import datetime
import hashlib, warnings,io
warnings.filterwarnings('ignore',category=fits.verify.VerifyWarning)
def epoch(d):return 2000+(datetime.strptime(str(d),'%Y%m%d')-datetime(2000,1,1)).days/365.25
def find(a):
 # Suppress isolated hot pixels, then apply two spatial scales.
 b=ndi.median_filter(a,size=3)
 z=ndi.gaussian_filter(b,1.15)-ndi.gaussian_filter(b,4.2)
 sig=np.median(abs(z[::4,::4]-np.median(z[::4,::4])))*1.4826
 j,i=np.where((z==ndi.maximum_filter(z,7))&(z>sig*3))
 ok=(j>=4)&(i>=4)&(j<a.shape[0]-4)&(i<a.shape[1]-4)
 i,j=i[ok],j[ok]
 ind=np.argsort(-z[j,i])[:400]
 j,i=j[ind],i[ind]
 def refine(dx,dy):
  m=z[j,i]; l=z[j-dy,i-dx];r=z[j+dy,i+dx]
  return np.clip(.5*(r-l)/np.maximum(2*m-r-l,1e-8),-.5,.5)
 return (i+refine(1,0))+1j*(j+refine(0,1)),z[j,i],sig
def align(a,year,q):
 b=cat(year)
 refs=b[(b.K<15.73)&(b.K>=12.4)&(abs(b.pos)<1130)&(abs(b.pos)>265)]
 p=refs.pos.values.conj();src,flux,sig=find(a)
 if len(src)<9:return
 guess=src[:,None]-q*p[None,:]
 h,w=a.shape
 diff=guess.ravel();diff=diff[(diff.real>0)&(diff.real<w)&(diff.imag>0)&(diff.imag<h)]
 if not len(diff):return
 ix=np.rint(diff.real).astype(int);iy=np.rint(diff.imag).astype(int)
 hist=np.zeros((h+1,w+1),np.float32)
 np.add.at(hist,(iy,ix),1)
 z=ndi.gaussian_filter(hist,1.5)
 j,i=np.unravel_index(z.argmax(),z.shape);center=i+1j*j
 init=q
 for cut in [5,3.8,2.7,2,1.6,1.35,1.3]:
  delta=abs(center+p[:,None]*q-src)
  ii=delta.argmin(axis=1)
  good=delta.min(axis=1)<cut
  if good.sum()<5:return
  x,y=p[good],src[ii[good]]
  x0,y0=x.mean(),y.mean()
  q=np.vdot(x-x0,y-y0)/np.sum(abs(x-x0)**2)
  center=y0-q*x0
 if abs(q/init-1)>.055:return
 err=abs(center+q*x-y)
 s2=center+q*b.loc['S2','pos'].conjugate()
 k=abs(src-s2).argmin()
 return dict(x=center.real,y=center.imag,qr=q.real,qi=q.imag,scale=1/abs(q),angle=np.angle(q/init,deg=True),nref=len(x),rms=np.mean(err**2)**.5/abs(q),s2dist=abs(src[k]-s2)/abs(q),s2snr=flux[k]/sig,signal=np.median(flux[ii[good]]/10**(-.4*(refs.K.values[good]-14)))/sig)
def read(id):
 path=dat/id
 if id.startswith('NACO'):
  path=io.BytesIO(subprocess.check_output(['uncompress','-c',str(path)]))
 with fits.open(path,memmap=False) as h:
  a=h[0].data.astype('f')
  if a.ndim==3:a=a[-1]
  head=h[0].header
  q=complex(float(head['CD1_1']),float(head['CD1_2']))*3600000
  if id.startswith('NACO') and head.get('ESO INS OPTI7 NAME')=='S13':
   q=q*13.26/abs(q)
  return a,q/abs(q)**2
def one(r):
 try:
  if not (dat/r['id']).exists():return None
  a,q=read(r['id'])
  res=align(a,epoch(r['date']),q)
  if res:
   res.update(id=r['id'],date=r['date'],nx=a.shape[1],ny=a.shape[0],source=r['source'])
   return res
 except Exception as e:print(r['id'],e,flush=True)
def process(df,output):
 with cf.ProcessPoolExecutor(3) as pool:
  rows=[r for r in pool.map(one,df.to_dict('records')) if r]
 if not rows:return
 a=pd.DataFrame(rows);a.to_csv(output,index=False)
 print(a.groupby('date').agg({'nref':['size','median'],'scale':'median','rms':'median','s2dist':'median','s2snr':'median','signal':'median'}).round(2).to_string())
if __name__=='__main__':process(pd.read_csv(sys.argv[1]),sys.argv[2])
