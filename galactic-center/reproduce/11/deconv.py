from plates import *
from scipy.signal import fftconvolve
from concurrent.futures import ProcessPoolExecutor
def restore(im,t):
 # Empirical PSF estimated outside search region, no target templates in reconstruction.
 sc,nm,s,ker=refpsf(im,t)
 j,i=np.indices(ker.shape)
 k=np.maximum(ker,0.)*np.clip((11.5-np.hypot(i-12,j-12))/3,0,1)
 k/=k.sum()
 img=im[38:193,38:193]/sc
 bg=np.nanpercentile(img,3);obs=np.maximum(np.nan_to_num(img-bg),0.)+.005
 model=obs.copy();rev=k[::-1,::-1]
 for step in range(1,51):
  m=fftconvolve(model,k,'same')
  model*=np.maximum(fftconvolve(obs/np.maximum(m,1.e-8),rev,'same'),0.)
  if step in [10,25,50]:
   view=ndi.gaussian_filter(model,.65)
   yield step,view
def peaks(a):
 j,i=np.where((a==ndi.maximum_filter(a,5))&(a>.008))
 lim=(i>1)&(i<a.shape[1]-2)&(j>1)&(j<a.shape[0]-2);j=j[lim];i=i[lim]
 def dx(u,v):
  l=a[j-u,i-v];r=a[j+u,i+v]
  return np.clip(.5*(r-l)/np.maximum(2*a[j,i]-r-l,1.e-12),-.5,.5)
 return ((i+dx(0,1)-77)+1j*(j+dx(1,0)-77))*10,a[j,i]
def solve(job):
 key,d,band,ins,n,fn,_=job;t=epoch(d);rows=[];save={}
 ims=load(job)
 for h,a in enumerate(ims):
  for step,v in restore(a,t):
   z,flux=peaks(v)
   if step==25 and (fn or d in (20170505,20250507,20240417)):
    for tag in train:
     c=pos(tag,t);x=int(round(c.real/10));y=int(round(c.imag/10))
     sl=np.s_[77+y-15:77+y+16,77+x-15:77+x+16]
     save[key+'_'+tag+'_'+str(h+1)]=np.stack([a[38:193,38:193][sl],v[sl]]).astype('f')
   for tag in train:
    for off in (0,-60,60):
     c=pos(tag,t)+off;ii=np.argmin(abs(z-c))
     rows.append(dict(key=key,tag=tag,date=d,band=band,inst=ins,N=n,step=step,half=h+1,new=bool(fn),fresh=d not in set(G.date),off=off,e0=c.real,n0=c.imag,px=z[ii].real,py=z[ii].imag,dist=abs(z[ii]-c),peak=flux[ii]))
 return rows,save
def main():
 selected=jobs();pre=pd.read_csv('psfresults.csv')
 # Run all groups that have a usable PSF. The input pool was fixed before reviewing the maps.
 rr=[];img={}
 with ProcessPoolExecutor(2) as pool:
  for j,(s,save) in enumerate(pool.map(solve,selected)):
   rr.extend(s);img.update(save)
   if j in [10,len(selected)-1]:
    pd.DataFrame(rr).to_csv('blind.csv.gz',index=False,float_format='%.8g')
    np.savez_compressed('tiles.npz',**img)
    print(j,len(rr),len(img),flush=True)
if __name__=='__main__':main()
