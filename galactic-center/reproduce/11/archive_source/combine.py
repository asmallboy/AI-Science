from prepare import *
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)
def high(a):
 b=np.nan_to_num(a)
 return ndi.gaussian_filter(b,.55)-ndi.gaussian_filter(b,5.)
def psf(im,t):
 # Estimate PSF core from stars outside the search area.
 b=cat(t); z=b.pos.values
 ii=np.argsort(b.K.to_numpy())
 v=np.arange(-13,14)
 off=v[None,:]+1j*v[:,None]
 cutouts=[]; names=[]
 for i in ii:
  if not (12.45<=b.K.iloc[i]<15.75 and 400<abs(z[i])<1010):continue
  if (np.delete(abs(z-z[i]),i)<68).any():continue
  a=115+115j+z[i]/10+off
  c=ndi.map_coordinates(im,[a.imag,a.real],order=1,cval=np.nan)
  if not np.isfinite(c).all():continue
  near=c[11:16,11:16]
  ny,nx=np.unravel_index(near.argmax(),near.shape)
  if abs(ny-2)==2 or abs(nx-2)==2:continue
  y,x=ny+11,nx+11
  def sub(dx,dy):
   l=c[y-dy,x-dx];r=c[y+dy,x+dx]
   return .5*(r-l)/max(1e-8,2*c[y,x]-r-l)
  cen=x-13+sub(1,0)+1j*(y-13+sub(0,1))
  a=a+cen
  c=ndi.map_coordinates(im,[a.imag,a.real],order=3,cval=np.nan,prefilter=False)
  if c[13,13]<.025:continue
  names.append(b.index[i]);cutouts.append(c/c[13,13])
 if len(names)<3:return None
 w=np.nanmedian(np.array(cutouts),axis=0)
 # Correct for the small interpolation blur in the recentering.
 w=np.nan_to_num(w)
 w=ndi.spline_filter(w,order=3)
 w=w/w[13,13]
 w*=np.clip((13-abs(off))/3,0,1)
 return w,names
def make(a):
 t=epoch(a.date.iloc[0]);frames=np.array([np.load(dest/(key+'.npz'))['im'] for key in a.id])
 if len(frames)<3:return
 output=[];kern=[];refs=[]; ids=a.id.to_numpy()
 for f in [frames,frames[::2],frames[1::2]]:
  im=np.nanmedian(f,axis=0)
  hp=high(im)
  res=psf(hp,t)
  if res is None:return
  p,n=res
  kern.append(p)
  output.append(hp)
  refs.append(','.join(n))
 fw=2*np.sqrt(max(0,(kern[0]>.5).sum())/np.pi)*10
 return dict(images=np.array(output,dtype='f'),kernels=np.array(kern,dtype='f'),epoch=t,n=len(a),ids=np.array(ids,dtype='U'),fwhm=fw,refs=refs)
def groups():
 tab=pd.read_csv('registration.csv').sort_values(['source','date','id'])
 tab=tab[tab.id.map(lambda k:(dest/(k+'.npz')).exists())]
 return tab.groupby(['source','date'])
def build():
 Path('stacks').mkdir(exist_ok=True)
 for (src,d),a in groups():
  name=src+str(d)
  f=Path('stacks',name+'.npz')
  if f.exists() and np.array_equal(np.load(f)['ids'],a.id.values):continue
  res=make(a)
  if res:
   print(name,len(a),res['fwhm'],len(res['refs'][0].split(',')),flush=True)
   np.savez_compressed(f,**res)
if __name__=='__main__':build()
