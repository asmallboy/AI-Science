from register import *
import time
dest=Path('crops');dest.mkdir(exist_ok=True)
grid=np.arange(-115,116)*10.
sky=grid[None,:]+1j*grid[:,None]
def grab(rec):
 key=rec['id']
 target=dest/(key+'.npz')
 if target.exists():return True
 c=complex(rec['x'],rec['y']);q=complex(rec['qr'],rec['qi'])
 if rec['nref']<10 or rec['rms']>7.5 or rec['signal']<9 or not(9.7<rec['scale']<10.25 or 12.9<rec['scale']<13.7):return False
 edge=min(c.real,rec['nx']-1-c.real,c.imag,rec['ny']-1-c.imag)/abs(q)
 if edge<665:return False
 a,_=read(key)
 rad=int(1700*abs(q))+5
 x0=max(0,int(c.real)-rad);y0=max(0,int(c.imag)-rad)
 a=a[y0:int(c.imag)+rad,x0:int(c.real)+rad].copy()
 # Exclude isolated hot/cold pixels, not coherent point spread functions
 m=ndi.median_filter(a,3)
 a=np.where(np.isfinite(a),a,m)
 scale=max(1.,np.median(abs(a-m))*1.4826)
 bkg=np.median(m)
 large=np.maximum(10*scale,.85*np.maximum(m-bkg,0)+5*scale)
 a=np.where(abs(a-m)>large,m,a)
 pos=c+q*sky.conj()-complex(x0,y0)
 im=ndi.map_coordinates(a,[pos.imag,pos.real],order=3,mode='constant',cval=np.nan)
 ref=cat(epoch(rec['date']))
 ref=ref[(ref.K.between(12.45,15.25))&(abs(ref.pos)>260)&(abs(ref.pos)<920)]
 smooth=ndi.gaussian_filter(np.nan_to_num(im-bkg),1)
 hp=smooth-ndi.gaussian_filter(np.nan_to_num(im-bkg),5)
 def flux(z):
  x=round(z.real/10)+115;y=round(z.imag/10)+115
  return hp[y-1:y+2,x-1:x+2].max()
 norm=float(np.median([flux(row.pos)*10**(.4*(row.K-14.)) for row in ref.itertuples()]))
 if not norm>0:return False
 im=(im-bkg)/norm
 digest=hashlib.sha256((dat/key).read_bytes()).hexdigest()
 tmp=Path(str(target)+'.tmp.npz')
 np.savez_compressed(tmp,im=im.astype('f'),norm=norm,sky=bkg,sha256=digest)
 tmp.replace(target)
 return True
def watch():
 seen=set()
 with cf.ProcessPoolExecutor(2) as pool:
  for i in range(250):
   a=pd.read_csv('registration.csv')
   todo=a[~a.id.isin(seen)]
   if len(todo):
    n=sum(pool.map(grab,todo.to_dict('records')))
    print(len(todo),n,flush=True)
    seen.update(todo.id)
   else:time.sleep(5)
   if 'watch' not in sys.argv or (len(todo)==0 and len(Path('registration.log').read_text().splitlines())>=1300):break
if __name__=='__main__':watch()
