from inv import *
import io,subprocess,hashlib,time,re,sys,os, warnings
from astropy.io import fits
import register,prepare
from scipy import ndimage as ndi
from badcols import fill
import concurrent.futures as cf
warnings.filterwarnings('ignore')
def grab(o,im):
 if o['nref']<10 or o['rms']>7.5 or o['signal']<9 or not (12.9<o["scale"]<13.7 or 9.7<o["scale"]<10.25):return None
 c=complex(o['x'],o['y']);q=complex(o['qr'],o['qi'])
 if min(c.real,im.shape[1]-1-c.real,c.imag,im.shape[0]-1-c.imag)/abs(q)<665:return None
 rad=int(1700*abs(q))+5
 x0=max(0,int(c.real)-rad);y0=max(0,int(c.imag)-rad)
 a=im[y0:int(c.imag)+rad,x0:int(c.real)+rad].copy()
 m=ndi.median_filter(a,3);a=np.where(np.isfinite(a),a,m)
 scale=max(1.,np.median(abs(a-m))*1.4826);bg=np.median(m)
 a=np.where(abs(a-m)>np.maximum(10*scale,.85*np.maximum(m-bg,0)+5*scale),m,a)
 pos=c+q*prepare.sky.conj()-complex(x0,y0)
 image=ndi.map_coordinates(a,[pos.imag,pos.real],order=3,mode='constant',cval=np.nan)
 ref=register.cat(register.epoch(o['date']))
 ref=ref[ref.K.between(12.45,15.25)&(abs(ref.pos)>260)&(abs(ref.pos)<920)]
 smooth=ndi.gaussian_filter(np.nan_to_num(image-bg),1)
 hp=smooth-ndi.gaussian_filter(np.nan_to_num(image-bg),5)
 def fl(z):
  x=round(z.real/10)+115;y=round(z.imag/10)+115
  return hp[y-1:y+2,x-1:x+2].max()
 norm=np.median([fl(r.pos)*10**(.4*(r.K-14)) for r in ref.itertuples()])
 if not norm>0:return None
 return ((image-bg)/norm).astype('f')
def plan():
 k=getkeck()
 a=k[(k.date==20250518)&(k.band=='Kp') | (k.date==20250512)&(k.source=='OI')]
 h=k[(k.date==20200707)&(k.band=='Kp')&(k.source=='N2')&(k.elaptime>20)].sort_values('sep')
 v=k[(k.date==20200731)&(k.source=='OI')&(k.band=='Kp')].sort_values('sep')
 b=pd.read_csv('../archive/early.csv')
 b=b[~b.dp_id.isin(existing)&(b.dp_type=='OBJECT')&b.mjd_obs.between(55300,58580)&(b.ins_mode=='IMAGING')&(np.hypot((b.ra-266.416833)*.875,b.dec+29.00781)*3600<5.5)&b.filter_path.isin(['Ks'])].copy()
 b['date']=pd.to_datetime(b.mjd_obs+2400001,unit='D',origin='julian').dt.strftime('%Y%m%d').astype(int)
 b['band']=b.filter_path;b['id']=b.dp_id;b['url']='https://dataportal.eso.org/dataPortal/file/'+b.dp_id;b['source']='NACO'
 b['sep']=np.hypot((b.ra-266.416833)*.875,b.dec+29.00781)*3600
 b['score']=b.tel_ambi_fwhm_start+.07*b.sep
 days=[20160429,20100607,20150711,20130814,20150915,20160515,20100701,20150709,20150916,20150902,20120913,20100616]
 d=[b[(b.date==day)&(b.access_estsize<76000)].nsmallest(n,'score') for day,n in zip(days,[16,10,6,10,6,8,8,6,6,6,5,10])]
 return pd.concat([a,h.head(12),v.head(6)]+d,ignore_index=True)[['source','id','date','band','url','sep']].drop_duplicates('id')
def get(r):
 k=r['id'];url=r['url'];day=r['date']
 row=dict(**r,ok=False,status='unread')
 assert re.fullmatch('[a-zA-Z0-9._:-]+',k) and url.endswith(k) and url.startswith(('https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?filehand=/','https://dataportal.eso.org/dataPortal/file/NACO.'))
 try:
  p=subprocess.run(['curl','-fsSL','--max-time','65','--max-filesize','93000000',url],capture_output=True)
  if p.returncode: row['status']='curl'+str(p.returncode)+' '+p.stderr.decode()[:85];return row,None
  raw=p.stdout;row.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
  if raw[:2]==b'\x1f\x9d':raw=subprocess.check_output(['uncompress','-c'],input=raw)
  with fits.open(io.BytesIO(raw),memmap=False) as f:
   h=f[0].header;a=f[0].data
   row.update(mjd=h.get('MJD-OBS'),obj=h.get('OBJECT'),exptime=h.get('EXPTIME'),typ=h.get('KOAIMTYP'),shutter=h.get('SHRNAME'),shape=str(a.shape),pixels=hashlib.sha256(a.astype('<f4').tobytes()).hexdigest())
   if k.startswith('OI'):
    im=a[::-1,:].astype('f');q=-np.exp(1j*np.deg2rad(float(h['PA_IMAG'])+(1.4 if day>20230000 else .6)))/9.95
   else:
    q=complex(float(h['CD1_1']),float(h['CD1_2']))*3600000
    if h.get('ESO INS OPTI7 NAME')=='S13':q*=13.26/abs(q)
    q=q/abs(q)**2
    im=np.mean(a[:int(h.get('ESO DET NDIT',1))],axis=0,dtype='f') if a.ndim==3 else a.astype('f')
    if k.startswith('NACO'):im,mask=fill(im)
   if row['sha256'] in set(used.sha256):row['status']='old checksum';return row,None
   v=register.align(im,register.epoch(day),q)
   if v is None:row['status']='no alignment';return row,None
   row.update(v)
   patch=grab(row,im)
   if patch is None:row['status']='quality/edge';return row,None
   row.update(ok=True,status='accepted')
   return row,patch
 except Exception as exc:row['status']=str(exc)[:100];return row,None
def run(group,filename):
 rows=[];seen=set()
 with cf.ThreadPoolExecutor(3) as pool:
  for (d,src,band),g in group.groupby(['date','source','band'],sort=False):
   frames=[]
   for r,im in pool.map(get,g.sort_values('id').to_dict('records')):
    if r.get('pixels') in seen:r.update(ok=False,status='duplicate pixels')
    if 'pixels' in r:seen.add(r['pixels'])
    if r['ok']:frames.append(im)
    rows.append(r);pd.DataFrame(rows).to_csv(filename+'.csv',index=False)
   print(d,src,len(g),len(frames),pd.Series([r['status'][:28] for r in rows[-len(g):]]).value_counts().to_dict(),flush=True)
   if len(frames)>=4:
    ar=np.array(frames)
    np.savez_compressed(filename+str(d)+'.npz',im=np.stack([np.nanmedian(h,axis=0) for h in np.array_split(ar,2)]))
if __name__=='__main__':
 ds=plan();ds.to_csv('intended.csv',index=False)
 if len(sys.argv)>1:run(ds[ds.date.isin(list(map(int,sys.argv[1:])))],'new')
 else:print(ds.groupby(['date','source']).size())
