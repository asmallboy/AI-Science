from stream import *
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
   if k.startswith('OI'):
    m=385
    v=register.align(im[m:-m,m:-m],register.epoch(day),q)
    if v:v['x']+=m;v['y']+=m
   else:v=register.align(im,register.epoch(day),q)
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
def two(r):
 url=r['url']
 a=subprocess.check_output(['curl','-fsSL','--max-time','50','--max-filesize','12000000',url])
 x=fits.open(io.BytesIO(a))
 for h in x:
  H=h.header
  print(r['id'],h.name,H.get('DATE-OBS'),H.get('UTC'),H.get('FILENAME'),H.get('FRAMENO'),H.get('ITIME'),H.get('COADDS'),None if h.data is None else (h.data.shape,hashlib.sha256(h.data.astype('<f4').tobytes()).hexdigest()),flush=True)
 if '_unp' not in r['id']:
  rr,im=get(r)
  if im is not None:np.savez_compressed('may25.npz',im=im[None,:,:])
def go():
 k=plan().query('date==20250518')
 for r in k.to_dict('records'):two(r)
 t=getkeck();m=t[(t.date==20200731)&(t.source=='OI')&(t.elaptime>=10)].sort_values('id');ts=[]
 for band in ['Kp','Hbb']:
  a=m[m.band==band];u=a.iloc[np.linspace(0,len(a)-1,18).round().astype(int)]
  ts.append(u)
 for g in ts:
  if len(g):run(g[['source','id','date','band','url','sep']],'oi'+str(g.band.iloc[0]))
if __name__=='__main__':go()
