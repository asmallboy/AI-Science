from sources import *
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun
import astropy.units as u
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
import warnings
warnings.filterwarnings('ignore')
def linear(g,ts):
 t=g.t.values-2017.5;z=g.e.values+1j*g.n.values
 return np.polyval(np.polyfit(t,z,1),ts-2017.5)
def sky():
 dates=[int(f'{y}{m:02d}15') for y in range(2027,2035) for m in range(3,10)]
 ts=np.array([epoch(d) for d in dates]);g=records('T01')
 t0=pos('T01',ts);ttracks={'Keck':t0,'joint':linear(g,ts),'recent':linear(g[g.t>=2017],ts)}
 for i in g.index:ttracks['omit'+str(g.loc[i,'date'])]=linear(g.drop(i),ts)
 mtracks={'12d_Q'+str(r.q):predict(r,ts) for r in orbs.itertuples()}
 for i,r in pd.read_csv('leave9.csv').iterrows():
  mtracks['11d_Q'+str(r.q)+'_'+str(r.cap)+'_'+r.criterion]=predict(r,ts)
 assert len(mtracks)==20
 mm=pos('M07',ts);mw=mtracks['12d_Q500.0'];tm=np.array(list(ttracks.values()));mo=np.array(list(mtracks.values()))
 out=[];raw=[]
 for i,(d,t,m,w,y) in enumerate(zip(dates,ts,mm,mw,t0)):
  c=field(t);sn=c.pos.S54
  row=dict(dateUTC=d,t=t,M_E=m.real,M_N=m.imag,M500_E=w.real,M500_N=w.imag,M6_500=abs(m-w),M_span=max(abs(mo[:,i]-m)),T_E=y.real,T_N=y.imag,T_span=max(abs(tm[:,i]-y)),T_recent=abs(ttracks['recent'][i]-y),S54_E=sn.real,S54_N=sn.imag,T_to_S54=abs(sn-y))
  for base,z,s in [('M',m,mo[:,i]),('T',y,tm[:,i])]:
   sep=abs(c.pos-z);row.update({base+'_star':sep.idxmin(),base+'_sep':sep.min(),base+'_Emin':min(s.real),base+'_Emax':max(s.real),base+'_Nmin':min(s.imag),base+'_Nmax':max(s.imag)})
  for tag,tracks in [('M07',mtracks),('T01',ttracks)]:
   for k,z in tracks.items():raw.append(dict(dateUTC=d,t=t,tag=tag,model=k,E=z[i].real,N=z[i].imag))
  out.append(row)
 r=pd.DataFrame(out);r.to_csv('forecast.csv',index=False,float_format='%.7f')
 pd.DataFrame(raw).to_csv('paths.csv.gz',index=False,float_format='%.9f')
 print(r[r.dateUTC%10000==615][['dateUTC','M_E','M_N','M6_500','M_span','T_E','T_N','T_to_S54','T_span','T_recent','M_star','M_sep','T_star','T_sep']].round(1).to_string(index=False),flush=True)
 return dates
def visibility(dates):
 target=SkyCoord(266.416833*u.deg,-29.00781*u.deg,frame='icrs');rows=[]
 stamps=[datetime.strptime(str(d),'%Y%m%d').isoformat() for d in dates]
 n=288;dt=np.arange(n)*5.
 t0=Time(stamps,scale='utc');ts=(t0[:,None]+dt[None,:]*u.minute).reshape(-1)
 sun=get_sun(ts)
 for name,lon,lat,height,lim in [('Paranal',-70.404,-24.627,2635,60),('Keck',-155.474,19.826,4145,35)]:
  site=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,height*u.m)
  aa=AltAz(obstime=ts,location=site,pressure=0*u.hPa)
  al=target.transform_to(aa).alt.deg.reshape(-1,n);sa=sun.transform_to(aa).alt.deg.reshape(-1,n)
  for d,el,ss in zip(dates,al,sa):
   use=(el>=lim)&(ss<-18.)
   parts=np.flatnonzero(np.diff(np.r_[False,use,False].astype(int))).reshape(-1,2)
   for a,b in parts:
    def hm(k):return f'{k*5//60:02d}:{k*5%60:02d}'
    rows.append(dict(dateUTC=d,site=name,alt_min=lim,UTC_first=hm(a),UTC_last=hm(b-1),minutes_between=(b-a-1)*5,peak=el[a:b].max(),peakUTC=hm(a+np.argmax(el[a:b]))))
 p=pd.DataFrame(rows);p.to_csv('slots.csv',index=False,float_format='%.2f')
 print(p[p.dateUTC.isin([20270615,20290615,20310615,20330615])].to_string(index=False))
if __name__=='__main__':visibility(sky())
