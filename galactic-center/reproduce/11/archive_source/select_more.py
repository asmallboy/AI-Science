from get import *
from datetime import date,timedelta
orig=Path('../archive')
old=pd.concat([pd.read_csv(orig/'raw.csv'),pd.read_csv('../follow2026/imaging/raw_combined.csv')])
def keck():
 a=pd.read_csv(orig/'koagc.csv')
 a['date']=a.koaid.str[3:11].astype(int)
 a['source']='Keck'
 a['url']='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?filehand='+a.filehand
 a['id']=a.koaid
 a['sep']=np.hypot((a.ra-266.416833)*.875,a.dec+29.00781)*3600
 a=a[(a['filter'].isin(['Kp + clear','H + clear']))&(a.sep<=6.6)&(~a.id.isin(old.id))].copy()
 a['band']=a['filter'].str.split(' ').str[0]
 a['exposure']=a.elaptime;a['prog_id']=a.progid;a['mjd_obs']=pd.to_datetime(a.utdatetime,format='mixed').apply(lambda t:t.to_julian_date()-2400000.5)
 return a
def eso():
 a=pd.read_csv(orig/'early.csv')
 a['date']=a.mjd_obs.map(lambda t:int((date(1858,11,17)+timedelta(days=int(t+.5))).strftime('%Y%m%d')))
 a['source']='NACO';a['url']='https://dataportal.eso.org/dataPortal/file/'+a.dp_id;a['id']=a.dp_id
 a['sep']=np.hypot((a.ra-266.416833)*.875,a.dec+29.00781)*3600
 a['band']=a.filter_path
 a=a[(a.dp_type=='OBJECT')&(a.filter_path.isin(['Ks','H']))&(a.dp_tech.str.startswith('IMAGE'))&(a.exposure>=10)&(a.access_estsize>900)&(a.sep<=5.4)&(~a.id.isin(old.id))&(~a.object.str.contains('OFF|OPHE|SKY',na=False))].copy()
 a['score']=np.where(a.tel_ambi_fwhm_start>0,a.tel_ambi_fwhm_start,1.05)+.06*a.sep+.000002*a.access_estsize
 return a
if __name__=='__main__':
 k=keck()
 print(k.groupby(['date','band']).size().to_string())
 a=k[k.date.between(20120101,20171231)].sort_values('id',ascending=False)
 print(a.groupby(['date','band','object']).size().to_string())
 a=a[['date','source','band','id','object','prog_id','mjd_obs','exposure','url']]
 a.to_csv('plan.csv',index=False)
 print(a.url.iloc[0])
