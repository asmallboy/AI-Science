import numpy as np,pandas as pd
from pathlib import Path
used=pd.read_csv('../survey/files.csv.gz')
existing=set(used.id)
for p in ['../reopen/inventory.csv','../m07/roster.csv','../deep/allfiles.csv','../focus/files.csv','../m07/read.csv','../m07/bread.csv','../m07/keckread.csv','../reopen/moreread.csv','../reopen/holdread.csv']:
 if Path(p).exists():existing.update(pd.read_csv(p).id)
existing.update(i.name for i in Path('/tmp/nirc').iterdir())
def getkeck():
 a=pd.concat([pd.read_csv(n) for n in ['../archive/koagc.csv','../focus/n2.csv','../focus/osall.csv','nirc.csv.gz','os.csv.gz'] if Path(n).exists()],ignore_index=True).drop_duplicates('koaid')
 a=a[~a.koaid.isin(existing)&(a.koaid.str.startswith(('N2','OI')))].copy()
 a['date']=a.koaid.str[3:11].astype(int)
 a['sep']=np.hypot((a.ra-266.416833)*.875,a.dec+29.00781)*3600
 a['band']=a['filter'].str.split(' ').str[0].fillna(a.ifilter)
 a['source']=a.koaid.str[:2];a['id']=a.koaid;a['url']='https://koa.ipac.caltech.edu/cgi-bin/getKOA/nph-getKOA?filehand='+a.filehand
 return a
if __name__=='__main__':
 a=getkeck()
 for k,s in a[a.sep<6.6].groupby('source'):
  print(k,s.groupby('band').size().sort_values(ascending=False).head(18).to_dict())
  print(s[s.date>=20240418].groupby(['date','band']).size().head(20))
  print(s[(s.date.between(20100401,20190512))].groupby(['date','band']).size().head(18))
 b=pd.read_csv('../archive/early.csv')
 print(b.ins_mode.value_counts().head())
