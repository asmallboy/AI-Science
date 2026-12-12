from pathlib import Path
import numpy as np,pandas as pd
from post import cat,additional
from kfit import predict
from datetime import datetime
from functools import lru_cache
G=pd.read_csv('groups.csv');F=pd.read_csv('files.csv.gz')
orbs=pd.read_csv('finalorb.csv').set_index('q',drop=False)
tr=pd.read_csv('tracks.csv',keep_default_na=False).set_index('tag')
day=pd.read_csv('daily.csv').set_index('uid')
def records(tag):
 r=tr.loc[tag];return day.loc[list(map(int,(r.Kpoints+' '+r.Vpoints).split()))].sort_values('t')
train={'M07':set(pd.read_csv('joinnight.csv').date),'T01':set(records('T01').date),'T02':set(records('T02').date)}
def epoch(d):return 2000+(datetime.strptime(str(d),'%Y%m%d')-datetime(2000,1,1)).days/365.25
def pos(tag,t):
 if tag=='M07':return predict(orbs.loc[6],np.atleast_1d(t))[0] if np.isscalar(t) else predict(orbs.loc[6],np.asarray(t))
 r=tr.loc[tag];return r.e0+1j*r.n0+(r.ve+1j*r.vn)*(t-r.t0)
@lru_cache(maxsize=600)
def field(t):
 c=cat(t);a=additional(t)
 for k in ('S42','S60'):c.loc[k,'pos']=a[k+'_new']
 c.loc['SgrA*']=[15.5,0j]
 c.loc['S301']=[18.0,a['S301']]
 c['K']=c.K.to_numpy().real
 return c
if __name__=='__main__':
 print(records('T01')[['date','site','e','n','flux']])
