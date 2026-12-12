"""Fit distinct bound Kepler solutions to five measured positions for a specified q. Existence examples only. East to north Cartesian rotation convention, not tabulated astronomical angles."""
from arc_bound import *
from scipy.optimize import least_squares
def kxy(p,q,t,info=False):
 a=np.exp(p[0]);u,w,phase,ct=p[1:]
 e=1-q/(D*a)
 P=2*np.pi*(a**3/MU)**.5
 m=(t-phase)*2*np.pi/P
 E=m+np.sign(np.sin(m))*.85*e
 for _ in range(12):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
 if info:
  assert np.max(abs(E-e*np.sin(E)-m))<1.e-8
 z=a*(np.cos(E)-e+1j*np.sqrt(1-e**2)*np.sin(E))*np.exp(1j*w)
 xy=(z.real+1j*z.imag*ct)*np.exp(1j*u)
 if info:return P,a,e,z.imag*np.sqrt(1-ct*ct),xy
 return xy
def load(rank):
 row=pd.read_csv('hypotheses.csv').set_index('rank').loc[rank]
 p=pd.read_csv('field_possible.csv').set_index('id0').loc[list(map(int,row.ids.split()))].sort_values('t')
 return p
def fit_one(rq):
 rank,q=rq
 f=load(rank);t,z=ar(f);start=t[0];end=t[-1]
 def res(p):
  d=kxy(p,q,t)-z
  return np.r_[d.real,d.imag]
 bounds=([np.log(137.),-12.,-8.,start-130,-1],[np.log(9000),12.,8.,start,1])
 def run(a,w,lag,c):
  p=np.array([np.log(a),0.,w,start-lag,c])
  p[1]=np.angle(np.sum(z*np.conj(kxy(p,q,t))))
  ls=least_squares(res,p,bounds=bounds,max_nfev=250,ftol=1.e-10,xtol=1.e-10)
  P,a,e,depth,xy=kxy(ls.x,q,t,True)
  err=abs(xy-z)
  return dict(rank=rank,q=q,a=a,P=P,e=e,Om_xy=ls.x[1],omega=ls.x[2],tp=ls.x[3],cosi=ls.x[4],rms=np.mean(err**2)**.5,maxerr=max(err),minabsdepth=min(abs(depth)),conv=ls.success,nfev=ls.nfev)
 tr=[run(a,w,lag,c) for a,lag in [(350.,3.),(900.,6.),(250.,9.)] for w in [0,1.1,-1.1] for c in [.15,-.75]]
 k=min(tr,key=lambda v:v['rms'] if v['tp']+v['P']>end else 1.e9)
 print(rank,q,round(k['rms'],2),round(k['maxerr'],2),round(k['tp'],2),round(k['P'],2),k['conv'],flush=True)
 return k
def predict(row,ts):return kxy([np.log(row.a),row.Om_xy,row.omega,row.tp,row.cosi],row.q,ts)
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(2) as pool:
  rows=list(pool.map(fit_one,[(r,q) for r in [4,6] for q in [6.,8.5,50.,100.,300.]]))
 d=pd.DataFrame(rows);d.to_csv('examples.csv',index=False,float_format='%.13f')
 p=[]
 for row in d.itertuples():
  f=load(row.rank);t,z=ar(f);xy=predict(row,t)
  for i,(zz,xx) in enumerate(zip(z,xy)):p.append(dict(rank=row.rank,q=row.q,key=f.key.iloc[i],t=t[i],east=zz.real,north=zz.imag,fit_E=xx.real,fit_N=xx.imag,err=abs(xx-zz)))
 pd.DataFrame(p).to_csv('resid.csv',index=False,float_format='%.9f')
