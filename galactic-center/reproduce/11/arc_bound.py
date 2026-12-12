"""Deterministic inequalities for a measured Kepler arc. Input t (Julian years), east/north (mas), no assumed line-of-sight velocity."""
import numpy as np, pandas as pd
from math import sin,cos,pi,asin,sqrt
from pathlib import Path
D=8.277
MU=1.3271244e11*4.297e6*31557600**2/(149597870.7*D)**3
v0=1.5*sqrt(2*MU)
def fall(x,speed):
 # time lower bound to reach zero starting at or above x, with inward speed at most speed (mas/yr)
 b=max(0.,1-max(0,speed)**2*x/(2*MU))
 f=(asin(sqrt(b))-sqrt(b*(1-b)))/b**1.5 if b>1.e-5 else 2/3
 return sqrt(x**3/(2*MU))*f
def test(t,z,d=15,deg=130,debug=False):
 u=np.exp(1j*np.deg2rad(deg));x=(z/u).real
 lo=x-d;hi=x+d;dt=np.diff(t)
 assert min(lo)>0 and min(dt)>0
 raw=(lo[:-1]**1.5+lo[1:]**1.5)/v0
 margin=raw-dt
 left=np.sqrt(2*MU/lo[:-1]); right=np.sqrt(2*MU/lo[1:])
 for i in np.flatnonzero(margin<=0):
  # Previous and following intervals are needed only where the elementary check was insufficient.
  for j in range(i-1,-1,-1):
   if margin[j]<=0:break
   T=t[i]-t[j]
   left[i]=min(left[i],(hi[j]-lo[i])/T+MU*T/(2*min(lo[j],lo[i])**2))
  for j in range(i+2,len(z)):
   if margin[j-1]<=0:break
   T=t[j]-t[i+1]
   right[i]=min(right[i],(hi[j]-lo[i+1])/T+MU*T/(2*min(lo[j],lo[i+1])**2))
 final=raw.copy()
 for i in np.flatnonzero(margin<=0):final[i]=fall(lo[i],left[i])+fall(lo[i+1],right[i])
 k=np.argmin(final-dt)
 j,h=np.triu_indices(len(z),1)
 cross=np.abs((z[j].conjugate()*z[h]).imag)
 H=np.maximum(0,cross-d*(abs(z[j])+abs(z[h]))-d*d)/(t[h]-t[j])
 m=H.argmax()
 guaranteed=(final-dt).min()>0
 if debug:print('critical',k, t[k:k+2],lo[k:k+2],left[k],right[k],raw[k],final[k],dt[k],H[m],j[m],h[m])
 return dict(n=len(t),eps=d,deg=deg,xmin=lo.min(),i=int(k),gapstart=t[k],gapend=t[k+1],left=left[k],right=right[k],gap=dt[k],escape=raw[k],refined=final[k],margin=(final-dt)[k],ok=guaranteed,i1=j[m],i2=h[m],h=H[m] if guaranteed else 0.,q=D*H[m]**2/(2*MU) if guaranteed else 0.)
def ar(a):return (a.t.values,a.east.values+1j*a.north.values)
def main():
 a=pd.read_csv('arc22.csv')
 t,z=ar(a)
 for i in ([],[14],[14,15],[0],[0,14],[0,-1],[0,14,15,-1]):
  print('omit',i)
  for d in [12,15,18,20,22]:
   w=test(np.delete(t,i),np.delete(z,i),d,deg=130)
   print(d,np.round([w[k] for k in ('gap','escape','refined','margin','h','q','i1','i2')],3))
if __name__=='__main__':main()
