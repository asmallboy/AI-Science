"""Generate positions from Gillessen et al. (2017), Tables 3 and 4, with supplementary GRAVITY elements."""
from positions import *
import re
import pandas as pd
def generate():
 orbit=[];motion=[]
 for line in open('tables.txt'):
  line=line.replace('−','-').strip()
  if not re.match(r'^S\d+\s',line):continue
  name=line.split()[0]
  if '(' not in line:
   if name=='S111':continue
   v=re.findall(r'[-+]?\d+\.?\d*',line[len(name):])
   if len(v)!=16:print('bad',name,v)
   else:orbit.append([name,*np.array(v,float)[:15:2]])
  else:
   v=re.findall(r'\(([-+]?\d+\.?\d*) ',line)
   if len(v)==4:v=v[:2]+[0]+v[2:]+[0]
   if len(v)!=6:print('bad',name,v)
   else:motion.append([name,*map(float,line.split()[1:3]),*map(float,v)])
 pd.DataFrame(orbit,columns='name a e i O w tp P K'.split()).to_csv('orbit.csv',index=False)
 pd.DataFrame(motion,columns='name K t0 x vx ax y vy ay'.split()).to_csv('motion.csv',index=False)
if __name__=='__main__':generate()
o=pd.read_csv('orbit.csv');m=pd.read_csv('motion.csv')
gravity={'S2':[125.02,.88444,134.67,228.21,66.279,2018.3789],'S29':[390.25,.96880,144.24,4.9259,203.68,2021.4102],'S38':[142.49,.81807,168.69,122.43,40.065,2022.6843],'S55':[104.24,.72980,159.59,319.43,327.77,2009.4738]}
def cat(t,modern=True):
 t=float(t)
 i,O,w=np.deg2rad(o[['i','O','w']].to_numpy().T)
 M=2*pi*(t-o.tp.values)/o.P.values;e=o.e.values;a=o.a.values*1000
 E=M+.85*e*np.sign(np.sin(M))
 for _ in range(10):E-=(E-e*sin(E)-M)/(1-e*cos(E))
 X,Y=a*(cos(E)-e),a*sqrt(1-e*e)*sin(E)
 x,y=X*cos(w)-Y*sin(w),X*sin(w)+Y*cos(w)
 sky=x*sin(O)+y*cos(i)*cos(O)+1j*(x*cos(O)-y*cos(i)*sin(O))
 dt=t-m.t0.values
 p=(m.x+dt*m.vx+dt**2*m.ax+1j*(m.y+dt*m.vy+dt**2*m.ay)).values
 b=pd.DataFrame(dict(star=np.r_[o.name,m.name],K=np.r_[o.K,m.K],pos=np.r_[sky,p])).set_index('star')
 if modern:
  for n,param in gravity.items():
   pt=pred(param,np.array([t]),1,True)[0]
   b.loc[n,'pos']=complex(*pt)
 return b
if __name__=='__main__':print(len(o),len(m),cat(2008.42).nsmallest(10,'K'))
