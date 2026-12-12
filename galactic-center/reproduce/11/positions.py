import numpy as np
from numpy import sqrt,pi,cos,sin,arctan2
gm=1.3271244e11*4.297e6
au=149597870.7
c=299792.458
r=8.277
def pred(p,ts,sign=0,precess=False):
 a,e,i,O,w,tp=p
 i,O,w=np.deg2rad([i,O,w])
 T=2*pi*sqrt((a*au*r)**3/gm)/31557600
 z=0
 for j in range(1 if not sign else 7):
  M=2*pi*(ts-tp-z)/T
  E=M+0.85*e*np.sign(np.sin(M))
  for k in range(10):
   E-= (E-e*sin(E)-M)/(1-e*cos(E))
  X,Y=a*(cos(E)-e),a*sqrt(1-e*e)*sin(E)
  phi=arctan2(Y,X)+np.round(M/(2*pi))*2*pi
  w1=w+(3*gm/c**2/(a*r*au)/(1-e*e)*phi if precess else 0)
  x,y=X*cos(w1)-Y*sin(w1),X*sin(w1)+Y*cos(w1)
  z=sign*y*sin(i)*r*au/c/31557600
 return np.c_[x*sin(O)+y*cos(i)*cos(O),x*cos(O)-y*cos(i)*sin(O)]
