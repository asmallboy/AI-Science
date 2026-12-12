from chart import *
def additional(t):
 # Peissker et al. 2020 Table 1, 2022 Table 2
 others={'S62_P':[3.588,.976,72.76,42.62,122.61,2003.33,9.9],'S4711':[3.002,.768,114.71,131.59,20.10,2010.85,7.6],'S4712':[18.038,.364,117.28,238.08,166.38,2007.12,112.0],'S4713':[8.016,.351,111.07,301.97,195.06,2000.03,33.2],'S4714':[4.079,.985,127.70,357.25,129.28,2017.29,12.],'S4715':[5.756,.247,129.80,359.99,282.15,2008.05,20.2],'S4716':[1.94,.756,161.13,2.25,153.55,2017.41,4.0]}
 names={}
 for name,(a,e,i,w,O,tp,P) in others.items():
  a*=206264.806/8000
  i,O,w=np.deg2rad([i,O,w])
  M=2*pi*(t-tp)/P
  E=M+.85*e*np.sign(np.sin(M))
  for _ in range(10):E-=(E-e*sin(E)-M)/(1-e*cos(E))
  X,Y=a*(cos(E)-e),a*sqrt(1-e*e)*sin(E)
  x,y=X*cos(w)-Y*sin(w),X*sin(w)+Y*cos(w)
  names[name]=x*sin(O)+y*cos(i)*cos(O)+1j*(x*cos(O)-y*cos(i)*sin(O))
 names['S301']=complex(*pred([83.,.9832,124.09,73.8,293.4,2023.126],np.array([t]),1,True)[0])
 for name,u in [('S42_new',[411.42,.77385,39.57,309.6,48.29,2022.12]),('S60_new',[489.21,.77733,126.6,178.03,30.43,2023.62])]:names[name]=complex(*pred(u,np.array([t]),1,False)[0])
 return names
def build(df):
 parts=[]
 for name,t in df.groupby('label'):
  yr=t.t.iloc[0];b=cat(yr);z=t.east.values+1j*t.north.values;ex=additional(yr)
  b0=cat(yr,False)
  d=abs(z[:,None]-np.array(list(ex.values())))
  sep=np.min(abs(z[:,None]-b.pos[b.K<15.65].values),axis=1)
  t=t.copy()
  t['other']=np.array(list(ex.keys()))[d.argmin(axis=1)]
  t['other_d']=d.min(axis=1);t['d_bright']=sep
  t['legacy_d']=np.min(abs(z[:,None]-b0.pos.values),axis=1)
  parts.append(t)
 a=pd.concat(parts)
 a['accepted']=(a.flux>=.025)&(a.score>=5)&(a.ratio>.6)&(a.split_mas<=8)&(a.fwhm<=74)&(a.rho<=350)&(a.rho>=50)&(a.floor<.022)
 a['isolated']=a.accepted&(a.distance>30)&(a.legacy_d>30)&(a.other_d>25)&(a.d_bright>65)&(a.bright_sep>57)
 return a
if __name__=='__main__':
 a=build(pd.read_csv('peaks.csv'));a.to_csv('tab.csv',index=False,float_format='%.5f')
 v=a[a.isolated&(a.d_bright>100)]
 print(a.accepted.sum(),a.isolated.sum(),len(v))
 print(v.sort_values('score',ascending=False)[['label','east','north','flux','score','distance','match']].head(22).round(2).to_string(index=False))
