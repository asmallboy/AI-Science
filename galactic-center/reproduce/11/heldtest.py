from joint11 import *
import deconv,trf11
def testjobs():
 js=[]
 for b in ['Kp','Hbb']:
  a=pd.read_csv('hold'+b+'.csv');n=int(a.ok.sum())
  assert n>=4
  js.append(('20200731_'+b+'_hold',20200731,b,'OI',n,'hold'+b+'20200731',None))
 return js
def run(js):
 rows=[];obs=[];psf=[];tiles={}
 for j in js:
  a,p=work(j);rows+=a;psf+=p
  r,g=deconv.solve(j);obs+=r;tiles.update(g)
 return pd.DataFrame(rows),pd.DataFrame(obs),pd.DataFrame(psf),tiles
if __name__=='__main__':
 js=testjobs()
 r,s,p,v=run(js)
 r.to_csv('hr.csv',index=False,float_format='%.9g')
 s.to_csv('hb.csv',index=False,float_format='%.9g')
 p.to_csv('hp.csv',index=False,float_format='%.9g')
 np.savez_compressed('hv.npz',**v)
 trf11.retry(js,'hr.csv','ht.csv')
 print(r[r.off.eq(0)][['key','tag','m','a1','a2','d1','d2','split','ok1','ok2','passcheck']].round(3).to_string(index=False))
 print(s.query('off==0 and step in [25,50]').groupby(['band','tag','step']).dist.max().unstack().round(2))
