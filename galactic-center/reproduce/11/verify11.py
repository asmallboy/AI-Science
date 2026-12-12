"""Offline numerical checks for the report. Run in the extracted directory with Python 3 and NumPy, pandas, SciPy."""
from pathlib import Path
import hashlib,sys
for row in Path('checksums.txt').read_text().splitlines():
 h,k=row.split('  ',1);assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==h,k
print('SHA256 verified')
from combine11 import *
from sources import *
i=pd.read_csv('inventory.csv')
assert len(i)==i.id.nunique()==i.sha256.nunique()==296 and not i.sha256.isin(F.sha256).any()
assert i.ok.sum()==249 and i.in_stack.sum()==244 and i[i.in_stack].date.nunique()==9 and i[i.in_stack&~i.old_date].date.nunique()==6
assert set(i[i.in_stack&~i.old_date].date).isdisjoint(G.date)
assert not any(i[i.batch=='held'].id.isin(i[i.batch!='held'].id))
h,a=compileall()
assert len(h)==366 and h.converged.min()==2
for tag,n,q,r in [('M07',3,6,1),('T01',0,5,0),('T02',48,47,40)]:
 b=h[h.tag==tag]
 assert len(b)==122 and b.date.nunique()==104 and b.N.sum()==4523
 assert b[b.models==2].date.nunique()==n and b[b.rlpass].date.nunique()==q and b[b.allpass].date.nunique()==r
 print(tag,'joint, RL, intersection',n,q,r)
assert not h[(h.tag!='T02')&~h.trained].allpass.any()
c=pd.read_csv('forecast.csv');ts=c.t.to_numpy()
for tag in ['M07','T01']:
 z=pos(tag,ts);np.testing.assert_allclose(z,c[tag[0]+'_E']+1j*c[tag[0]+'_N'],atol=1e-5)
w=predict(orbs.loc[500],ts)
np.testing.assert_allclose(abs(w-pos('M07',ts)),c.M6_500,atol=1e-5)
f=pd.read_csv('dsummary.csv')
assert f.groupby(['tag','band']).g108test.sum().to_dict()=={('M07','Hbb'):6,('M07','Kp'):12,('T01','Hbb'):0,('T01','Kp'):0}
print('Tables and predictions verified')
if '--quick' not in sys.argv:
 from heldtest import run,testjobs
 j,o,p,v=run(testjobs())
 old=pd.read_csv('hr.csv')
 assert np.all(j.passcheck.values==old.passcheck.values)
 for k in ['a1','a2','d1','d2','g1','g2','split']:
  np.testing.assert_allclose(j[k],old[k],atol=1.e-5,rtol=1.e-5)
 for k in ['dist','peak']:
  np.testing.assert_allclose(o[k],pd.read_csv('hb.csv')[k],atol=1.e-5,rtol=1.e-5)
 import dual,tempfile,os
 orig=pd.read_csv('dual.csv')
 with tempfile.TemporaryDirectory() as d:
  src=Path.cwd()
  for k in ['central.csv.gz','holdKp.csv','holdHbb.csv','holdKp20200731.npz','holdHbb20200731.npz']:
   (Path(d)/k).write_bytes((src/k).read_bytes())
  try:
   os.chdir(d);dual.run();now=pd.read_csv('dual.csv')
  finally:os.chdir(src)
  for k in ['gain108','A','B']:np.testing.assert_allclose(now[k],orig[k],rtol=1e-5,atol=1e-5)
 print('Pixel replay verified for both 2020 July 31 held-out stacks')
