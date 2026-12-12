from combine11 import *
x=pd.concat([pd.read_csv(name+'.csv') for name in ('input11','holdKp','holdHbb')],ignore_index=True)
x['batch']=x.batch.fillna('held');x.loc[x.batch=='held','in_stack']=x.ok
x['in_stack']=x.in_stack.astype(bool)
x['old_date']=x['old_date'].where(x['old_date'].notna(),False).astype(bool)
assert x['id'].is_unique and x.sha256.is_unique and x[x.ok].pixels.is_unique
z=pd.read_csv('../survey/files.csv.gz')
assert not x.sha256.isin(z.sha256).any()
x['split']=0
for _,g in x[x.in_stack].groupby(['date','band','batch']):
 j=g.sort_values('id').index;x.loc[j[:(len(j)+1)//2],'split']=1;x.loc[j[(len(j)+1)//2:],'split']=2
x.to_csv('inventory.csv',index=False)
g=x[x.in_stack].groupby(['date','band','source','batch']).agg({'id':'size','nref':'median','rms':'median','s2dist':'median','old_date':'first'})
print(g.round(2).to_string())
print(x.groupby('source').agg({'id':'size','bytes':'sum','ok':'sum','in_stack':'sum'}))
print(x.shape,len(x),x.bytes.sum(),x.ok.sum(),x.in_stack.sum(),x[x.in_stack&~x.old_date].shape)
h=pd.read_csv('review.csv');p=pd.read_csv('central.csv.gz')
for tag,v in h.groupby('tag'):
 print(tag,[(u.date.nunique(),len(u),u.N.sum()) for u in [v,v[~v.trained],v[v.converged==2],v[v.models==2],v[v.rlpass],v[v.allpass],v[(v.allpass)&~v.trained],v[v.fresh&v.allpass]]])
print(h[h.new].pivot_table(index=['key'],columns='tag',values=['models','rlpass'],aggfunc='first').to_string())
print('retries',sum(h.retried),'misses',sum(h.converged<2),sum(h.allpass&(h.original!=2)))
print(p[p.key.str.contains('hold')][['tag','band','m','a1','a2','g1','g2','d1','d2','split','ok1','ok2','passcheck','retry']].round(3).to_string(index=False))
