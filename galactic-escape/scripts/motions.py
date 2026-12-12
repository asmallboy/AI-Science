"""Search the images first. Reserve other dates for measuring prediction errors."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scripts.fields import FILES,OUT,RAW,read,extract,xy,skypos,CENTRES,align,pairs

def match(key,ref):
    b=read(key)
    matches,stats,coords=align(ref,b,key not in ['wfi','test','h11','h14'])
    matches.to_csv(OUT/f'match_{key}.csv',index=False)
    return matches,stats,coords

def shift_control(a,b,r):
    trials=[]
    for theta in np.linspace(0,2*np.pi,40,endpoint=False):
        i,_,_=pairs(a,b+3*np.array([np.cos(theta),np.sin(theta)]),r)
        trials.append(len(i))
    return float(np.mean(trials))

def cosmos(stats):
    ref=read('acs')
    v=read('vis')
    m,stats['vis'],vispos=match('vis',ref)
    ai,bj=m.i.values,m.j.values
    a,b=ref.iloc[ai].reset_index(drop=True),v.iloc[bj].reset_index(drop=True)
    dt=b.epoch-a.epoch
    m['mu_a']=m.dx*1000/dt
    m['mu_d']=m.dy*1000/dt
    m['compact']=(a.a/a.b<1.35)&(b.a/b.b<1.55)&(a.nn>1)&(m.second>1)
    m['test_motion']=m.compact&(m.residual>.15)
    stats['cosmos_shift']=shift_control(xy(ref),vispos,.55)
    gx=pd.read_csv(RAW/'tap/galaxies.csv')
    gx=gx[gx.otype.isin(['G','EmG','rG','AGN'])]
    galaxy_id=cKDTree(skypos(gx.ra,gx.dec,CENTRES['cosmos'])).query(xy(ref))[0]<.2
    m['catalog_galaxy_near']=galaxy_id[ai]
    control=(m.catalog_galaxy_near)&(m.i%5==0)&~m.test_motion
    stats['galaxy_control']={'n':int(control.sum()),'p50_95_mas':(m.residual[control].quantile([.5,.95])*1000).tolist()}
    # Select the largest round, isolated offset before testing Gaia or other dates.
    top=m[m.test_motion].nlargest(1,'residual').iloc[0]
    idx=int(top.i)
    stats['primary']=idx
    centre=xy(ref)[idx]
    rate=np.array([top.mu_a,top.mu_d])/1000
    rows=[]
    keys=['acs','vis','c10','jw','f606','c11','f125','f160','f200','f356']
    for key in keys:
        t=read(key)
        if key=='acs':
            coords=xy(t)
        elif key=='vis':
            coords=vispos
        else:
            _,stats[key],coords=match(key,ref)
        epoch=t.epoch[0]
        years=epoch-ref.epoch[0]
        pred=xy(a)+m[['mu_a','mu_d']].values*years/1000
        dd,jj=cKDTree(coords).query(pred)
        m['err_'+key]=dd
        m['near_'+key]=jj
        j=int(jj[top.name])
        pt=coords[j]
        err=np.linalg.norm(pt-centre-rate*years)
        # Translation-only local check uses matched reference galaxies, no target.
        i0,j0,_=pairs(xy(ref),xy(t),.24)
        offset=xy(t)[j0]-xy(ref)[i0]
        local=(galaxy_id[i0])&(i0!=idx)&(np.linalg.norm(xy(ref)[i0]-centre,axis=1)<55)
        local_delta=xy(t)[j]-centre-np.median(offset[local],axis=0)
        rows.append(dict(key=key,epoch=epoch,file=FILES[key],ref_i=idx,j=j,x=t.x[j],y=t.y[j],
                     dx_mas=(pt[0]-centre[0])*1000,dy_mas=(pt[1]-centre[1])*1000,
                     test_error_mas=err*1000,close=bool(err<.09),local_n=int(local.sum()),
                     local_dx_mas=local_delta[0]*1000,local_dy_mas=local_delta[1]*1000))
    epochs=pd.DataFrame(rows)
    epochs.to_csv(OUT/'cosmos_epochs.csv',index=False)
    # Post-selection comparison to propagated Gaia positions.
    gaia=pd.read_csv(RAW/'tap/cosmos_gaia.csv',dtype={'source_id':str})
    gaia=gaia.dropna(subset=['pmra','pmdec']).reset_index(drop=True)
    gp=skypos(gaia.ra,gaia.dec,CENTRES['cosmos'])+gaia[['pmra','pmdec']].values*(ref.epoch[0]-2017.5)/1000
    gd,gi=cKDTree(gp).query(xy(a))
    m['gaia_dist']=gd
    for c in ['source_id','pmra','pmdec']:
        m[c]=gaia[c].values[gi]
        m.loc[gd>.25,c]=None
    m[['ra','dec']]=a[['ra','dec']]
    m['mu_norm']=np.hypot(m.mu_a,m.mu_d)
    m.to_csv(OUT/'cosmos_motion.csv',index=False)
    # Estimate scatter conservatively from held-out morphology controls per coordinate.
    targets=epochs[epochs.key.isin(['acs','vis','c10','jw','f606'])&epochs.close]
    tt=targets.epoch.to_numpy()
    y=targets[['dx_mas','dy_mas']].to_numpy()
    fit=[]
    for dim in [0,1]:
        # 15 mas positional floor per epoch. Shared first-epoch error is an intercept.
        sig=np.array([15. if k=='acs' else max(15.,stats[k]['sigma_mas'][dim]) for k in targets.key])
        A=np.column_stack([np.ones(len(tt)),tt-2017.5])
        cov=np.linalg.inv((A.T/sig**2)@A)
        pars=cov@((A.T/sig**2)@y[:,dim])
        residual=y[:,dim]-A@pars
        fit.append(dict(offset=pars[0],mu=pars[1],sigma=np.sqrt(cov[1,1]),chi2=float(np.sum((residual/sig)**2)),
                        dof=len(tt)-2))
    stats['fit']=fit
    stats['pair_rate']=list(rate*1000)
    stats['base_ra_dec']=[ref.ra[idx],ref.dec[idx]]
    stats['heldout_c10']=int((m.test_motion&(m.err_c10<.09)).sum())
    stats['gaia_motion']=int((m.test_motion&m.source_id.notna()).sum())
    stats['blind_flags']=int(m.test_motion.sum())
    stats['compact']=int(m.compact.sum())
    # No positions at later dates contribute to the two-epoch predictions above.
    print('primary',idx,fit)
    print(epochs[['key','epoch','test_error_mas','local_n','local_dx_mas','local_dy_mas']].round(2).to_string(index=False))
    print(m[m.test_motion][['i','residual','err_c10','err_jw','err_f606','source_id']].round(3).to_string(index=False))

def bulge(stats):
    ref=read('h10')
    q,stats['wfi'],coords=match('wfi',ref)
    stats['bulge_shift']=shift_control(xy(ref),coords,.55)
    start=xy(ref)[q.i.values]
    motion=(coords[q.j.values]-start)/(read('wfi').epoch[0]-ref.epoch[0])
    q['mu_a']=motion[:,0]*1000
    q['mu_d']=motion[:,1]*1000
    q['mu_norm']=np.linalg.norm(motion,axis=1)*1000
    q['isolated']=(ref.nn.values[q.i]>.8)&(read('wfi').nn.values[q.j]>.8)&(q.second>.85)
    q['trial']=q.isolated&(q.mu_norm>=15)
    for key in ['h11','h14','test']:
        m,stats[key],other=match(key,ref)
        years=read(key).epoch[0]-ref.epoch[0]
        pred=start+motion*years
        distance,j=cKDTree(other).query(pred)
        q['err_'+key]=distance
        q['static_'+key]=np.linalg.norm(start-other[j],axis=1)
    q['passes']=q.trial&(q.err_h11<.06)&(q.err_h14<.065)&(q.err_test<.065)&(q.err_test<q.static_test)
    q.to_csv(OUT/'bulge_motion.csv',index=False)
    stats['bulge_trial']=int(q.trial.sum())
    stats['bulge_pass']=int(q.passes.sum())
    print('bulge',len(q),q.trial.sum(),q.passes.sum())

def roman_gaia(stats):
    # Independent image catalogue field, distinct from crowded HST pointing.
    r=pd.read_parquet(next((RAW/'roman').glob('*.parquet')))
    t=pd.read_csv(RAW/'tap/wfi01Gaia.csv',dtype={'source_id':str})
    g=t[(t.ruwe<1.4)&t.unreliable_astrometry.eq(False)&(t.phot_g_mean_mag<19)&t.pmra.notna()].copy()
    centre=(268.54428,-28.68056)
    rp=skypos(r.ra,r.dec,centre)
    gp=skypos(g.ra,g.dec,centre)
    pred=gp+g[['pmra','pmdec']].values*(2026.706-2017.5)/1000
    i,j,_=pairs(pred,rp,.22)
    delta=rp[j]-pred[i]
    d0=np.median(delta[i%2==0],axis=0)
    sample=g.iloc[i].copy()
    sample['label']=r.label.values[j]
    sample['holdout']=i%2==1
    sample['resid_mas']=np.linalg.norm(delta-d0,axis=1)*1000
    sample['static_mas']=np.linalg.norm(rp[j]-gp[i]-d0,axis=1)*1000
    sample.to_csv(OUT/'wfi_gaia.csv',index=False)
    med=sample[sample.holdout][['resid_mas','static_mas']].median()
    stats['roman_gaia']=dict(rows=len(r),gaia=len(t),clean=len(g),pairs=len(i),hold=int(sample.holdout.sum()),
                             offset_mas=list(d0*1000),resid=med.resid_mas,static=med.static_mas)
if __name__=='__main__':
    stats={}
    cosmos(stats)
    bulge(stats)
    roman_gaia(stats)
    print(stats['roman_gaia'],stats['galaxy_control'])
    (OUT/'fields.json').write_text(json.dumps(stats,indent=2))
