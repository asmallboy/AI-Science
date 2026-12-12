"""DR4 survey selection and velocity tiers, with censored and rejected rows retained."""
import numpy as np
import pandas as pd
from scripts.controls import ROOT, RAW, table, vectors, K
from scripts.archive import digest

def distance_grid(p,e,L=1.35,n=1536):
    # Equal steps in log d; the extra power of d is the Jacobian.
    dist=np.geomspace(0.0005,180,n)
    logw=3*np.log(dist)-dist/L-0.5*((np.asarray(p)[...,None]-1/dist)/np.asarray(e)[...,None])**2
    cdf=np.exp(logw-np.max(logw,axis=-1,keepdims=True)).cumsum(axis=-1)
    return dist,cdf/cdf[...,-1,None]

def median_distance(p,e):
    d=np.empty(len(p))
    good=p>=5*e
    d[good]=1/p[good]
    ids=np.where(~good)[0]
    for i in range(0,len(ids),512):
        rows=ids[i:i+512]
        dist,cdf=distance_grid(p[rows],e[rows])
        d[rows]=dist[(cdf>=0.5).argmax(axis=1)]
    return d

def strict(t):
    return (t.unreliable_astrometry.eq(False) & t.tentative_parallax_bias.notna()
            & (t.ruwe<1.4) & (t.visibility_periods_used>=12) & (t.blended==0)
            & (t.ipd_frac_multi_peak<=2)& (t.ipd_gof_harmonic_amplitude<0.2) & (t.snr>=5)
            & (t.radial_velocity.isna() | ((t.radial_velocity_error<20)&(t.rv_nb_transits>=5)
             & (t.rv_single_outlier_probability.fillna(0)<.2) & ~t.rv_assumed_sb2.eq(True))))

def screen(t):
    t=t.copy()
    t['p_corr']=t.parallax-t.tentative_parallax_bias.fillna(0)
    t['snr']=t.p_corr/t.parallax_error
    t['mu']=np.hypot(t.pmra,t.pmdec)
    t['strict']=strict(t)
    t['mode']=np.where(t.radial_velocity.isna(),'floor','6D')
    # A grossly negative parallax, NULL, or a missing proper motion cannot rank.
    valid=(t.snr>=-5)&t.mu.notna()&(t.parallax_error>0)
    t['d']=np.nan
    t.loc[valid,'d']=median_distance(t.p_corr[valid].values,t.parallax_error[valid].values)
    t['vt']=K*t.d*t.mu
    _,v,lo=vectors(t.ra,t.dec,t.d,t.pmra,t.pmdec,t.radial_velocity)
    t['v_gc']=np.linalg.norm(v,axis=1)
    t['v_floor']=lo
    t['point']=t.v_gc.fillna(t.v_floor)
    conservative_d=1/(t.p_corr+2*t.parallax_error).where(t.p_corr+2*t.parallax_error>0)
    _,v2,lo2=vectors(t.ra,t.dec,conservative_d,t.pmra,t.pmdec,t.radial_velocity)
    t['rank_proxy']=np.where(t.radial_velocity.isna(),lo2,np.linalg.norm(v2,axis=1)-2*t.radial_velocity_error)
    t['status']=np.select([~valid,t.point<400,t.strict],['unusable','below400','strict'],'exploratory')
    return t

def run():
    chunks=[]
    for key in ['Apos','Aneg','Brun','BCfast','Aclean_uws','BCblue_uws','Arandom_uws','BCquality_uws']:
        path=RAW/'tap'/(key+'.csv')
        if path.is_file():
            v=table(key)
            print(key,len(v))
            chunks.append(v.assign(batch=key))
    allrows=pd.concat(chunks,ignore_index=True)
    groups=allrows.groupby('source_id',sort=False).batch.agg('|'.join)
    t=allrows.drop_duplicates('source_id').copy()
    t['batch']=t.source_id.map(groups)
    t=screen(t)
    known=pd.read_csv(ROOT/'catalogs/known.csv',dtype={'source_id':str})
    t['known']=t.source_id.map(known.set_index('source_id').name)
    t['grade']=np.where(t.point>=400,'C','')
    t['novelty']=np.where(t.known.notna(),'N4','待查')
    t.to_csv(ROOT/'processed-data'/'screen.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    s=t[t.point>=400].sort_values('rank_proxy',ascending=False)
    s.to_csv(ROOT/'candidates'/'screened.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    counts=[]
    for (mode,strict_layer),v in t.groupby(['mode','strict']):
        for cutoff in [400,500,700,1000,1500,2000,3000]:
            counts.append(dict(mode=mode,strict=strict_layer,cutoff=cutoff,count=int((v.point>=cutoff).sum())))
    pd.DataFrame(counts).to_csv(ROOT/'processed-data'/'tiers.csv',index=False)
    print(len(allrows),len(t),t.status.value_counts(),pd.crosstab(t['mode'],t.status))
    print(s[s.strict].groupby('mode').head(6)[['source_id','mode','phot_g_mean_mag','bp_rp','snr','radial_velocity','radial_velocity_error','mu','point','rank_proxy','known']].round(2).to_string(index=False))
    c=screen(known)
    c['main_recovered']=c.source_id.isin(t.source_id)
    c['in_threshold']=c.point>=400
    c.to_csv(ROOT/'validation/control_recovery.csv',index=False)
    print('positive controls',c[c.role=='positive'][['main_recovered','in_threshold','strict']].sum())
    print('screened',len(s))
if __name__=='__main__':
    run()
