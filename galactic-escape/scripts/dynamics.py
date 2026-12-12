"""Covariance-aware Monte Carlo. Distances in kpc, speeds in km/s, time in Myr."""
import json
import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid
from galpy.potential import MWPotential2014, evaluatePotentials
from scripts.controls import ROOT,RAW,K,sun,pos0,vectors
from scripts.screen import screen

MODELS=['MW14','I13II','I13III']
MW_LIMIT=evaluatePotentials(MWPotential2014,1e10,0.,use_physical=False)
OUT=ROOT/'processed-data'
# Inputs to the physical scenarios, kept separate from the survey screening values.
FOCUS=[1,18,9,2,3,4,0,5,10]
from functools import lru_cache
@lru_cache
def external():
    s=pd.read_csv(ROOT/'catalogs/rv_inputs.csv')
    return {int(row['index']):(row.rv,row.rv_err,row.rv_source) for _,row in s.iterrows()}
def phi_irr(xyz,model):
    # Irrgang et al. 2013 Table 1, G*M_gal=100 kpc (km/s)^2.
    if model=='I13II':
        bmass,bs,dmass,da,db,hmass,hs=175,.184,2829,4.85,.305,69725,200.
    else:
        bmass,bs,dmass,da,db,hmass,hs=439,.236,3096,3.262,.289,142200,45.02
    r=np.linalg.norm(xyz,axis=-1)
    R2=xyz[...,0]**2+xyz[...,1]**2
    disk=dmass/np.sqrt(R2+(da+np.hypot(xyz[...,2],db))**2)
    halo=hmass*np.arcsinh(hs/r)/hs if model=='I13II' else hmass*np.log1p(r/hs)/r
    return -100*(bmass/np.hypot(r,bs)+disk+halo)

def escapes(p):
    phi=evaluatePotentials(MWPotential2014,np.hypot(p[...,0],p[...,1])/8,p[...,2]/8,use_physical=False)
    return np.sqrt(np.stack([2*(MW_LIMIT-phi)*220**2,-2*phi_irr(p,'I13II'),-2*phi_irr(p,'I13III')],axis=-1))

def covariance(r):
    keys=['ra','dec','parallax','pmra','pmdec']
    sigma=np.array([r[x+'_error'] for x in keys])
    cor=np.eye(5)
    for i,k in enumerate(keys):
        for j in range(i+1,5):
            cor[i,j]=cor[j,i]=r[k+'_'+keys[j]+'_corr']
    cov=cor*np.outer(sigma,sigma)
    np.linalg.cholesky(cov)
    return cov

def distances(p,sigma,u,L):
    logd=np.linspace(np.log(.001),np.log(180.),65536)
    d=np.exp(logd)
    logw=3*logd-d/L-.5*((p-1/d)/sigma)**2
    cdf=cumulative_trapezoid(np.exp(logw-logw.max()),logd,initial=0)
    return np.interp(u,cdf/cdf[-1],d)

def output_quantiles(obj,key,v):
    for suffix,val in zip(['16','50','84'],np.quantile(v,[.16,.50,.84])):
        obj[key+suffix]=float(val)

def draw(row,index,n,seed,L=1.35,zoffset=0.,delta_rv=0.,photometric=False):
    rng=np.random.default_rng(seed)
    cov=covariance(row)
    # Model an additional independent 10 microarcsec zero-point uncertainty.
    cov[2,2]+=.010**2
    p=row.p_corr+zoffset
    u=rng.random(n)
    d=distances(p,np.sqrt(cov[2,2]),u,L)
    if photometric:
        d=np.full(n,row.distance_gspphot/1000)
    keep=[0,1,3,4]
    coeff=cov[keep,2]/cov[2,2]
    cond=cov[np.ix_(keep,keep)]-np.outer(coeff,cov[keep,2])
    # Conditional on true parallax in the joint normal likelihood.
    delta=(1/d-p)[:,None]*coeff+rng.standard_normal((n,4))@np.linalg.cholesky(cond).T
    ra=row.ra+delta[:,0]/(3.6e6*np.cos(np.radians(row.dec)))
    dec=row.dec+delta[:,1]/3.6e6
    ma=row.pmra+delta[:,2]
    md=row.pmdec+delta[:,3]
    rv,err,label=external().get(index,(row.radial_velocity,row.radial_velocity_error,'Gaia DR4'))
    if not np.isfinite(rv) or err is None or not np.isfinite(err):
        label='unknown'
        rv=err=np.nan
    rv_draw=rv+delta_rv+err*rng.standard_normal(n)
    solar=rng.normal(sun,[1.5,5.,1.],(n,3))
    origin=rng.normal(pos0,[.035,0.,.004],(n,3))
    x,v,low=vectors(ra,dec,d,ma,md,rv_draw,solar,origin)
    esc=escapes(x)
    is_floor=label=='unknown'
    speed=low if is_floor else np.linalg.norm(v,axis=1)
    obj=dict(index=index,source_id=row.source_id,n=n,velocity='floor' if is_floor else '6D',
             rv_source=label,rv=rv,rv_err=err,L=L,zoffset=zoffset,delta_rv=delta_rv,photometric=photometric)
    for key,val in [('d',d),('v',speed),('floor',low),('vt',K*d*np.hypot(ma,md))]:
        output_quantiles(obj,key,val)
    if not is_floor:
        output_quantiles(obj,'helio',np.hypot(K*d*np.hypot(ma,md),rv_draw))
    for j,k in enumerate(MODELS):
        output_quantiles(obj,k+'_esc',esc[:,j])
        hits=speed>esc[:,j]
        obj[k+'_P']=hits.mean()
        obj[k+'_half_diff']=abs(hits[:n//2].mean()-hits[n//2:].mean())
        obj[k+'_p_light']=(speed>esc[:,j]*np.sqrt(.90)).mean()
        obj[k+'_p_heavy']=(speed>esc[:,j]*np.sqrt(1.10)).mean()
        if hits.any():
            obj[k+'_vinf_cond']=np.median(np.sqrt(speed[hits]**2-esc[hits,j]**2))
    for j,k in enumerate(['x','y','z']):
        obj[k]=np.median(x[:,j])
        obj['v'+k]=np.median(v[:,j])
    return obj,speed,x,v

def run():
    t=pd.read_csv(OUT/'check.csv',dtype={'source_id':str})
    main,scenarios,distributions=[],[],{}
    positions={}
    for i in FOCUS:
        row=t.loc[i]
        seed=20261212+i
        o,s,x,v=draw(row,i,100000,seed)
        main.append(o)
        positions[i]=np.column_stack((x[:256],v[:256]))
        counts,edges=np.histogram(s,bins=100)
        distributions[i]=dict(edges=edges.tolist(),counts=counts.tolist())
        for opt in [dict(L=.5),dict(L=5),dict(zoffset=.03),dict(zoffset=-.03),dict(photometric=True)]:
            scenarios.append(draw(row,i,10000,seed,**opt)[0])
        if i in [3,4]:
            for dv in [-80.,-20.]:
                scenarios.append(draw(row,i,10000,seed,delta_rv=dv)[0])
        if i in [0,5]:
            # Null sensitivity, not an observed alternative RV.
            scenarios.append(draw(row,i,10000,seed,delta_rv=-o['rv'])[0])
    df=pd.DataFrame(main)
    df.to_csv(OUT/'kinematics.csv',index=False)
    pd.DataFrame(scenarios).to_csv(OUT/'sensitivity.csv',index=False)
    (OUT/'velocity_histograms.json').write_text(json.dumps(distributions))
    np.savez_compressed(OUT/'phase_samples.npz',**{str(i):v for i,v in positions.items()})
    print(df[['index','velocity','rv','d50','v16','v50','v84','MW14_esc50','I13II_esc50','I13III_esc50','MW14_P','I13II_P','I13III_P']].round(3).to_string(index=False))
    print('Max half difference',df.filter(like='_half_diff').max().max())
if __name__=='__main__':
    run()
