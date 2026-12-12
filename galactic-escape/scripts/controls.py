"""Control calculations. Coordinates in ICRS, distances in kpc, speeds in km/s."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Galactocentric
from astropy import units as u
from scripts.archive import ROOT,RAW
def table(key):
    return pd.read_csv(RAW/'tap'/(key+'.csv'),dtype={'source_id':str},low_memory=False)

# Astropy's v4.0 transform, evaluated on the Cartesian basis.
basis=SkyCoord(x=np.eye(3)[0]*u.kpc,y=np.eye(3)[1]*u.kpc,z=np.eye(3)[2]*u.kpc,
               representation_type='cartesian',frame='icrs')
frame=Galactocentric()
pos0=SkyCoord(x=0*u.kpc,y=0*u.kpc,z=0*u.kpc,representation_type='cartesian',frame='icrs').transform_to(frame).cartesian.xyz.value
rot=basis.transform_to(frame).cartesian.xyz.value-pos0[:,None]
sun=frame.galcen_v_sun.xyz.value
K=(u.au/u.yr).to(u.km/u.s)
def vectors(ra,dec,d,pmra,pmdec,rv,solar=sun,origin=pos0):
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    los=np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=-1)@rot.T
    east=np.stack([-np.sin(a),np.cos(a),np.zeros_like(a)],axis=-1)@rot.T
    north=np.cross(los,east)
    tv=K*np.asarray(d)[...,None]*(np.asarray(pmra)[...,None]*east+np.asarray(pmdec)[...,None]*north)
    transverse=tv+solar
    floor=transverse-(transverse*los).sum(axis=-1,keepdims=True)*los
    gcvel=transverse+np.asarray(rv)[...,None]*los
    return origin+np.asarray(d)[...,None]*los,gcvel,np.linalg.norm(floor,axis=-1)

def reference():
    ref=pd.read_csv(ROOT/'catalogs/reference.csv',dtype={'source_id':str},low_memory=False)
    gaia=pd.concat([table(k) for k in ['control_dr4','updated_dr4','hvs1']])
    t=ref.merge(gaia,on='source_id',how='left',validate='one_to_one')
    assert t.ra.notna().all()
    pos,vel,floor=vectors(t.ra,t.dec,t.d_kpc,t.pmra,t.pmdec,t.rv)
    t['vt_at_literature_d']=K*t.d_kpc*np.hypot(t.pmra,t.pmdec)
    t['gc_at_literature_d']=np.linalg.norm(vel,axis=1)
    t['floor_at_literature_d']=floor
    t[['x','y','z']]=pos
    t[['vx','vy','vz']]=vel
    sc=SkyCoord(ra=t.ra.values*u.deg,dec=t.dec.values*u.deg,distance=t.d_kpc.values*u.kpc,
                pm_ra_cosdec=t.pmra.values*u.mas/u.yr,pm_dec=t.pmdec.values*u.mas/u.yr,
                radial_velocity=t.rv.values*u.km/u.s).transform_to(frame)
    delta=np.max(abs(vel-sc.velocity.d_xyz.value.T))
    assert delta<1e-7 and np.all(t.gc_at_literature_d>=floor-1e-6)
    t['gaia_release']='DR4'
    t['novelty']='N4'
    t.loc[t.role=='negative','novelty']='N5'
    t['sci_context']=t.role.map({'positive':'文献高速对照','borderline':'文献边界对照','negative':'D'})
    print('max delta to Astropy',delta)
    print(t[['name','v_gc','gc_at_literature_d','floor_at_literature_d','radial_velocity']].round(2).to_string(index=False))
    t.to_csv(ROOT/'catalogs/known.csv',index=False)
    ordinary=table('ordinary')
    corrected=ordinary.parallax-ordinary.tentative_parallax_bias
    _,v,_=vectors(ordinary.ra,ordinary.dec,1/corrected,ordinary.pmra,ordinary.pmdec,ordinary.radial_velocity)
    ordinary['v_gc']=np.linalg.norm(v,axis=1)
    ordinary.to_csv(ROOT/'validation/ordinary.csv',index=False)
    print(ordinary.v_gc.describe())
    wrong=table('control_dr2').set_index('source_id').loc['5932173855446728064']
    assert wrong.duplicated_source and wrong.radial_velocity < -600
    assert t.iloc[-1].gc_at_literature_d < 400
    return t
if __name__=='__main__':
    reference()
