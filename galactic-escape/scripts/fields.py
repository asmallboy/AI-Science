"""Blind source extraction for two real cross-mission fields. Pixels are zero-based."""
from pathlib import Path
import asdf
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import sep
from scripts.archive import ROOT,RAW

OUT=ROOT/'processed-data'
FILES={'f125':'hst/iboa08030_drz.fits','f160':'hst/iboa08040_drz.fits',
       'f200':'jwst/jw05893011005_02101_00005_nrcb4_i2d.fits',
       'f356':'jwst/jw05893011005_05101_00002_nrcblong_i2d.fits',
       'f606':'hst/jffu0a010_drz.fits','c10':'hst/jbhm54010_drz.fits','c11':'hst/ibhm30030_drz.fits',
       'jw':'jwst/jw05893011005_03101_00001_nrcb4_i2d.fits','acs':'hst/j8pu3z010_drc.fits','vis':'euclid/vis1.bin',
       'h10':'hst/ib4103qoq_flt.fits','h11':'hst/ibia03tgq_flt.fits',
       'h14':'hst/icba01w2q_flt.fits','test':'hst/icba05cbq_flt.fits',
       'wfi':'roman/r0105401002001001024_0002_wfi13_f146_cal.asdf'}
CENTRES={'cosmos':(150.11632,2.20583),'bulge':(266.4168,-29.0078)}

def skypos(a,d,centre):
    a0,d0=centre
    return np.stack([(a-a0)*np.cos(np.radians(d0))*3600,(d-d0)*3600],axis=-1)
def image(k):
    file=RAW/FILES[k]
    if k=='wfi':
        with asdf.open(file) as f:
            r=f['roman']
            meta=r['meta']
            w=meta['wcs']
            # Crop only after the science-file WCS has confirmed overlap.
            x0,y0=1750,0
            data=np.array(r['data'][0:1300,x0:3700],dtype='f4')
            data[(r['dq'][0:1300,x0:3700]&3)>0]=np.nan
            tm=Time(meta['exposure']['start_time']).jyear
        return data,lambda x,y:w(x+x0,y+y0),tm
    with fits.open(file) as f:
        h=f[0] if k=='vis' else f[1]
        data=np.array(h.data,dtype='f4')
        w=WCS(h.header,fobj=f)
        tm=Time(f[0].header['MJD-OBS' if k=='vis' else 'EXPSTART'],format='mjd').jyear
        if k in ['h10','h11','h14','test']:
            data[(f['DQ'].data & (4+256+512+8192))!=0]=np.nan
    return data,w.pixel_to_world_values,tm

def extract(k):
    data,w,epoch=image(k)
    cosmos=k not in ['h10','h11','h14','test','wfi']
    centre=CENTRES['cosmos' if cosmos else 'bulge']
    mask=~np.isfinite(data)
    data[mask]=np.nanmedian(data)
    back=sep.Background(data,mask=mask,bw=32,bh=32)
    data-=back
    # In the crowded field, a noise map alone would flood the segmentation.
    threshold=4.2 if cosmos else 2.6
    cat=sep.extract(data,threshold,err=back.rms(),mask=mask,minarea=5,
                    deblend_nthresh=32,deblend_cont=0.003 if cosmos else .001)
    x,y=cat['x'],cat['y']
    h,b=data.shape
    good=(x>9)&(x<b-10)&(y>9)&(y<h-10)&(cat['b']>.58)&(cat['a']<12)&(cat['b']>.35*cat['a'])&(cat['flag']<4)
    c=cat[good]
    x,y=c['x'],c['y']
    cx,cy,flag=sep.winpos(data,x,y,1.3,mask=mask)
    sane=(flag==0)&(np.hypot(cx-x,cy-y)<1.2)
    x=np.where(sane,cx,x)
    y=np.where(sane,cy,y)
    a,d=w(x,y)
    pos=skypos(a,d,centre)
    result=pd.DataFrame(dict(x=x,y=y,ra=a,dec=d,X=pos[:,0],Y=pos[:,1],epoch=epoch,
                  flux=c['flux'],peak=c['peak'],a=c['a'],b=c['b'],window=sane,flag=c['flag']))
    result=result[np.isfinite(result.X)&np.isfinite(result.Y)].reset_index(drop=True)
    result['nn']=cKDTree(result[['X','Y']]).query(result[['X','Y']],k=2)[0][:,1]
    print(k,len(result),round(epoch,4),result[['a','b','nn']].median().round(2).tolist(),flush=True)
    result.to_csv(OUT/(k+'.csv'),index=False)
    return result
def read(k):
    return pd.read_csv(OUT/(k+'.csv'))
def xy(t):
    return t[['X','Y']].to_numpy()
def pairs(a,b,r):
    dist,ib=cKDTree(b).query(a,k=2)
    ia=cKDTree(a).query(b)[1]
    ii=np.where((ia[ib[:,0]]==np.arange(len(a))) & (dist[:,0]<r))[0]
    return ii,ib[ii,0],dist[ii,1]
def initial(ref,obs):
    # Vote on the translation from unrelated bright-source subsets, before matching.
    a,b=[xy(t.nlargest(1400,'flux')) for t in (ref,obs)]
    delta=(a[:,None]-b[None,:]).reshape(-1,2)
    bins=np.arange(-5.05,5.1,.1)
    counts,_,_=np.histogram2d(*delta.T,bins=[bins,bins])
    index=np.unravel_index(np.argmax(counts),counts.shape)
    return bins[list(index)]+.05
def design(p):
    x,y=(p/60).T
    return np.column_stack([np.ones(len(x)),x,y,x*y,x*x,y*y])
def align(ref,obs,galaxies=False):
    a,b=xy(ref),xy(obs)
    shift=initial(ref,obs)
    adjusted=b+shift
    # Split by reference object: 20% excluded from every polynomial fit.
    train=np.arange(len(a))%5!=0
    if galaxies:
        train&=(ref.a.values>1.65)&(ref.nn.values>1.0)
    else:
        train&=(ref.nn.values>.42)
    for radius in [.35,.22,.15,.11,.09]:
        i,j,_=pairs(a,adjusted,radius)
        keep=train[i]
        if keep.sum()<12:
            raise ValueError(f'too few registration stars {keep.sum()} at offset {shift}')
        coef=np.linalg.lstsq(design(b[j[keep]]),a[i[keep]]-b[j[keep]],rcond=None)[0]
        adjusted=b+design(b)@coef
    i,j,second=pairs(a,adjusted,.55)
    diff=adjusted[j]-a[i]
    check=(i%5==0)&(np.linalg.norm(diff,axis=1)<.30)
    if galaxies: check&=ref.a.values[i]>1.65
    sig=1.4826*np.median(abs(diff[check]-np.median(diff[check],axis=0)),axis=0)
    print('align',shift,'N',len(i),'hold',check.sum(),'sigma mas',np.round(sig*1000,2),flush=True)
    tab=pd.DataFrame(dict(i=i,j=j,dx=diff[:,0],dy=diff[:,1],second=second,
                      residual=np.linalg.norm(diff,axis=1),excluded_fit=~train[i],
                      ref_epoch=ref.epoch[0],other_epoch=obs.epoch[0]))
    stats=dict(n=len(i),check=int(check.sum()),sigma_mas=(sig*1000).tolist(),coef=coef.tolist(),shift=shift.tolist())
    return tab,stats,adjusted
if __name__=='__main__':
    for k in FILES:
        extract(k)
    for k in ['vis','h11','h14','test','wfi']:
        print(k)
        align(read('acs' if k=='vis' else 'h10'),read(k),k=='vis')
