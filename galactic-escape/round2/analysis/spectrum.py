"""Velocity kernels used for atmospheric templates and block-wise correlations.
Use a common wavelength convention. Wavelengths in angstroms, speeds in km/s.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d as smooth, median_filter
C = 299792.458

def air(w):
    s2=(1e4/w)**2
    return w/(1.+.0000834254+.02406147/(130.-s2)+.00015998/(38.9-s2))

def dop(v):return np.sqrt((1+v/C)/(1-v/C))

def coverage(w):
    good=(w>4830)&(w<8870)
    for l,u in [(5566,5587),(5760,6040),(6260,6320),(6358,6370),(6855,6970),(7150,7400),(7560,7710),(8100,8380)]:
        good&=(w<l)|(w>u)
    return good

def preprocess(w,f,e):
    good=coverage(w)&np.isfinite(f+e)&(e>0)
    median=np.interp(w,w[good],e[good])
    good&=e<2.4*median_filter(median,size=121)
    flux=np.interp(w,w[good],f[good])
    cont=smooth(median_filter(flux,size=33),18)
    good&=cont>0
    # High pass for velocity, amplitudes and residual scatter detailed separately.
    z=flux/cont
    z-=smooth(z,16)
    sn=np.nan_to_num(cont/e,nan=0,posinf=0,neginf=0)
    unc=np.zeros_like(sn)
    unc[good]=1/np.hypot(1/np.maximum(sn[good],.1),.035)
    z=np.clip(z,-.80,.80)
    return good,cont,z,unc**2

def tsmooth(wa,fl,hi):
    w0=np.arange(4500,9330,.23)
    f=np.interp(w0,wa,fl)
    if hi:f=smooth(f,1.04/.23)
    z=f/np.maximum(smooth(f,85),np.median(f)*.001)-1
    return w0,z,f
def matched(w,f,e,pair,vel):
    good,co,z,wt=preprocess(w,f,e)
    wo,zo,f0=pair
    pix=w[good];index=np.floor((pix-4700.)/60).astype(int)
    group=np.unique(index)
    a=np.array([np.interp(pix/dop(v),wo,zo) for v in vel])
    fy=wt[good]*z[good]
    cross=np.array([a[:,index==j]@fy[index==j]for j in group])
    norm=np.array([a[:,index==j]**2@wt[good][index==j] for j in group])
    return group,cross,norm
