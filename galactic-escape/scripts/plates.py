"""Astronomical plates from calibrated FITS, no synthetic source pixels."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from astropy.io import fits,ascii
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates
from scripts.fields import OUT,RAW,FILES,read,xy,design,CENTRES,image
from scripts.followup import move
from scripts.dynamics import FOCUS
import pandas as pd
from datetime import datetime
FIG=OUT.parent/'figures'
dark='#0a1a2c'
amber='#ffd382'
aqua='#61ebdf'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'white'})
def plate(n,w=3.0):
    fig,ax=plt.subplots(1,n,figsize=(n*w,w*1.16),facecolor=dark)
    fig.subplots_adjust(left=.012,right=.988,wspace=.04,top=.866,bottom=.03)
    return fig,ax
def show(ax,arr,title,s,bar):
    mask=np.isfinite(arr)
    q=np.nanmedian(arr)
    std=1.4826*np.nanmedian(abs(arr-q))
    vmin=q-2.6*std
    vmax=max(q+5*std,np.nanpercentile(arr,99.96))
    val=np.arcsinh(np.maximum(arr-vmin,0)/max(std*1.8,1e-12))
    ax.imshow(val,cmap='gray',interpolation='nearest',vmin=0,vmax=np.arcsinh((vmax-vmin)/max(std*1.8,1e-12)),extent=[s,-s,-s,s])
    ax.set_title(title,loc='left',fontsize=10,pad=6)
    ax.set_axis_off()
    ax.plot([s*.85,s*.85-bar],[-s*.84]*2,lw=1.6,color='white')
    ax.text(s*.85,-s*.76,str(bar)+'"',color='white',size=8)
def cut(d,w,a,b,grid):
    x,y=w.world_to_pixel_values(a+grid[0]/3600/np.cos(np.radians(b)),b+grid[1]/3600)
    return map_coordinates(d.astype('f4',copy=False),[y,x],order=1,cval=np.nan)
def archive_plates():
    t=pd.read_csv(OUT/'check.csv',dtype={'source_id':str})
    rows=[]
    for i in FOCUS:
        r=t.loc[i]
        fig,ax=plate(2,2.85)
        mass=RAW/f'2mass/{i}.fits.gz'
        pan=RAW/f'ps1/{i}.fits'
        cat=ascii.read(RAW/f'2mass/cat{i}.tbl',format='ipac')
        s=13 if i==10 else 9
        ra0,dec0=move(r,2009.) if i==10 else (r.ra,r.dec)
        grid=np.meshgrid(*[np.linspace(s,-s,240)]*2)
        for j,path in enumerate([mass,pan]):
            h=fits.getheader(path)
            w=WCS(h)
            if j==0:
                when=Time(datetime.strptime(str(h['UT_DATE']).zfill(6)+h['UT'],'%y%m%d%H:%M:%S.%f'))
                title='2MASS  J   /   '+when.isot[:10]
                closest=np.nan
                designation=''
                if len(cat):
                    a,d=move(r,when.jyear)
                    sep=SkyCoord(cat['ra'],cat['dec'],unit='deg').separation(SkyCoord(a,d,unit='deg')).arcsec
                    closest=sep.min()
                    designation=cat['designation'][sep.argmin()]
                row=dict(index=i,source_id=r.source_id,utc_2mass=when.isot,designation=designation,nearest_2mass_arcsec=closest)
            else:
                when=Time(h['MJD-OBS'],format='mjd')
                row['ps1_stack_header_mjd']=h['MJD-OBS']
                title='PS1   i   /   stack · '+str(int(when.jyear))
            a,d=move(r,when.jyear)
            arr=cut(fits.getdata(path),w,ra0,dec0,grid)
            show(ax[j],arr,title,s,3)
            ax[j].add_patch(Circle(((a-ra0)*np.cos(np.radians(dec0))*3600,(d-dec0)*3600),1.48 if j==0 else .92,fill=False,edgecolor=aqua,lw=.95))
            ax[j].plot((r.ra-ra0)*np.cos(np.radians(dec0))*3600,(r.dec-dec0)*3600,marker='+',ms=7,mew=.9,color=amber)
        row['ra_2030'],row['dec_2030']=move(r,2030)
        rows.append(row)
        fig.savefig(FIG/f'plate-{i}.png',dpi=135)
        plt.close(fig)
    table=pd.DataFrame(rows)
    table.to_csv(OUT/'plates.csv',index=False)
    print(table[['index','designation','nearest_2mass_arcsec']].round(3).to_string(index=False))

def photometry(data,x,y,r):
    # Aperture sums above median sky at 2.5-4 radii. Local scatter includes confusion.
    n=int(np.ceil(4*r+1))
    i,j=int(round(x)),int(round(y))
    if i<n or j<n or i>=data.shape[1]-n or j>=data.shape[0]-n:return np.nan
    d=data[j-n:j+n+1,i-n:i+n+1]
    yy,xx=np.mgrid[-n:n+1,-n:n+1]
    dist=np.hypot(xx+i-x,yy+j-y)
    bg=d[(dist>=2.5*r)&(dist<4*r)]
    signal=d[dist<r]
    if np.isfinite(signal).mean()<.95 or np.isfinite(bg).mean()<.8:return np.nan
    return np.nansum(signal-np.nanmedian(bg))
def cosmos():
    st=json.loads((OUT/'fields.json').read_text())
    base=xy(read('acs'))[st['primary']]
    a,d=CENTRES['cosmos']
    e=pd.read_csv(OUT/'cosmos_epochs.csv').set_index('key')
    rng=np.random.default_rng(42)
    results=[]
    for kgroup in [['acs','c10','vis','f606','jw'],['c11','f125','f160','f200','f356']]:
        fig,ax=plate(5,2.58)
        for j,key in enumerate(kgroup):
            data,_,when=image(key)
            with fits.open(RAW/FILES[key]) as ff:
                w=WCS(ff[0 if key=='vis' else 1].header,fobj=ff)
            def inv(grid):
                desired=base+grid
                native=desired.copy()
                if key!='acs':
                    for _ in range(4):native=desired-design(native)@st[key]['coef']
                return w.world_to_pixel_values(a+native[:,0]/3600/np.cos(np.radians(d)),d+native[:,1]/3600)
            s=1.04
            side=np.linspace(s,-s,220)
            grid=np.stack(np.meshgrid(side,side),axis=-1).reshape(-1,2)
            x,y=inv(grid)
            stamp=map_coordinates(data,[y,x],order=1,cval=np.nan).reshape(220,220)
            label={'acs':'HST 814','c10':'HST 814','vis':'Euclid VIS','jw':'JWST 115','f606':'HST 606','f200':'JWST 200','f356':'JWST 356','c11':'HST 140','f125':'HST 125','f160':'HST 160'}[key]
            show(ax[j],stamp,str(int(when))+'   '+label,s,.5)
            pred=np.array(st['pair_rate'])*(when-e.loc['acs','epoch'])/1000
            ax[j].add_patch(Circle(pred,.175,fill=False,lw=.95,edgecolor=aqua))
            ax[j].plot([0,0],[.19,.30],lw=1,color=amber)
            ax[j].plot([.19,.30],[0,0],lw=1,color=amber)
            xp,yp=inv(pred[None,:])
            scale=3600*np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
            radius=.15/scale
            flux=photometry(data,xp[0],yp[0],radius)
            ang=rng.uniform(0,2*np.pi,500)
            length=np.sqrt(rng.uniform(1.5**2,5**2,500))/scale
            rand=[photometry(data,xp[0]+np.cos(theta)*L,yp[0]+np.sin(theta)*L,radius) for L,theta in zip(length,ang)]
            noise=1.4826*np.nanmedian(abs(rand-np.nanmedian(rand)))
            results.append(dict(key=key,epoch=when,x=xp[0],y=yp[0],arcsec_pix=scale,flux_native=flux,n_valid=np.isfinite(rand).sum(),noise_mad=noise,contrast=(flux-np.nanmedian(rand))/noise,fraction_brighter=np.nanmean(np.asarray(rand)[np.isfinite(rand)]>flux)))
        fig.savefig(FIG/('cosmos.png' if kgroup[0]=='acs' else 'cosmos_extra.png'),dpi=159)
        plt.close(fig)
    ap=pd.DataFrame(results)
    ap.to_csv(OUT/'apertures.csv',index=False)
    print(ap[['key','contrast','fraction_brighter']].round(3))
def bulge():
    fig,ax=plate(3,3)
    ref=read('h10')
    stats=json.loads((OUT/'fields.json').read_text())
    m=pd.read_csv(OUT/'bulge_motion.csv')
    # Choose a central common patch of actual pairs for illustration.
    p=xy(ref)[m.i.values]
    base=p[np.argmin(np.linalg.norm(p-np.median(p,axis=0),axis=1))]
    s=8
    for j,key in enumerate(['h10','h14','wfi']):
        data,_,when=image(key)
        t=read(key)
        coord=xy(t)
        if key!='h10':coord=coord+design(coord)@stats[key]['coef']
        keep=np.linalg.norm(coord-base,axis=1)<22
        coeff=np.linalg.lstsq(design(coord[keep]-base),t[['x','y']].values[keep],rcond=None)[0]
        side=np.linspace(s,-s,256)
        grid=np.stack(np.meshgrid(side,side),axis=-1).reshape(-1,2)
        x,y=(design(grid)@coeff).T
        arr=map_coordinates(data,[y,x],order=1,cval=np.nan).reshape(256,256)
        show(ax[j],arr,('Roman WFI13 · F146' if key=='wfi' else 'HST · F153M')+'   /  '+str(int(when)),s,3)
    fig.savefig(FIG/'bulge.png',dpi=145)
    plt.close(fig)
if __name__=='__main__':
    FIG.mkdir(exist_ok=True)
    archive_plates()
    cosmos()
    bulge()
