"""Derived diagrams and numeric payloads for the offline report."""
from scripts.dynamics import OUT,ROOT,RAW
from scripts.controls import vectors
from astropy.io import fits
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import font_manager as fm
import json
F=ROOT/'figures'
if any(f.name=='Noto Sans CJK JP' for f in fm.fontManager.ttflist):
    plt.rcParams['font.family']='Noto Sans CJK JP'
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'axes.edgecolor':'#afc0c1','axes.labelcolor':'#496174','xtick.color':'#496174','ytick.color':'#496174','text.color':'#172d42','axes.unicode_minus':False})
ink='#142d45'
teal='#007a78'
red='#ba4d31'
def save(fig,name):
    fig.savefig(F/(name+'.png'),bbox_inches='tight',dpi=170,pad_inches=.09,transparent=True)
    plt.close(fig)
def charts():
    g=pd.read_csv(OUT/'screen.csv.gz',low_memory=False,dtype={'source_id':str})
    clean=g[(g.point>=400)&g.strict]
    x,v,_=vectors(clean.ra,clean.dec,clean.d,clean.pmra,clean.pmdec,clean.radial_velocity)
    # Rotate the full strict candidate set in the viewer. No invented disk stars.
    (OUT/'scene.json').write_text(json.dumps(np.column_stack([x,clean['mode'].eq('floor').values]).round(4).tolist(),separators=(',',':')))
    fig,ax=plt.subplots(figsize=(11,2.75))
    bins=np.histogram2d(g.dec,g.ra,bins=(72,216),range=[(-90,90),(0,360)])[0]
    cmap=LinearSegmentedColormap.from_list('paper',['#e7eeed','#b0d5d1','#348e89','#0d4262','#102439'])
    im=ax.imshow(np.log1p(bins),extent=(0,360,-90,90),aspect='auto',origin='lower',cmap=cmap)
    ax.set_xticks(np.arange(0,361,60))
    ax.set_yticks(np.arange(-90,91,45))
    ax.set_xlim(360,0)
    ax.set_xlabel('赤经   /   °')
    ax.set_ylabel('赤纬   /   °')
    ax.grid(color='white',lw=.5,alpha=.55)
    cb=fig.colorbar(im,ax=ax,pad=.02,aspect=14)
    cb.set_label('ln (1 + 源数)')
    save(fig,'coverage')
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(11,2.7),gridspec_kw={'wspace':.23})
    m=pd.read_csv(OUT/'cosmos_motion.csv')
    for q,col,lab in [(m[~m.compact],'#b4c5ce','未过形态切分'),(m[m.compact&~m.test_motion],teal,'紧致、位移小'),(m[m.test_motion],red,'待检验')]:
        ax.scatter(q.dx*1000,q.dy*1000,s=12,color=col,label=lab,alpha=.85,edgecolor='none')
    ax.add_patch(plt.Circle((0,0),150,fill=False,color=ink,ls='--',lw=.7))
    ax.annotate('1072',(-345,246),(-462,386),arrowprops=dict(arrowstyle='-',lw=.7,color=red),color=red)
    ax.set(xlabel='东向位移  /  mas',ylabel='北向位移  /  mas',xlim=(-560,560),ylim=(-560,560))
    ax.legend(loc='lower right',frameon=False,fontsize=8)
    inj=pd.read_csv(ROOT/'simulations/catalog_injection.csv')
    for (s,j),col in zip(inj.groupby('sigma_axis_mas'),[teal,ink,red]):
        ax2.plot(j.mu_mas_yr,j.rate_if_isolated*100,'.-',lw=1.5,ms=7,label=f'{int(s)} mas',color=col)
    ax2.set(xlabel='注入自行  /  mas/yr',ylabel='孤立样本找回率  /  %',ylim=(-3,104))
    ax2.legend(frameon=False,fontsize=9)
    ax2.grid(axis='y',alpha=.2)
    save(fig,'test')
    fig,ax=plt.subplots(figsize=(11,2.05))
    obs=pd.read_csv(ROOT/'catalogs/rv_inputs.csv').query("index==18").rv_source.iloc[0].split()[-1]
    l=fits.getdata(RAW/f'lamost/spec-{obs}.fits.gz',1)
    a,b,iv=[l[k].ravel() for k in ['WAVELENGTH','FLUX','IVAR']]
    ok=(iv>0)&np.isfinite(b)
    ax.plot(a,np.where(ok,b,np.nan),color=teal,lw=.55)
    ax.set_xlim(3750,9020)
    ax.set_ylim(*np.percentile(b[ok],[.05,99.95]))
    ax.set_xlabel('真空波长   /   Å')
    ax.set_ylabel('相对流量   /   产品单位')
    ax.text(.99,.92,f'LAMOST   DR12   /   {obs}',transform=ax.transAxes,ha='right',size=9)
    save(fig,'spectrum')
    dd=pd.read_csv(OUT/'distance_check.csv')
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(11,2.45),gridspec_kw={'wspace':.28})
    h=json.loads((OUT/'velocity_histograms.json').read_text())
    for i,col,lab in [(1,teal,'G01  下界'),(18,ink,'G18  总速'),(9,red,'G09  下界')]:
        u=h[str(i)]
        e=np.array(u['edges'])
        dens=np.array(u['counts'])/(1e5*np.diff(e))
        ax.fill_between((e[1:]+e[:-1])/2,dens*1000,alpha=.14,color=col)
        ax.plot((e[1:]+e[:-1])/2,dens*1000,color=col,lw=1.5,label=lab)
    ax.set(xlim=(320,1040),xlabel='银心速度  /  km/s',ylabel='密度 × 1,000')
    ax.legend(frameon=False,fontsize=8)
    t=pd.read_csv(OUT/'check.csv').iloc[1]
    grid=np.linspace(.6,1.95,250)
    curve=vectors(t.ra,t.dec,grid,t.pmra,t.pmdec,np.nan)[2]
    ax2.plot(grid,curve,color=ink,lw=1.5)
    ax2.set(xlabel='G01 距离  /  kpc',ylabel='银心下界  /  km/s',xlim=(.6,1.98))
    for m,c,offset in [(3,'BJ',(-30,6)),(1,'GSP',(7,-6)),(6,'[Fe/H] = 0',(-58,4)),(7,'-1',(-18,8)),(8,'-2',(-16,8))]:
        p=dd.iloc[m]
        ax2.plot(p.d_kpc,p.floor_kms,'o',color=red,ms=4)
        ax2.annotate(c,(p.d_kpc,p.floor_kms),xytext=offset,textcoords='offset points',fontsize=8)
    ax2.axhline(566.7,color=teal,lw=1,ls='--')
    ax2.text(1.92,518,'II 参考线',ha='right',size=8,color=teal)
    save(fig,'speed')
if __name__=='__main__':
    charts()
