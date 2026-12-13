"""Four-epoch injections on supplied image arrays. No science data included.
The order is early reference, endpoint, first check, second check. For each
epoch give configure() a tuple (image, scale, radius, centres_px, jacobians,
flux_at_25_5, fwhm_px, scatter_arcsec, delta_year). Image arrays are (y, x)
and must have a full stamp available for each supplied centre. Centres have
shape (N,2), in (x,y) pixels, and Jacobians shape (N,2,2) in pixels per
arcsec. Use the same tangent-plane centres in all frames. block(i) returns
the index and a matrix ordered as SCENARIOS with ten integer count columns
(n, covered, both, old2, wide2, old3, wide3, old4, wide4, wrong4).
"""
import numpy as np
import sep

images = []
centres = []

def configure(epochs):
    global centres, images
    if len(epochs) != 4:
        raise ValueError('Exactly four calibrated epochs required')
    prepared = []
    for d, s, r, p, m, rate, width, sig, t in epochs:
        d = np.ascontiguousarray(d, dtype='f4')
        p, m = np.asarray(p), np.asarray(m)
        if p.shape != (len(p),2) or m.shape != (len(p),2,2) or not len(p):
            raise ValueError('Invalid centres or Jacobians')
        q = np.rint(p)
        if np.any(q < r) or np.any(q + r >= d.shape[::-1]):
            raise ValueError('Stamp outside the image')
        prepared.append((d,s,r,p,m,np.linalg.inv(m),rate,width,sig,t))
    if len({len(x[3]) for x in prepared}) != 1 or prepared[0][-1]!=0 or not prepared[1][-1]:
        raise ValueError('Check matched centres and time baseline')
    images = prepared
    centres = images[0][3]

RATES=np.array([0,5,10,15,20,25,30,40,50,70,90,110])
MAGS=np.array([23.5,24.5,25.,25.5,26.,26.5])
CASES=['field','neighbour','very_red','double_noise']
SCENARIOS=np.array(np.meshgrid(RATES,MAGS,np.arange(len(CASES)))).reshape(3,-1).T
Y,X=np.mgrid[-8:9,-8:9]

def add(img,p,flux,width,expo,rng):
    a,b=np.rint(p).astype(int)
    if min(a,b,*((np.array(img.shape)-1)-[b,a]))<8:return
    beta=2.6
    core=width/(2*np.sqrt(2**(1/beta)-1))
    kernel=(1+((X+a-p[0])**2+(Y+b-p[1])**2)/core**2)**(-beta)
    kernel*=flux/kernel.sum()
    if expo:kernel=rng.poisson(kernel*expo)/expo
    img[b-8:b+9,a-8:a+9]+=kernel

def run_stamp(l,ic,vel,mag,mode,neigh,rng):
    d,s,r,p,m,inv,f,w,sig,t=images[l]
    x,y=p[ic]
    a,b=round(x),round(y)
    stamp=d[b-r:b+r+1,a-r:a+r+1].copy()
    mask=~np.isfinite(stamp)|(stamp==0)
    if mask.mean()>.1:return None
    origin=p[ic]-[a-r,b-r]
    if mask.any():stamp[mask]=np.median(stamp[~mask])
    truth=vel*t
    loc=origin+m[ic]@(truth+rng.normal(0,sig*(2 if mode==3 else 1),2))
    if np.any(np.rint(loc)<0) or np.any(np.rint(loc)>=mask.shape[::-1]):return None
    if mask[round(loc[1]),round(loc[0])]:return None
    flux=f*10**(-.4*(mag-25.5))
    expo=[2028,0,480,800][l]
    if mode==1:add(stamp,origin+m[ic]@neigh,flux,w*1.15,expo,rng)
    if mode==2:flux*=[1,.55,1,.25][l]
    add(stamp,loc,flux,w*rng.uniform(.92,1.08),expo,rng)
    bg=sep.Background(stamp,mask=mask,bw=32,bh=32)
    stamp-=bg
    if not bg.globalrms>0:return None
    c=sep.extract(stamp,4.2,err=bg.rms(),mask=mask,minarea=5,deblend_nthresh=32,deblend_cont=.003)
    c=c[(c['b']>.58)&(c['a']<12)&(c['b']>.35*c['a'])&(c['flag']<4)]
    if not len(c):return np.empty((0,4))
    x,y=c['x'],c['y']
    cx,cy,flag=sep.winpos(stamp,x,y,1.3,mask=mask)
    good=(flag==0)&(np.hypot(cx-x,cy-y)<1.2)
    xy=np.stack([np.where(good,cx,x),np.where(good,cy,y)],axis=1)
    coord=(xy-origin)@inv[ic].T
    return np.column_stack([coord,c['a']/c['b'],np.linalg.norm(coord-truth,axis=1)])

def dist(t,p):return np.linalg.norm(t[:,:2]-p,axis=1)

def trial(v,mag,mode,rng):
    # Eligible only when field covers the injected trajectory. Denominator retained separately.
    phi,alpha=rng.uniform(0,2*np.pi,2)
    vel=np.array([np.cos(phi),np.sin(phi)])*(v/1000)
    neigh=np.array([np.cos(alpha),np.sin(alpha)])*rng.uniform(.18,.96)
    ic=rng.integers(len(centres))
    allcats=[run_stamp(l,ic,vel,mag,mode,neigh,rng)for l in range(4)]
    a,b,c,d=allcats
    count=np.zeros(10,dtype=np.int64)
    count[0]=1
    if any(z is None for z in allcats):return count
    count[1]=1
    if not len(a) or not len(b):return count
    i=a[:,3].argmin()
    u=a[i,:2]
    if a[i,3]>.10 or b[:,3].min()>.13:return count
    count[2]=1
    if a[i,2]>=1.35 or sum(dist(a,u)<1)>1:return count
    db=dist(b,u)
    for j in np.argsort(db):
        if not .15<db[j]<2.1 or b[j,2]>=1.55:continue
        if (np.delete(db,j)<1).any():continue
        delta=b[j,:2]-u
        correct=b[j,3]<.13
        old=db[j]<.55 and db.argmin()==j and dist(a,b[j,:2]).argmin()==i
        if correct:
            count[3]|=old
            count[4]=1
        if not len(c):continue
        dc=dist(c,u+delta*images[2][-1]/images[1][-1])
        if dc.min()>=.09:continue
        if correct and c[dc.argmin(),3]<.10:
            count[5]|=old
            count[6]=1
        if not len(d):continue
        dd=dist(d,u+delta*images[3][-1]/images[1][-1])
        if dd.min()>=.09:continue
        if correct and c[dc.argmin(),3]<.10 and d[dd.argmin(),3]<.10:
            count[7]|=old
            count[8]=1
        else:count[9]=1
    return count

def block(index):
    rng=np.random.default_rng(202612130000+index)
    stats=np.zeros((len(SCENARIOS),10),dtype=int)
    for it in range(3):
        for j in rng.permutation(len(stats)):
            v,mag,mode=SCENARIOS[j]
            stats[j]+=trial(v,mag,int(mode),rng)
    return index,stats
