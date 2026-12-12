"""Static Irrgang II leapfrog integrations. Separations are geometric diagnostics."""
import json
import numpy as np
import pandas as pd
from scripts.dynamics import OUT,phi_irr
from scripts.controls import vectors,sun
CONV=0.001022712165045695 # kpc / Myr per km/s

def acc(x):
    r2=(x*x).sum(axis=-1)
    zfac=np.hypot(x[:,2],.305)
    disk=-282900/(r2-x[:,2]**2+(4.85+zfac)**2)**1.5
    radial=-17500/(r2+.184**2)**1.5-6972500/(r2*np.sqrt(r2+200**2))
    force=x*(radial+disk)[:,None]
    force[:,2]+=disk*x[:,2]*4.85/zfac
    return force

def integrate(initial,step=.05,span=50):
    # Orbits for LMC and SMC tracers; same static potential as the stars.
    clouds=[vectors(*args) for args in [(80.89,-69.756,49.6,1.910,.229,262.2),
                                        (13.187,-72.829,62.4,.772,-1.117,145.6)]]
    initial=np.vstack([initial,*[np.r_[x,v] for x,v,_ in clouds]])
    dt=-step*CONV
    x,v=initial[:,:3].copy(),initial[:,3:].copy()
    e0=phi_irr(x,'I13II')+.5*(v*v).sum(axis=1)
    a=acc(x)
    track=[]
    n=len(x)-2
    minima=np.full((n,3),np.inf)
    times=np.zeros_like(minima)
    cross=np.full((n,4),np.nan)
    for i in range(round(span/step)+1):
        if i%2==0:
            track.append(x.copy())
        for k,centre in enumerate((0,x[-2],x[-1])):
            d=np.linalg.norm(x[:n]-centre,axis=-1)
            flag=d<minima[:,k]
            minima[flag,k]=d[flag]
            times[flag,k]=i*step
        if i==round(span/step):
            break
        v+=.5*dt*a
        nxt=x+dt*v
        mask=(nxt[:n,2]*x[:n,2]<0)&np.isnan(cross[:,0])
        if mask.any():
            u=x[:n][mask]
            f=u[:,2]/(u[:,2]-nxt[:n][mask,2])
            pc=u[:,:2]+(nxt[:n][mask,:2]-u[:,:2])*f[:,None]
            cross[mask]=np.column_stack(((i+f)*step,pc,np.linalg.norm(pc,axis=1)))
        x=nxt
        a=acc(x)
        v+=.5*dt*a
    ef=phi_irr(x,'I13II')+.5*(v*v).sum(axis=1)
    energy=np.abs(ef-e0)/np.maximum(np.abs(e0),220**2)
    return np.column_stack((minima,times,cross,energy[:n])),np.asarray(track)

def run():
    k=pd.read_csv(OUT/'kinematics.csv',dtype={'source_id':str}).set_index('index')
    t=pd.read_csv(OUT/'check.csv',dtype={'source_id':str})
    samples=np.load(OUT/'phase_samples.npz')
    points,labels,main=[],[],[]
    for i,r in k.iterrows():
        x=t.loc[i]
        if r.velocity=='floor':
            # These are illustrative sightline hypotheses only.
            for rv in [-600,0,600]:
                p,v,_=vectors(x.ra,x.dec,r.d50,x.pmra,x.pmdec,rv)
                main.append(len(points))
                labels.append((i,r.source_id,rv,-1))
                points.append(np.r_[p,v])
        else:
            main.append(len(points))
            labels.append((i,r.source_id,np.nan,-1))
            p,v,_=vectors(x.ra,x.dec,r.d50,x.pmra,x.pmdec,r.rv)
            points.append(np.r_[p,v])
            for j,s in enumerate(samples[str(i)]):
                labels.append((i,r.source_id,np.nan,j))
                points.append(s)
    values,track=integrate(points)
    cols='gc_kpc lmc_kpc smc_kpc gc_myr lmc_myr smc_myr disk_myr disk_x disk_y disk_r energy_drift'.split()
    rows=pd.concat([pd.DataFrame(labels,columns=['index','source_id','assumed_rv','draw']),pd.DataFrame(values,columns=cols)],axis=1)
    rows.to_csv(OUT/'orbits.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    centre=rows.loc[main].copy()
    fine,_=integrate([points[i] for i in main],step=.025)
    centre['gc_step_difference']=abs(fine[:,0]-centre.gc_kpc.values)
    centre.to_csv(OUT/'orbit_summary.csv',index=False)
    keys=[str(labels[i][0])+(('_'+str(labels[i][2])) if np.isfinite(labels[i][2]) else '')for i in main]
    data=dict(zip(keys,track[:,main,:].transpose(1,0,2).round(5).tolist()))
    (OUT/'orbits.json').write_text(json.dumps(data))
    print(centre[['index','assumed_rv','gc_kpc','gc_myr','disk_myr','disk_r','lmc_kpc','smc_kpc']].round(3).to_string(index=False))
    print('energy and step',rows.energy_drift.max(),centre.gc_step_difference.max())
if __name__=='__main__':
    run()
