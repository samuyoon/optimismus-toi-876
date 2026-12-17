"""Circular transit fit for target TIC 32497972. Requires the measured, individual-cadence local photometry in checks/.
All times BTJD. Barycentric correction for Sector 110 is computed separately in window876.py.
"""
import numpy as np,pandas as pd,json,sys
from pathlib import Path
from astropy.constants import au,R_sun,R_earth,G,M_sun
import batman,emcee
from scipy.ndimage import uniform_filter1d
from scipy.optimize import minimize
from time import perf_counter
A=json.load(open('predictions/32497972.json'))
P0,E0,D0=A['period'],A['center'],A['duration_h']/24
AU=(au/R_sun).value
RS=(R_sun/R_earth).value
KF=(G.value*M_sun.value*86400**2/(4*np.pi**2))**(1/3)/R_sun.value
XG=np.arange(-8400.,8400.1,10.)
def derived(v):
    dp,de,k,b,rs,ms,u1,u2=v
    period=P0+dp*1e-6;epoch=E0+de/1440
    ratio=KF*(ms*period**2)**(1./3)/rs
    return period,epoch,ratio
def profile(v):
    dp,de,k,b,rs,ms,u1,u2=v
    p,tc,a=derived(v)
    z=np.sqrt(b*b+(a*a-b*b)*np.sin(2*np.pi/86400/p*XG)**2)
    y=(batman._quadratic_ld._quadratic_ld(z,k,u1,u2,1)-1)*1e6
    return y
def model(v,seconds,exposure=120):
    y=profile(v);n=int(round(exposure/10))
    smooth=uniform_filter1d(y,n,mode='constant')
    return np.interp(seconds,XG-5,smooth,left=0,right=0)
def summary(samples):
    dp,de,k,b,rs,ms,u1,u2=samples.T
    p,epoch,ratio=derived(samples.T)
    a=ratio*rs/AU
    dur=p*(24/np.pi)*np.arcsin(np.sqrt(((1+k)**2-b*b)/(ratio**2-b*b)))
    duration_flat=p*(24/np.pi)*np.arcsin(np.sqrt(np.maximum(0,((1-k)**2-b*b)/(ratio**2-b*b))))
    radius=k*rs*RS
    mid=k**2*1e6*(1-u1*(1-np.sqrt(np.maximum(0.,1.-b*b)))-u2*(1-np.sqrt(np.maximum(0.,1.-b*b)))**2)/(1-u1/3.-u2/6.)
    rng=np.random.default_rng(6226)
    T=rng.normal(3904,60,len(k))
    F=(T/5772.)**4*rs**2/a**2
    Teq=T/np.sqrt(2*ratio)
    inclination=np.rad2deg(np.arccos(b/ratio))
    return pd.DataFrame(dict(period_days=p,btjd=epoch,radius_ratio=k,radius_earth=radius,b=b,a_rs=ratio,inclination_deg=inclination,a_au=a,depth_mid_ppm=mid,duration_h=dur,flat_h=duration_flat,instellation=F,teq_K=Teq,rs=rs,ms=ms,u1=u1,u2=u2))
class Evaluator:
    def __init__(self,data,path='checks/photometry.csv',scale=1.18):
        q=pd.read_csv(path)
        if data=='early':q=q[q.sector<=33]
        elif data=='late':q=q[q.sector>=98]
        elif data=='train':q=q[q.sector!=110]
        elif data=='ex108':q=q[q.sector!=108]
        elif data!='full':raise ValueError('data')
        x=q.delta_hr.values/24/D0
        z,l=np.unique(q.cycle,return_inverse=True)
        # Profile out the independent local intercept and slope. The saved residuals
        # already have a line subtracted. A further projection removes dependence on
        # noise in those fitted coefficients, assuming equal errors per cadence in each window.
        self.nu=len(z)
        sel=np.abs(x)<=.75
        w=1/(q.noise_ppm.values*scale)
        y=q.flux_ppm.values
        n=np.bincount(l)[l]
        xc=x-np.bincount(l,x)[l]/n
        aa=1./np.sqrt(n)
        bb=xc/np.sqrt(np.bincount(l,xc**2)[l])
        r=(y-np.bincount(l,y*aa)[l]*aa-np.bincount(l,y*bb)[l]*bb)*w
        self.w=w[sel]
        self.y=r[sel]
        self.c0=q.cycle.values[sel].astype(np.float64)*.0864
        self.tt=q.delta_hr.values[sel]*3600.
        self.A=aa[sel]
        self.B=bb[sel]
        self.l=l[sel]
        self.split=np.sum(q.sector.values[sel]<110)
    def delta(self,v):
        y=profile(v)
        x=self.tt-self.c0*v[0]-v[1]*60.+5.
        m=self.split
        yhat=np.empty_like(x)
        yhat[:m]=np.interp(x[:m],XG,uniform_filter1d(y,12,mode='constant'))
        if m<len(x):yhat[m:]=np.interp(x[m:],XG,uniform_filter1d(y,20,mode='constant'))
        z=yhat*self.w
        c=np.bincount(self.l,z*self.A)
        g=np.bincount(self.l,z*self.B)
        return z@self.y-.5*(z@z-c@c-g@g)
    def logp(self,v):
        dp,de,k,b,rs,ms,u1,u2=v
        # Restrict the fit to the local ephemeris mode found by the blind search.
        if abs(dp)>24 or abs(de)>16 or k<.001 or k>.065 or b<0 or b>1+k or min(rs,ms)<.38 or max(rs,ms)>.86 or u1<0 or u1+u2>1 or u1+2*u2<0:return -np.inf
        prior=-.5*(((rs-.600)/.017)**2+((ms-.590)/.020)**2+((u1-.34)/.15)**2+((u2-.22)/.15)**2)
        return prior+self.delta(v)
def mcmc(data,steps,seed=876,walkers=36):
    np.random.seed(seed)
    f=Evaluator(data)
    ini=[0.,0.,.018,.18,.600,.590,.34,.22]
    print(data,'epochs',f.nu,len(f.tt),'dlogL0',f.delta(ini))
    rnd=np.random.default_rng(seed)
    a=rnd.normal(ini,[2.,1.8,.0015,.12,.015,.016,.085,.075],size=(walkers,8));a[:,3]=rnd.uniform(.01,.5,walkers)
    time0=perf_counter()
    sampler=emcee.EnsembleSampler(walkers,8,f.logp)
    sampler.run_mcmc(a,steps,progress=False)
    print('runtime',round(perf_counter()-time0,1),'s','accept',np.mean(sampler.acceptance_fraction),'tau',np.round(sampler.get_autocorr_time(tol=0),1))
    discard=int(steps*.28)
    chain=sampler.get_chain(discard=discard,flat=True,thin=4)
    prob=sampler.get_log_prob(discard=discard,flat=True,thin=4)
    best=chain[np.argmax(prob)]
    print('best',best,'loglik gain',f.delta(best))
    r=summary(chain)
    fn='checks/fit_'+data+'_'+str(seed)
    np.savez_compressed(fn+'.npz',samples=chain,logp=prob,seed=seed,steps=steps,walkers=walkers,tau=sampler.get_autocorr_time(tol=0),best=best,delta_log_likelihood=f.delta(best))
    t=r.quantile([.025,.16,.5,.84,.975]).T
    print(t.to_string())
    t.to_csv(fn+'.csv')
    return sampler
if __name__=='__main__':
    mcmc(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 876)
