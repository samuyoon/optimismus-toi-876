from testcut import *
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.time import Time
from astropy.constants import c
import astropy.units as u
from functools import lru_cache
tid=32497972
a=json.load(open('predictions/32497972.json'))
p0,t0,d0=a['period'],a['center'],a['duration_h']/24
sectors=a['training_sectors']+[110]
def correct(s,t):
    d=fits.getdata(f'ffi/{tid}/{s}.fits')
    tff=d['TIME'];co=d['TIMECORR']
    y=np.unique(np.r_[np.arange(0,len(tff),40),len(tff)-1])
    v=SkyCoord(84.10967,-24.24487,unit='deg').cartesian.xyz
    ssc=(get_body_barycentric('earth',Time(tff[y]-co[y]+2457000,format='jd',scale='tdb')).xyz.T@v/c).to_value(u.s)/86400.
    return t-np.interp(t,tff,co)+np.interp(t,tff[y],ssc)
@lru_cache
def load(s,col='SAP_FLUX'):
    if s==110:
        t,f,dt=extract(tid,110,84.10967,-24.24487)
        return correct(s,t),f,dt,1.
    with np.load(f'data/{tid}/{s}.npz') as z:
        x=json.loads(str(z['meta']))
        good=np.isfinite(z['TIME']+z[col])&(z['QUALITY']==0)&(z[col]>0)
        t=z['TIME'][good];v=z[col][good].astype(float)
        y=(v/np.median(v)-1)*1e6
    return t,y,np.median(np.diff(t)),x['CROWDSAP'] if col=='SAP_FLUX' else 1.
def windows(s,col='SAP_FLUX',p=p0,tref=t0,d=d0,dtmult=2.7,degree=1,cut=True,controls=False):
    t,y,dt,crowd=load(s,col)
    valid=abs(phases(t,29.4829022,1457.39545))>.15
    if controls:valid&=abs(phases(t,p0,t0))>d0*.85
    if cut:
        for tc in [1448.18,2183.61]:valid&=abs(t-tc)>.15
    num=np.rint((t-tref)/p).astype(int)
    rec=[]
    for n in np.unique(num):
        tc=tref+n*p
        lo,hi=np.searchsorted(t,[tc-dtmult*d,tc+dtmult*d])
        idx=np.flatnonzero(valid[lo:hi])+lo
        if len(idx)<.5*d/dt:continue
        x=(t[idx]-tc)/d;f=y[idx]
        ref=abs(x)>.75
        if np.sum(x<-.75)<.43*d/dt or np.sum(x>.75)<.43*d/dt or np.sum(abs(x)<.5)<.60*d/dt:continue
        A=np.vander(x,degree+1,increasing=True)
        for it in range(3):
            V=np.linalg.pinv(A[ref])
            fit=A@(V@f[ref])
            residual=f-fit
            scatter=mad(residual[ref])
            if it<2:ref=(abs(x)>.75)&(abs(residual)<4.5*scatter)
        sel=ref|((abs(x)<=.75)&(abs(residual)<5*scatter))
        if np.sum(sel&(abs(x)<.5))<.58*d/dt:continue
        y0=residual/(1.+fit*1e-6)/crowd
        sd=mad(y0[ref])
        shape=trap(t[idx],p,tref,d,.105,dt)*sel
        w=shape/(shape@shape)
        dep=-y0@w
        err=sd*np.sqrt(w@w+np.sum((w@A@V)**2))
        rec.append([s,n,tc,dt,dep,err,sd,int(((shape>0)&sel).sum()),len(idx),crowd,t[idx][sel],y0[sel],x[sel],ref[sel]])
    return rec
def combine(sources=sectors,*args,**kwargs):
    cols="sector cycle btjd exp depth se rms in_count n_obs crowd t y x ref".split()
    r=[]
    for s in sources:
        ev=windows(s,*args,**kwargs)
        if not ev:continue
        errs=np.array([e[5] for e in ev])
        for u in ev:
            if np.isfinite(u[5]) and u[5]>0:
                fac=max(1.,np.median(errs)*.75/u[5]);u[5]*=fac;u[6]*=fac
                r.append(u)
    return pd.DataFrame(r,columns=cols)
def stat(v):
    if not len(v):return np.full(6,np.nan)
    y=v.depth.to_numpy();err=v.se.to_numpy();w=1/err**2
    m=np.average(y,weights=w);de=w.sum()**-.5
    chi=np.sqrt(np.sum(w*(m-y)**2)/max(len(v)-1,1))
    return np.array([len(v),m,de,m/de,chi,m/de/max(1,chi)])
def export():
    a=combine()
    out=a.drop(columns=['t','y','x','ref']).copy()
    out['weight']=1/out.se**2
    out.to_csv('checks/windows.csv',index=False)
    rows=[]
    for r in a.itertuples():
        rows.append(pd.DataFrame(dict(sector=r.sector,cycle=r.cycle,btjd=r.t,flux_ppm=r.y,noise_ppm=r.rms,baseline=r.ref.astype(int),delta_hr=r.x*d0*24,exposure_seconds=r.exp*86400)))
    pd.concat(rows,ignore_index=True).to_csv('checks/photometry.csv',index=False,float_format='%.10f')
    print('all',stat(a).round(2),'pos',sum(a.depth>0))
    for k,z in a.groupby('sector'):print(k,stat(z).round(2))
    for k,z in a.groupby(a.cycle%2):print('parity',k,stat(z).round(2))
    for k,z in a.groupby(np.digitize(a.btjd,[2000,2800,4240])):print('group',k,stat(z).round(2))
    for key,kw in [('half',dict(tref=t0+.5*p0)),('unmasked',dict(cut=False)),('quadratic',dict(degree=2)),('longer',dict(dtmult=3.6)),('shorter',dict(dtmult=2.)),('pdc',dict(col='PDCSAP_FLUX')),('exact15/7',dict(p=15/7,tref=t0+(np.median(a.cycle))*(p0-15/7)))]:
        print(key,stat(combine(**kw)).round(2))
    for key,b in [('no-110',a[a.sector<110]),('removeS108',a[a.sector!=108]),('first4',a[a.sector<98]),('last5',a[a.sector>=98]),('rawheldout',a[a.sector==110])]:print(key,stat(b).round(2))
    print('worst-drop',min(stat(a[a.sector!=s])[-1] for s in sectors),min(stat(a.drop(index=i))[-1] for i in a.index))
if __name__=='__main__':export()
