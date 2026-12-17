from light import *
from ctypes import CDLL,c_int,c_double,c_void_p
import pandas as pd
from scipy.signal import find_peaks
from functools import lru_cache
lib=CDLL(str(Path(__file__).with_name('fold.so').absolute()))
lib.fold.argtypes=[c_int,c_void_p,c_void_p,c_void_p,c_int,c_void_p,c_void_p,c_void_p,c_int,c_void_p]
lib.fold.restype=None
def pgrid(t,sf,pmin,pmax,oversampling=3.1):
    df=sf/(3.*np.ptp(t)*oversampling)
    u=np.arange(pmax**(-1./3.),pmin**(-1./3.),df)
    freq=np.ascontiguousarray(u**3)
    return freq
def search(bins,sf,pmin=.38,pmax=25.,osamp=3.1,freq=None,nbin=6):
    t,y,s,w=bins
    if freq is None:freq=pgrid(t,sf,pmin,pmax,osamp)
    q=sf*freq**(2./3.)
    q=np.minimum(.14,np.minimum(q,freq*.23))
    nb=np.ceil(nbin/q).astype(np.int32)
    durs=np.rint(np.minimum(q[:,None]*np.array([.46,.68,.90,1.17,1.5]),.165)*nb[:,None]).astype(np.int32)
    r=np.empty((len(freq),4))
    assert all(v.dtype==np.float64 and v.flags.c_contiguous for v in [t,w,y,freq])
    lib.fold(len(t),t.ctypes.data,w.ctypes.data,y.ctypes.data,len(freq),freq.ctypes.data,nb.ctypes.data,durs.ctypes.data,durs.shape[1],r.ctypes.data)
    return freq,r
def stats(bins,params):
    t,y,s,w=bins
    p,tc,d=params
    n=np.rint((t-tc)/p).astype(int)
    phi=t-(tc+n*p)
    i=np.abs(phi)<d*.5
    full=w[i].sum()
    if full<=0:return {}
    depth=-np.sum(y[i]*w[i])/full
    pieces=[]
    for what in [n,s]:
        a=what[i];z=np.r_[0,np.where(a[1:]!=a[:-1])[0]+1]
        W=np.add.reduceat(w[i],z)
        L=-np.add.reduceat(y[i]*w[i],z)
        wt=W/full
        sn=L/np.sqrt(W)
        contribution=L/np.sqrt(full)
        pieces.append((a[z],sn,wt,contribution))
    epochs,esn,ew,ev=pieces[0];sectors,ssn,sw,sv=pieces[1]
    def jack(wt,ct):
        if len(wt)<2:return 0
        return np.min((np.sum(ct)-ct)/np.sqrt(np.maximum(.0001,1.-wt)))
    odd=np.sum(ew[epochs%2==1]);dos=np.sum(ev[epochs%2==1])
    oddz=(dos-odd*ev.sum())/np.sqrt(max(1e-8,odd*(1-odd)))
    secmask=np.abs(phi)>p*.5-d*.5
    ss=-np.sum(w[secmask]*y[secmask])/np.sqrt(max(1.e-18,np.sum(w[secmask])))
    right=(np.abs(phi)<d*1.5)&~i
    side=np.sum(w[right]*y[right])/max(1.e-18,w[right].sum())
    return dict(signal=ev.sum(),depth=depth,ne=len(esn),npos=np.sum(esn>1.),nsec=len(ssn),secpos=np.sum(ssn>1.),best=np.max(esn),jack=jack(ew,ev),js=jack(sw,sv),oddz=oddz,secondary=ss,side=side,resid=np.sum((esn-ev.sum()*np.sqrt(ew))**2)/max(1,len(esn)-1),sdetail=' '.join(f'{j}={a:.1f}' for j,a in zip(sectors,ssn)))
def find(bins,sf,pmin=.38,pmax=25,osamp=3.1,limit=44,verbose=False):
    t,y,s,w=bins
    start=time.time()
    fq,r=search(bins,sf,pmin,pmax,osamp)
    if verbose: print('points',len(t),len(fq),round(time.time()-start,2))
    # pick competing peaks and order by weighted strength
    scores=r[:,0]
    peak_idx=find_peaks(scores,distance=max(3,int(1.5*osamp)))[0]
    ids=peak_idx[np.argsort(scores[peak_idx])[-min(len(peak_idx),limit*12):][::-1]]
    sols=[]
    for j in ids:
        f=fq[j];p=1/f
        if any(abs(f/x['freq']-1)<2e-4 for x in sols):continue
        sn,b0,db,dep=r[j]
        tc=t[0]+(b0%1)*p;d=p*db
        first=dict(freq=f,P=p,t0=tc,dur=d*24,bls=sn)
        q=stats(bins,(p,tc,d))
        if not q:continue
        sols.append({**first,**q})
        if len(sols)>=limit:break
    return pd.DataFrame(sols)
def factor(rad):return .07565*np.clip(rad,.12,1.8)**.68
def first(tid,rad,mask=True,edge=0.,dt=1.12,**kwargs):
    start=time.time()
    data=get(tid,mask=mask,edge=edge,dt=dt)
    b=binning(data,minutes=8 if rad<.56 else 10)
    if kwargs.get('verbose'): print('bin',round(time.time()-start,3),len(data[0]))
    z=find(b,factor(rad),**kwargs)
    z.insert(0,'tic',tid)
    z['rad']=rad
    return z
