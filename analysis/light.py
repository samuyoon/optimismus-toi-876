import numpy as np, json,os,sys,time,math
import bottleneck as bn
from pathlib import Path
from scipy.ndimage import uniform_filter1d
from functools import lru_cache
@lru_cache
def eph():
    return json.load(open('eph.json'))
def mad(x):
    return 1.482602*bn.nanmedian(np.abs(x-bn.nanmedian(x)))
def phases(t,p,tc):
    z=(t-tc)/p
    return (z-np.rint(z))*p
def known(t,tid,sc=.75,exclude=()):
    keep=np.ones_like(t,bool)
    for nm,p,tc,h in eph().get(str(tid),[]):
        if nm in exclude: continue
        keep &= np.abs(phases(t,p,tc))>min(p*.11,h*sc/24+.005)
    return keep
def trend(t,v,w,dt):
    # Running robust median followed by iteratively reweighted local smoothing.
    cad=np.rint((t-t[0])*720).astype(int)
    size=cad[-1]+1
    hw=min(max(int(dt*360),12),size//2)
    yy=np.full(size,np.nan);yy[cad[w]]=v[w]
    m=bn.move_median(np.pad(yy,hw,constant_values=np.nan),2*hw+1,min_count=5)[2*hw:]
    valid=np.isfinite(m)
    if valid.sum()<10:return np.zeros_like(t)
    j=np.arange(size)
    m=np.interp(j,j[valid],m[valid])
    y0=np.where(np.isfinite(yy),yy,0)
    for itr in range(3):
        sigma=mad(yy-m)
        if not (sigma>0):break
        u=(y0-m)/(3.5*sigma)
        rw=(np.maximum(1.-u*u,0.0)**2)*np.isfinite(yy)
        def fil(x):
            return uniform_filter1d(uniform_filter1d(x,hw+1,mode='constant'),hw+1,mode='constant')
        d=fil(rw)
        m=np.where(d>.05,fil(y0*rw)/np.maximum(d,.05),m)
    return m[cad]
def flatten(path, mask=True,col='PDCSAP_FLUX',dt=1.12,omit=(),extra=(),apply_clip=True,edge=0.):
    tid=int(Path(path).parent.name)
    with np.load(path) as z:
        header=json.loads(str(z['meta']))
        f=z[col].astype(float)
        t=z['TIME'].astype(float)
        raw=np.isfinite(f+t)&(z['QUALITY']==0)&(f>0)
        if raw.sum()<700:return
        v=f[raw];t=t[raw]
    v=(v/bn.nanmedian(v)-1)*1e6
    good=known(t,tid,exclude=omit) if mask else np.ones(len(t),bool)
    for p,tc,d in extra:good&=np.abs(phases(t,p,tc))>d*.8
    if good.sum()<500:return
    m=trend(t,v,good,dt)
    y=(v-m)/(1.+m*1e-6)
    sc=mad(y[good])
    if (not np.isfinite(sc)) or sc<=0:return
    if apply_clip:
        good&=(y<4.6*sc)&(y>-10.*sc)
        bad_up=(y>8.*sc)
        if bad_up.any():
            good&=np.convolve(bad_up,np.ones(23),mode='same')<.5
    if edge>0:
        gaps=np.r_[0,1+np.where(np.diff(t)>.06)[0],len(t)]
        for lo,hi in zip(gaps[:-1],gaps[1:]):
            good[lo:hi]&=(t[lo:hi]>t[lo]+edge)&(t[lo:hi]<t[hi-1]-edge)
    if good.sum()<350:return
    qq=good
    sec=np.full(np.sum(qq),header['SECTOR'])
    return t[qq],y[qq],sec,sc
def get(tid,use=None,**kw):
    entries=[]
    for path in sorted(Path(f'data/{tid}').glob('*.npz'),key=lambda p:int(p.stem)):
        if use is not None and int(path.stem) not in use: continue
        a=flatten(path,**kw)
        if a is None:continue
        t,y,s,sc=a
        entries.append((t,y,s,np.full(len(t),sc)))
    if not entries:raise ValueError('missing/invalid data '+str(tid))
    t,y,s,sc=[np.concatenate(v) for v in zip(*entries)]
    if np.min(np.diff(t))<0:
        o=t.argsort();t,y,s,sc=t[o],y[o],s[o],sc[o]
    return t,y,s,sc
def binning(data,minutes=8):
    t,y,s,sc=data
    k=np.floor((t-t[0])*(1440./minutes)).astype(int)
    sel=np.r_[0,1+(k[1:]!=k[:-1]).nonzero()[0]]
    cnt=np.diff(np.r_[sel,len(k)])
    y=np.add.reduceat(y,sel)/cnt
    t=np.add.reduceat(t,sel)/cnt
    s=s[sel];sc=sc[sel]
    we=cnt/sc**2
    wd=we.copy()
    for lo,hi in zip(np.r_[0,1+np.where(s[:-1]!=s[1:])[0]],np.r_[1+np.where(s[:-1]!=s[1:])[0],len(s)]):
        b=max(2,round(58/minutes))
        if hi-lo<12*b:continue
        v=slice(lo,hi)
        val=bn.move_sum(y[v]*we[v],b,min_count=b)/np.sqrt(bn.move_sum(we[v],b,min_count=b))
        use=np.r_[np.zeros(b-1,bool),t[lo+b-1:hi]-t[lo:hi-b+1] < b*minutes/1440*1.24]
        scale=mad(val[use])
        if np.isfinite(scale):wd[v]/=max(1.,scale)**2
    return t,y,s,wd
