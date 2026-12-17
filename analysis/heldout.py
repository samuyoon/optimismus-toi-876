from forecast import *
def preparedata(tid,sectors,col):
    d={}
    for sec in sectors:
        t,y=qlc(tid,sec,col)
        g=othermask(t,tid)
        d[sec]=(t[g],y[g],np.nanmedian(np.diff(t)))
    return d
def measure_events(d,p,tc,dur):
    """Return the individual events used in the original fixed-timing test."""
    ev=[]
    for s,(t,y,dt) in d.items():
        cycles=np.rint((t-tc)/p).astype(int)
        for n in np.unique(cycles):
            C=tc+p*n
            x=(t-C)/dur
            k=abs(x)<min(2.7,p*.48/dur)
            if k.sum()<8:continue
            xx=x[k];yy=y[k]
            o=np.abs(xx)>.75
            if (xx<-.75).sum()<2 or (xx>.75).sum()<2:continue
            if (np.abs(xx)<.5).sum()<.46*dur/dt:continue
            a=np.array([np.ones(len(xx)),xx]).T
            sel=o
            for i in range(3):
                c=np.linalg.lstsq(a[sel],yy[sel],rcond=None)[0]
                residual=yy-a@c
                sd=mad(residual[sel])
                sel=o&(np.abs(residual)<4.5*sd)
                if sel.sum()<5:break
            if sel.sum()<5:continue
            shape=trap(t[k],p,tc,dur,.105,dt)
            w=shape@shape
            if w<1:continue
            dep=-residual@shape/w
            base=shape@a
            var=sd**2*(1/w+base@np.linalg.inv(a[sel].T@a[sel])@base/w**2)
            ev.append([s,n,C,dep,np.sqrt(var),dep/np.sqrt(var)])
    return np.array(ev).reshape(-1,6)

def measure(d,p,tc,dur,diagnose=False):
    v=measure_events(d,p,tc,dur)
    if not len(v):return np.nan,np.nan,np.nan,0
    err=v[:,4]
    if diagnose:
        print(pd.DataFrame(v,columns=['sec','cycle','BTJD','depth','error','score']).round(2).to_string(index=False))
        for s in d:
            take=v[:,0]==s
            if not take.any():continue
            print(s,take.sum(),round(np.average(v[take,3],weights=err[take]**-2)),round(1/np.sqrt(np.sum(err[take]**-2))))
    dep=np.average(v[:,3],weights=err**-2)
    er=1/np.sqrt(np.sum(err**-2))
    return dep,er,dep/er,len(v)
