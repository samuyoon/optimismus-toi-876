from forecast import *
from prfmodel import *
from pathlib import Path
from dataclasses import dataclass
def madcol(arr):
 return 1.482602*np.nanmedian(np.abs(arr-np.nanmedian(arr,axis=0)),axis=0)
def loadsec(tid,s,stars):
 with fits.open(f'pixel/{tid}/{s}.fits') as h:
    w,X,Y,pr=props(h)
    d=h[1].data;ok=(d['QUALITY']==0)&np.isfinite(d['TIME'])
    t=d['TIME'][ok].astype(float)
    f=d['FLUX'][ok].astype(float)
    bg=d['FLUX_BKG'][ok].astype(float)
    pm=np.array([d['POS_CORR1'][ok],d['POS_CORR2'][ok]],float).T
    med=np.nanmedian(f[::8],axis=0)
    coords,F,b,T,xy,sig=cal(w,X,Y,pr,*refpos(t,stars),med)
    x0,y0=coords[0]
    R=np.hypot(X-x0,Y-y0)
    pix=(R<3.3)&np.isfinite(med)
    src=(f[:,(h[2].data&2)>0]).sum(axis=1)
    u,v=X[pix]-x0,Y[pix]-y0;pixflux=f[:,pix]
    inv=np.array([np.nanmedian(bg[:,pix],axis=1),src,pm[:,0],pm[:,1]]).T
    good=np.isfinite(pixflux).all(axis=1)&(src>0)
    for a in inv.T:
        if np.isfinite(a).sum()<100:continue
        good&=(np.abs(a-np.nanmedian(a))<7.5*mad(a))
    if np.isnan(pm).all():pm[:]=0
    t,pm,g,src=t[good],pm[good],pixflux[good],src[good]
    model0=sample(pr,u,v)
    obs=(med[pix]-b)/F
    obs*=model0.sum()/obs.sum()
    def model(dra,ddec,emp=True):
        dx,dy=T@np.array([dra,ddec])
        dot=sample(pr,u-dx,v-dy)
        if emp:dot=dot+(obs-model0)*np.exp(-(dra**2+ddec**2)/(2*9**2))
        return dot
    skypos=np.linalg.solve(T,(coords-coords[0]).T).T
    aper=((h[2].data&2)>0)[pix]
    return dict(t=t,motion=pm,g=g,src=src,F=F,b=b,u=u,v=v,pr=pr,obs=obs,T=T,model=model,position=skypos,aper=aper,x0=x0,y0=y0,sector=s)
def diff(sec,P,epoch,d,mask=(),motion=True):
    t=sec['t'];g=sec['g'];pm=sec['motion'];F=sec['F']
    ok=np.isfinite(t)
    dt=np.median(np.diff(t))
    for p0,c0,d0 in mask:ok&=abs(phases(t,p0,c0))>d0
    n=np.rint((t-epoch)/P).astype(int)
    weights=trap(t,P,epoch,d,.105,dt)
    for k in np.unique(n):
        tc=epoch+k*P
        use=(np.abs(t-tc)<min(d*2.7,.45*P))&ok
        if use.sum()<d/dt:continue
        i=np.where(use)[0];x=(t[i]-tc)/d
        if (x<-.75).sum()<6 or (x>.75).sum()<6 or np.sum(np.abs(x)<.5)<.45*d/dt:continue
        a=np.stack([np.ones(len(x)),x],axis=1)
        if motion:
            a=np.column_stack([a,pm[i]-np.median(pm[i],axis=0)])
        z=g[i]
        q=weights[i]
        out=np.abs(x)>.75
        if not np.isfinite(a).all():continue
        def detrend(sel):
            return z-a@np.linalg.lstsq(a[sel],z[sel],rcond=None)[0]
        r=detrend(out)
        rms=madcol(r[out])
        choose=(np.max(abs(r)/np.maximum(.001,rms),axis=1)<6.5)
        choose&=abs(r[:,sec['aper']].sum(axis=1))<6.*mad(r[out][:,sec['aper']].sum(axis=1))
        out&=choose
        if out.sum()<15 or np.sum(choose&(q>0))<.4*d/dt:continue
        a0=a[out]
        r=detrend(out)
        rms=madcol(r[out])
        q=q*choose
        q=q/(q@q)
        coeff=-q.copy(); coeff[out]+=(q@a)@np.linalg.pinv(a0)
        norm=np.sqrt(coeff@coeff)
        y=coeff@z/F*1e6
        err=rms*norm/F*1e6
        # one flux offset per event absorbs sky residuals in difference
        yield dict(n=k,s=sec['sector'],tc=tc,y=y,err=err,src=np.sum(y[sec['aper']])/sec['obs'][sec['aper']].sum(),ns=(q>0).sum(),norm=norm)
def assemble(secs,events,emp=True,offset=True,noise=True):
    data=[]
    for s,z in secs.items():
        ev=[e for e in events if e['s']==s]
        if not ev: continue
        y=np.array([e['y'] for e in ev]);err=np.array([e['err'] for e in ev])
        if noise:err=np.maximum(err,.74*np.median(err,axis=0))
        w=1/err**2
        if offset:y=y-(w*y).sum(axis=1,keepdims=True)/w.sum(axis=1,keepdims=True)
        data.append((z,y,w,ev))
    return data
def metric(data,xy=(0.,0.),emp=True,offset=True,by=None):
    n,d=[],[]
    for z,y,w,ev in data:
        dx,dy=xy if by is None else z['position'][by]
        a=z['model'](dx,dy,emp)
        if offset:a=a-(w*a).sum(axis=1,keepdims=True)/w.sum(axis=1,keepdims=True)
        n.append((w*y*a).sum(axis=1))
        d.append((w*a*a).sum(axis=1))
    return np.column_stack([np.hstack(n),np.hstack(d)])
def score(k):
    n,d=k.T
    return np.array([n.sum()/d.sum(),d.sum()**-.5,n.sum()/np.sqrt(d.sum()),np.sum((n-n.sum()/d.sum()*d)**2/d)/max(len(n)-1,1)])
def fitxy(data,emp=True,offset=True,verbose=True):
    from scipy.optimize import minimize
    def fun(x):return -score(metric(data,x,emp,offset))[2]
    res=minimize(fun,[0,0],method='Nelder-Mead',options={'initial_simplex':[[0,0],[2,0],[0,2]],'xatol':.002})
    xy=res.x
    n=metric(data,xy,emp,offset)
    return xy,score(n)
def run(tid=32497972):
    g=pd.read_csv(f'gaia/{tid}.csv')
    a=json.load(open(f'predictions/{tid}.json'))
    p,tc,d=a['period'],a['center'],a['duration_h']/24
    old=(29.4829022,1457.39545,2.36344/24)
    sec={s:loadsec(tid,s,g) for s in a['training_sectors']}
    print('sectors',[(s,len(z['t'])) for s,z in sec.items()])
    for label,par,mask in [('new',(p,tc,d),[(old[0],old[1],.15)]),('old',old,[(p,tc,d*.82)])]:
        for motion in [True,False]:
            events=[e for z in sec.values() for e in diff(z,*par,mask,motion)]
            data=assemble(sec,events)
            for emp in [True,False]:
                xy,best=fitxy(data,emp)
                print(label,len(events),'motion',motion,'empirical',emp,'peak',xy.round(2),best.round(2),'on target',score(metric(data,emp=emp)).round(2),'near',[(i,round(float(score(metric(data,emp=emp,by=i))[2]),2)) for i in [24,37,38,17]])
            if motion:
                for item in data:print(item[0]['sector'],len(item[3]),score(metric([item])).round(2)[:3])
    return sec
if __name__=='__main__':run()
