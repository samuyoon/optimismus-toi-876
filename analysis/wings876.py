"""Signal in the wings of the image. Diagnostic only, same exposures and star.
The true comparison is the first variant, 'wings'. Both the known transit candidate and
the original SAP aperture are controls. Windows are fixed to the discovery forecast.
"""
from source876 import *
tid=32497972
g=pd.read_csv('gaia/32497972.csv')
train=json.load(open('predictions/32497972.json'))
new=(train['period'],train['center'],train['duration_h']/24)
prior=(29.4829022,1457.39545,2.36344/24)
def read(s):
 with fits.open(f'pixel/{tid}/{s}.fits') as h:
    w,X,Y,pr=props(h)
    d=h[1].data;ok=(d['QUALITY']==0)&np.isfinite(d['TIME'])
    t=d['TIME'][ok].astype(float);f=d['FLUX'][ok].astype(float)
    se=d['FLUX_ERR'][ok].astype(float)
    pm=np.array([d['POS_CORR1'][ok],d['POS_CORR2'][ok]],float).T
    med=np.nanmedian(f[::8],axis=0)
    noise=np.nanmedian(se[::8],axis=0)
    coords,F,b,T,xy,sig=cal(w,X,Y,pr,*refpos(t,g),med)
    x,y=coords[0];R=np.hypot(X-x,Y-y)
    prf=sample(pr,X-x,Y-y)
    empirical=(med-b)/F
    sap=(h[2].data&2)>0
    usable=(R<4)&np.isfinite(med)&(noise>0)&np.isfinite(noise)
    out={}
    for label,opt,profile,offset in [('wings',False,empirical,True),('wing_prf',False,prf,True),('wing_fixed_background',False,empirical,False),('core',True,empirical,True)]:
        pix=usable&(sap if opt else ~sap)
        if not opt:assert not np.any(sap&pix)
        e=noise[pix];a=profile[pix];z=f[:,pix];v=1./e**2
        coeff=v*(a-np.average(a,weights=v) if offset else a)
        coeff/=np.dot(a,coeff)
        ylc=((z-med[pix])@coeff)/F*1.e6
        good=np.isfinite(ylc)&np.all(np.isfinite(pm),axis=1)
        # Strictly no use of a time-varying SAP photometric series in wing selection.
        good&=abs(ylc-np.nanmedian(ylc))<9*mad(ylc[np.isfinite(ylc)])
        for u in pm.T:good&=abs(u-np.nanmedian(u))<8*mad(u[np.isfinite(u)])
        out[label]=(t[good],ylc[good],pm[good],np.sum(a),pix.sum())
    return out
def local(sec,s,eph,avoid,phase):
 t,y,pm,through,n_pix=sec
 p,tc,d=eph;tc+=phase*p
 dt=np.median(np.diff(t));ok=np.ones(len(t),bool)
 for P,c,d0 in avoid:ok&=np.abs(phases(t,P,c))>d0
 weights=trap(t,p,tc,d,.105,dt)
 for k in range(int(np.floor((t[0]-tc)/p)),int(np.ceil((t[-1]-tc)/p))+1):
    x=(t-(tc+k*p))/d
    take=ok&(np.abs(x)<2.7)
    if take.sum()<d/dt:continue
    q=weights[take]
    u=x[take];v=y[take]
    A=np.column_stack((np.ones(len(u)),u,pm[take]-np.median(pm[take],axis=0)))
    outside=np.abs(u)>.75
    if (u<-.75).sum()<7 or (u>.75).sum()<7 or (q>0).sum()<.6*d/dt:continue
    for it in [0,1]:
        coef=np.linalg.lstsq(A[outside],v[outside],rcond=None)[0]
        resid=v-A@coef
        rms=mad(resid[outside])
        if it==0:outside&=abs(resid)<5*rms
    choose=np.abs(resid)<6*rms
    q=q*choose
    if (q>0).sum()<.6*d/dt or outside.sum()<16:continue
    q=q/np.dot(q,q)
    c=-q.copy();c[outside]+=(q@A)@np.linalg.pinv(A[outside])
    yield dict(sector=s,cycle=k,peak_time=tc+k*p,depth=float(c@v),se=rms*np.linalg.norm(c),fraction=through,npixels=n_pix)
def run():
 secs={s:read(s) for s in train['training_sectors']}
 results=[];frames=[]
 for label in secs[5]:
    for typ,eph,avoid in [('inner',new,[(prior[0],prior[1],.15)]),('known',prior,[(new[0],new[1],.9*new[2])])]:
        phaseset=[0.]
        if typ=='inner' and label in ('wings','core'):phaseset.extend(np.arange(7,95)/101)
        for phase in phaseset:
            avoid0=avoid+([(new[0],new[1],new[2]*.85)] if phase!=0 else [])
            q=pd.DataFrame(z for s,sec in secs.items() for z in local(sec[label],s,eph,avoid0,phase))
            est=q.depth.to_numpy();err=np.maximum(q.se,.75*q.groupby('sector').se.transform('median'))
            weights=err**-2;mean=np.average(est,weights=weights);se=weights.sum()**-.5
            ratio=np.sqrt(np.sum((est-mean)**2*weights)/(len(est)-1))
            results.append(dict(aperture=label,test=typ,phase=phase,n=len(est),positive=(est>0).sum(),depth=mean,formal_error=se,scale=ratio,scaled_error=se*max(1.,ratio)))
            if phase==0:
                q['used_error']=err;q['aperture']=label;q['test']=typ
                frames.append(q)
 df=pd.DataFrame(results)
 print(df[df.phase==0].round(2).to_string(index=False))
 print(df[df.phase!=0].groupby('aperture').depth.agg(['min','mean','std','max','count']).round(2))
 print('Phase correlation between wings and core',df[df.phase!=0].pivot(index='phase',columns='aperture',values='depth').corr().round(3))
 pd.concat(frames,ignore_index=True).to_csv('checks/wings_events.csv',index=False)
 df.to_csv('checks/wings.csv',index=False)
if __name__=='__main__':run()
