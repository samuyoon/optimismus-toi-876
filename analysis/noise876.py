"""Sensitivity to correlated errors. Estimate a white + exponential covariance on
out-of-transit cadences only by restricted maximum likelihood. Hold the transit time
and profile fixed, fit a common depth and a line in each window by GLS. Report a
night/event-clustered and a sector-clustered sandwich SE, without trials correction.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import cholesky,solve_triangular,eigh,qr
from scipy.optimize import minimize_scalar
def data():
    q=pd.read_csv('checks/photometry.csv');f=pd.read_csv('checks/model_profile.csv')
    ref=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
    trials=[]
    for (s,n),v in q.groupby(['sector','cycle']):
        tm=(v.btjd.values-ref.btjd-n*ref.period_days)*1440.
        model=f['model_ppm_200s' if s==110 else 'model_ppm_120s'].to_numpy()
        shape=np.interp(tm,f.minutes.to_numpy(),model)/abs(model.min())
        toa=tm/60.
        X=np.column_stack([np.ones(len(tm)),toa])
        z=v.flux_ppm.to_numpy()
        sig=v.noise_ppm.iloc[0]
        o=v.baseline.astype(bool).values
        # Remove exactly two fitted modes from the baseline. Q has orthonormal columns.
        Q=qr(X[o],mode='full')[0][:,2:]
        assert not np.any(abs(shape[o])>1.e-6)
        trials.append(dict(sec=s,cycle=n,tm=tm,y=z,sig=sig,X=X,m=shape,oot=o,Q=Q))
    return trials
def train(trials,tau):
    # White noise plus an exponential term with a variance fraction f.
    eig=[];y=[];secs=[]
    for d in trials:
        a=d['tm'][d['oot']]
        Q=d['Q']
        cov=np.exp(-np.abs(a[:,None]-a[None,:])/tau)
        e,u=eigh(Q.T@cov@Q,driver='evd')
        y.append((u.T@(Q.T@d['y'][d['oot']]/d['sig']))**2)
        eig.append(e)
        secs.extend([d['sec']]*len(e))
    e=np.concatenate(eig);z=np.concatenate(y);ss=np.array(secs)
    result=[]
    for s in np.unique(ss):
        ok=ss==s
        levels=e[ok]-1.;zz=z[ok];n=len(zz)
        def cost(f,scale=False):
            v=1.+levels*f
            r=np.mean(zz/v)
            return np.sqrt(r) if scale else np.log(v).sum()+n*np.log(r)
        sol=minimize_scalar(cost,bounds=(0,.98),method='bounded',options={'xatol':1.e-8})
        f=sol.x if sol.fun<cost(0) else 0.
        result.append(dict(sector=s,tau_min=tau,n_oot_modes=n,fraction=f,scale=cost(f,True),white_scale=cost(0,True),gain_2lnL=cost(0)-cost(f)))
    return result
def estimates(trials,tab,mode):
    rows=[]
    for d in trials:
        f=tab.loc[d['sec']]
        a=d['tm'];N=len(a)
        tau=f.tau_min;redfrac,scale=f.fraction,f.scale
        if mode=='white':redfrac=0.;scale=f.white_scale
        if mode=='conservative':scale*=1.18
        v=(1-redfrac)*np.eye(N)+redfrac*np.exp(-np.abs(a[:,None]-a[None,:])/tau)
        L=cholesky(v,lower=True)
        W=solve_triangular(L,np.column_stack((d['X'],d['y'],d['m'])),lower=True)/(scale*d['sig'])
        Q=np.linalg.qr(W[:,:2])[0]
        b=W[:,2:] - Q@(Q.T@W[:,2:])
        num=b[:,0]@b[:,1];den=b[:,1]@b[:,1]
        rows.append(dict(mode=mode,sector=d['sec'],cycle=d['cycle'],N=N,numerator=num,information=den,depth=num/den,formal=den**-.5))
    return pd.DataFrame(rows)
def result(w):
    info=w.information.sum();mu=w.numerator.sum()/info
    contribution=(w.numerator-w.information*mu)/info
    def se(x):return np.sqrt(x@x*len(x)/(len(x)-1.))
    out=dict(depth_ppm=mu,formal_ppm=info**-.5,event_se=se(contribution),sector_se=se(contribution.groupby(w.sector).sum()),delta_chisq=mu*mu*info)
    return out
def run():
    a=data()
    tab=pd.DataFrame([q for t in [5,15,30,60,120] for q in train(a,t)])
    tab.to_csv('checks/noise_fit.csv',index=False)
    best=tab.loc[tab.groupby('sector').gain_2lnL.idxmax()].set_index('sector')
    print(best.round(4).to_string())
    tables=[];summary=[]
    for mode in ['white','best','conservative','5','15','30','60','120']:
        z=tab[tab.tau_min==int(mode)].set_index('sector') if mode.isdigit() else best
        w=estimates(a,z,mode);tables.append(w)
        for subset,sel in [('all',w),('ex108',w[w.sector!=108]),('early',w[w.sector<=33]),('late',w[w.sector>=98])]:
            summary.append(dict(mode=mode,subset=subset,n=len(sel),**result(sel)))
    pd.concat(tables).to_csv('checks/noise_events.csv',index=False)
    t=pd.DataFrame(summary)
    t.to_csv('checks/noise_results.csv',index=False)
    print(t[(t.subset=='all')|(t['mode']=='best')].round(3).to_string(index=False))
if __name__=='__main__':run()
