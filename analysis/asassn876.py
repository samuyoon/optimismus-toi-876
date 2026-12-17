"""External check at a fixed TESS ephemeris. No period search or choice of best cut.
Use Sky Patrol V3 reduced aperture flux, aggregating the uncertainty by whole nights.
"""
from pathlib import Path
import numpy as np, pandas as pd
p=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
def load(sensitive=False):
    a=pd.read_csv('follow/catalogs/asassn_to876.csv')
    d=a[(a.quality==0)&(a.flux_err>0)&np.isfinite(a.flux)].copy()
    d['night']=np.floor(d.bjd).astype(int)
    d['season']=np.floor((d.bjd-2457200)/365.25).astype(int)
    grp=['curve','camera']+([] if sensitive else ['season'])
    g=d.groupby(grp).flux
    d['med']=g.transform('median')
    d['scatter']=1.4826*(d.flux-d.med).abs().groupby([d[k] for k in grp]).transform('median')
    d['group']=d.groupby(grp).ngroup()
    # No detected-only cut. Sensitivity run pools years within a camera/field.
    keep=(g.transform('size')>=25)&(d.med>0)&(d.flux_err/d.med<.07)&((d.flux-d.med).abs()<5*d.scatter)
    d=d[keep].copy()
    d['y']=(d.flux/d.med-1)*1e6
    d['err']=np.maximum(d.flux_err,.5*d.groupby('group').flux_err.transform('median'))/d.med*1e6
    d['phase_hr']=24*((d.bjd-2457000-p.btjd+p.period_days/2)%p.period_days-p.period_days/2)
    d['near_old']=np.abs((d.bjd-2458457.39545+29.4829022/2.)%29.4829022-29.4829022/2.)<.15
    return d
def estimate(d,offset=0.,known=False):
    T,D,epo=(29.4829022,2.36344,2458457.39545) if known else (p.period_days,p.duration_h,2457000+p.btjd)
    x=24*((d.bjd.to_numpy()-epo+T*(.5-offset))%T-.5*T)
    v=np.clip((.5*D-abs(x))/(.105*D),0.,1.)
    g=d.group.to_numpy();wt=d.err.to_numpy()**-2
    def center(t):
        tot=np.bincount(g,weights=t*wt);norm=np.bincount(g,weights=wt)
        return t-tot[g]/norm[g]
    m=-center(v)
    y=center(d.y.to_numpy())
    denom=wt@(m*m)
    b=(wt*m)@y/denom
    night,idx=np.unique(d.night.values,return_inverse=True)
    inf=np.bincount(idx,weights=wt*m*(y-b*m)/denom)
    return dict(n=len(y),inside=np.sum(v>0),inside_nights=len(set(d.night[v>0])),all_nights=len(night),slope_ppm=b,formal=denom**-.5,night_cluster_se=np.sqrt(inf@inf))
def run():
    results=[]
    for sensitive in (False,True):
        a=load(sensitive)
        if not sensitive:a.to_csv('checks/asassn_epochs.csv',index=False)
        for label,d in [('all',a),('g',a[a.band=='g']),('V',a[a.band=='V'])]:
            st=estimate(d[~d.near_old])
            results.append(dict(groups='pooled' if sensitive else 'season',band=label,test='inner',phase=0.,**st))
        st=estimate(a[a.phase_hr.abs()>1.5],known=True)
        results.append(dict(groups='pooled' if sensitive else 'season',band='all',test='prior',phase=0.,**st))
        if sensitive:continue
        d=a[(~a.near_old)&(a.phase_hr.abs()>1.5)]
        for off in np.arange(7,95)/101.:
            results.append(dict(groups='season',band='all',test='control',phase=off,**estimate(d,off)))
    u=pd.DataFrame(results)
    print(u[u.phase==0].round(2).to_string(index=False))
    print('Correlated offset estimates',u[u.phase>0].slope_ppm.agg(['mean','std','min','max']).round(1).to_dict())
    u.to_csv('checks/asassn.csv',index=False)
if __name__=='__main__':run()
