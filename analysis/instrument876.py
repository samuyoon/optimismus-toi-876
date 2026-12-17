"""Can pointing drift or the modeled TESS sky level explain the flux difference?
Fixed eight-sector forecast, two-minute cadence, no timing search. All variants
share the same timestamps. Measured centroids contain target photon noise and
are outcomes only. Bootstrap or jackknife errors cannot test survey selection.
"""
from window876 import combine,tid,p0,t0,d0,trap,sectors
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import binomtest

@lru_cache
def raw(s):
    with np.load(f'data/{tid}/{s}.npz') as z:
        keys=['SAP_BKG','POS_CORR1','POS_CORR2','MOM_CENTR1','MOM_CENTR2']
        return pd.DataFrame({k:z[k].astype(float) for k in keys},index=z['TIME'].astype(float)).dropna(axis=0,how='all')

def event(row):
    r=raw(row.sector).loc[row.t.astype(float)]
    ok=np.all(np.isfinite(r),axis=1).values
    bg,px,py,mx,my=r.values[ok].T
    x=row.x[ok]
    w=trap(row.t[ok],p0,t0,d0,.105,row.exp)
    y=row.y[ok]
    if sum(np.abs(x)<.5)<.55*d0/row.exp or min(sum(x<-.75),sum(x>.75))<.38*d0/row.exp:return []
    vals=[('SAP_BKG','e-/s',bg),('POS_CORR1','millipixel',px*1000),
          ('POS_CORR2','millipixel',py*1000),('MOM_CENTR1_minus_POS_CORR1','millipixel',(mx-px)*1000),
          ('MOM_CENTR2_minus_POS_CORR2','millipixel',(my-py)*1000)]
    rec=[]
    def fit(name,units,value,*controls,depth=False):
        design=np.stack([np.ones_like(x),x]+list(controls),axis=1)
        # Frisch-Waugh-Lovell partial regression of signal and baselines.
        p=w-design@np.linalg.lstsq(design,w,rcond=None)[0]
        h=p@p
        inc=(p@(value-np.mean(value)))/h
        rec.append([row.sector,row.cycle,name,units,int(sum(ok)),int(sum(~ok)),float(h),
                    float(h/row.rms**2),float(-inc if depth else inc)])
    for n,u,z in vals:fit(n,u,z)
    fit('linear','ppm',y,depth=True)
    fit('pointing','ppm',y,px,py,depth=True)
    fit('sky','ppm',y,bg,depth=True)
    fit('both','ppm',y,bg,px,py,depth=True)
    fit('both_quadratic_time','ppm',y,bg,px,py,x*x,depth=True)
    return rec

def jack(v,wt,tags):
    labels=np.unique(tags)
    leave=np.array([np.average(v[tags!=i],weights=wt[tags!=i]) for i in labels])
    return np.sqrt((len(leave)-1)*np.mean((leave-leave.mean())**2))

def aggregate(a):
    results=[]
    for subset,select in [('full',a),('without_108',a[a.sector!=108])]:
        for name,g in select.groupby('diagnostic',sort=False):
            unit=g.unit.iloc[0]
            v=g.coefficient.to_numpy()
            weights=g.weight.to_numpy() if unit=='ppm' else np.ones_like(v)
            inc=np.sum(v>0)
            results.append([subset,name,unit,len(g),sum(g.n),sum(g.missing),np.average(v,weights=weights),
                            jack(v,weights,g.cycle.values),jack(v,weights,g.sector.values),
                            np.median(v),inc,binomtest(inc,len(v)).pvalue])
    return pd.DataFrame(results,columns='subset diagnostic unit windows used dropped mean se_window se_sector median n_positive two_sided_sign_p'.split())

def main():
    rows=[item for row in combine(sectors[:-1]).itertuples(index=False) for item in event(row)]
    a=pd.DataFrame(rows,columns='sector cycle diagnostic unit n missing shape_information weight coefficient'.split())
    a.to_csv('checks/instrument_events.csv',index=False)
    summary=aggregate(a)
    summary.to_csv('checks/instrument.csv',index=False)
    print(summary.round(5).to_string(index=False))
if __name__=='__main__': main()
