"""Screen for timing coincidences with the target or another signal.
Only close periods in integer ratios are tested. Report every retained comparison.
"""
from pathlib import Path
import glob, numpy as np,pandas as pd,json
tid=32497972
pars=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
P=pars.period_days;T=pars.btjd
q=pd.read_csv('checks/windows.csv')
dates=T+P*q.cycle.values
def collect():
    candidates=[];summary=[]
    def add(name,t,id,p,e):
        v=pd.DataFrame(dict(id=t[id].astype(str),p=pd.to_numeric(t[p],errors='coerce'),e=pd.to_numeric(t[e],errors='coerce')))
        n=len(v)
        v=v.dropna();v=v[(v.p>.01)&(v.e>0)]
        de=np.maximum(v.p/P,P/v.p)
        sel=(abs(de-np.rint(de))<=.0005*de)&(de<8.01)
        w=v[sel].copy()
        w['catalog']=name;w['ratio']=w.p/P
        w['period_fractional_offset']=(de[sel]-np.rint(de[sel]))/np.rint(de[sel])
        w['btjd']=np.where(w.e>2e6,w.e-2457000.,w.e)
        dt=dates[None,:]-w.btjd.values[:,None]
        per=w.p.values[:,None]
        residual=np.abs((dt/per-np.rint(dt/per))*per)*24.
        w['n_1h']=np.sum(residual<=1.,axis=1)
        w['n_30min']=np.sum(residual<=.5,axis=1)
        w['max_offset_hr']=np.max(residual,axis=1)
        w['median_offset_hr']=np.median(residual,axis=1)
        w['max_possible']=np.minimum(1.,P/w.p)*len(dates)
        w['match_fraction']=w.n_1h/w.max_possible
        w['harmonic']=np.rint(de[sel]).astype(int)
        w['drift_h']=abs(w.period_fractional_offset)*np.ptp(dates)*24.
        w['match']=((w.match_fraction>=.7)&(w.drift_h<2.))
        summary.append([name,n,len(v),len(w),sum(w.match),sum((w.harmonic==1)&w.match)])
        candidates.append(w)
    inp=pd.read_parquet('survey/catalog_times.parquet')
    for source,v in inp.groupby('catalog',sort=False):
        add(source,v.reset_index(drop=True),'id','p','e')
    res=pd.concat(candidates,ignore_index=True).sort_values(['match_fraction','drift_h'],ascending=[False,True])
    res.to_csv('checks/harmonic_screen.csv',index=False)
    tab=pd.DataFrame(summary,columns='catalog n_rows n_usable period_neighbors matched matched_1to1'.split())
    tab.to_csv('checks/harmonic_summary.csv',index=False)
    print(tab.to_string(index=False))
    print(res[['catalog','id','p','btjd','ratio','n_1h','n_30min','drift_h','match_fraction','match']].head(12).round(5).to_string(index=False))
if __name__=='__main__':collect()

