"""Separate reduction and BLS implementation using the same original TESS photons.
Two-minute SPOC SAP with independent clipping, gap handling and running-median baseline.
The period scan is local and conditional on the discovery search. No new data here.
"""
import json, numpy as np,pandas as pd
from pathlib import Path
from astropy.timeseries import BoxLeastSquares
TIC=32497972
def load(which='SAP_FLUX'):
 out=[]
 for f in sorted(Path('data/32497972').glob('*.npz'),key=lambda f:int(f.stem)):
    z=np.load(f)
    a=z['TIME'].astype(float);v=z[which].astype(float)
    phase=np.remainder(a-1457.39545+29.4829022/2.,29.4829022)-29.4829022/2.
    keep=(z['QUALITY']==0)&(v>0)&np.isfinite(a+v)&(abs(phase)>.160)
    t=a[keep];y=v[keep];y=y/np.median(y)
    # Independent 1.25 day rolling median with real timestamps.
    ix=pd.to_timedelta(t,unit='D')
    base=pd.Series(y,index=ix).rolling(pd.Timedelta(hours=30),center=True,min_periods=255).median().to_numpy()
    resid=(y/base-1)*1e6
    rms=np.nanmedian(abs(resid))*1.4826
    k=(abs(resid)<5*rms)
    out.append(pd.DataFrame(dict(btjd=t[k],y=resid[k],unc=rms,sector=int(f.stem))))
 return pd.concat(out,ignore_index=True)
def search():
 out=[]
 for which in ['SAP_FLUX','PDCSAP_FLUX']:
    full=load(which)
    for period_label,ref in [('local',2.142776),('double',4.285552),('half',1.071388)]:
        # Same fractional spacing of 0.5 ppm for the three searches.
        grid=ref*(1+np.arange(-1100,1101)*5e-7)
        b=BoxLeastSquares(full.btjd.to_numpy(),full.y.to_numpy(),full.unc.to_numpy())
        a=b.power(grid,np.arange(.75,2.06,.125)/24.,objective='likelihood',oversample=30)
        j=a.power.argmax()
        p=a.period[j];et=a.transit_time[j]
        epoch=et+np.rint((2221.602-et)/p)*p
        out.append((which,period_label,len(full),p,epoch,a.duration[j]*24,a.depth[j],a.depth_err[j],a.depth_snr[j],a.power[j]))
        print(out[-1],flush=True)
        if period_label=='local':
            pd.DataFrame(dict(period=grid,power=a.power,depth=a.depth,duration_hours=a.duration*24)).to_csv(f'checks/alternate_bls_{which}.csv',index=False)
 z=pd.DataFrame(out,columns='flux test cadences period epoch_btjd duration_hr depth_ppm formal_ppm local_score loglike'.split())
 z.to_csv('checks/alternate_bls.csv',index=False)
if __name__=='__main__':search()
