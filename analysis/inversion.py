"""Descriptive comparison of TOI-host search with matched inverted photometry.
Counting each target once, using only the top of the grid, avoids dependent aliases.
This is not a false-alarm probability or an estimate of discovery reliability.
"""
import numpy as np,pandas as pd,sys
from pathlib import Path
from checktop import score,robust
def audit():
    sources=sorted(int(p.stem) for p in Path("invert").glob("*.csv"))
    out=[]
    for ti in sources:
        for key,direction in [('safe',1),('invert',-1)]:
            z=pd.read_csv(f'{key}/{ti}.csv',nrows=1).iloc[0]
            gates=(z.signal>=7.)&(z.js>2.6)&(abs(z.oddz)<3.5)&(z['ne']>=3)&(z.resid<3.9)&(z.side>-.43*z.depth)&(abs(z.secondary)<4.5)
            rawcorr=pcorr=np.nan
            if gates:
                v=score(ti,z.P,z.t0,z.dur)
                if v is not None:
                    for f in ['SAd','PDd']:v[f]*=direction
                    rawcorr=robust(v,'SA')[3]
                    pcorr=robust(v,'PD')[3]
            out.append(dict(tic=ti,kind=key,peak=z.bls,p=z.P,signal=z.signal,events=z['ne'],sectors=z.nsec,dur=z.dur,pass_initial=bool(gates),local_sap=rawcorr,local_pdc=pcorr,nperiods=z.get('numperiods',np.nan)))
    df=pd.DataFrame(out)
    df.to_csv('checks/paired_inversions.csv',index=False)
    if 32497972 not in sources:return
    ref=df[(df.tic==32497972)&(df.kind=='safe')].iloc[0]
    for k,t in df.groupby('kind'):
        sel=t[t.peak>=ref.peak]
        ok=sel[sel.pass_initial]
        b=ok[(ok.local_sap>=ref.local_sap-1e-5)&(ok.local_pdc>=ref.local_pdc-1e-5)]
        print(k,'n_targets',len(t),'nperiods',t.nperiods.sum(),'grid >= candidate',len(sel),'after gates',len(ok),'after both raw measurements at least as strong',len(b))
        print(b[['tic','p','peak','local_sap','local_pdc','events','sectors']].sort_values('peak',ascending=False).head(12).round(4).to_string(index=False))
if __name__=='__main__':audit()
