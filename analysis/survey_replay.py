"""Reproduce a single binned period search or refetch the survey from the public MAST mirror.
No network unless --fetch is provided. Run from the package root. Compile fold.so first.
"""
import argparse, json
import numpy as np,pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import getlc
DIR={'TOI host':'safe','TCE review':'trigscan','small star':'smallscan'}
def fits_npz(row):
    fn=Path('data')/str(row.tic)/f'{row.sector}.npz'
    if not fn.exists():getlc.fetch(row.file)
    if not fn.exists():raise FileNotFoundError(fn)
    with np.load(fn,allow_pickle=False) as z:
        if str(z['sha256'])!=row.sha256:raise ValueError(f'{row.file} changed. Do not combine versions.')
    return fn
def solve(row,inverse):
    import seek
    tid=int(row.tic);rad=float(row.rad)
    name='invert' if inverse else DIR[row.sample]
    sub=Path(name);sub.mkdir(exist_ok=True)
    out=sub/f'{tid}.csv'
    dt=max(.72,min(1.4,rad*1.55))
    data=seek.get(tid,edge=.185,dt=dt)
    t,y,s,w=seek.binning(data,minutes=8 if rad<.56 else 10)
    sf=seek.factor(rad)
    z=seek.find((t,-y if inverse else y,s,w),sf,pmin=.42,pmax=30,osamp=2.85,limit=48)
    z.insert(0,'tic',tid);z['rad']=rad
    if inverse:z['numperiods']=len(seek.pgrid(t,sf,.42,30,2.85))
    print(name,tid,z.P.iloc[0],z.bls.iloc[0],flush=True)
    if not inverse:
        np.testing.assert_allclose([z.P.iloc[0],z.bls.iloc[0]],[row.P,row.bls],rtol=2e-5)
    if not out.exists():z.to_csv(out,index=False)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    selection=parser.add_mutually_exclusive_group()
    selection.add_argument('--tic',type=int,default=32497972)
    selection.add_argument('--all',action='store_true',help='full survey, many hours of CPU')
    selection.add_argument('--hosts',action='store_true',help='346 TOI-host targets')
    selection.add_argument('--field',action='store_true',help='field control inputs only')
    parser.add_argument('--invert',action='store_true',help='also invert flux for selected TOI hosts')
    parser.add_argument('--fetch',action='store_true',help='download missing input light curves and compare source hashes')
    parser.add_argument('--inputs-only',action='store_true')
    opt=parser.parse_args()
    targets=pd.read_csv('survey/top_peaks.csv')
    if opt.hosts:targets=targets[targets['sample']=='TOI host']
    elif not opt.all and not opt.field:targets=targets[targets.tic==opt.tic]
    if not len(targets):raise SystemExit('TIC absent from frozen sample.')
    files=pd.read_csv('sources/survey_products.csv')
    subset=files[(files.control==1) if opt.field else files.tic.isin(targets.tic)]
    print('Products',len(subset),'TICs',subset.tic.nunique(),flush=True)
    if opt.fetch:
        with ThreadPoolExecutor(3) as pool:
            for _ in pool.map(fits_npz,subset.itertuples(index=False)):pass
    else:
        for r in subset.itertuples(index=False):
            fn=Path('data')/str(r.tic)/f'{r.sector}.npz'
            if not fn.exists():raise SystemExit(f'{fn} missing. Use --fetch to request public products.')
            fits_npz(r)
    if opt.field or opt.inputs_only:return
    for t in targets.itertuples(index=False):
        solve(t,False)
        if opt.invert and t.sample=='TOI host':solve(t,True)
if __name__=='__main__':main()
