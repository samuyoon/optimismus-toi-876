"""Continuous offline check of the archived search result.
Run this from the root of a freshly extracted review folder. No network requests or writes.
The optional --grid also requires building fold.so using the documented command.
"""
from pathlib import Path
import numpy as np,pandas as pd,json,sys
from window876 import combine,stat,extract,measure,tid,p0,t0,d0
from orbit876 import summary
def main():
    a=combine()
    x=stat(a)
    v=pd.read_csv('checks/windows.csv')
    np.testing.assert_array_equal(a.cycle.values,v.cycle.values)
    np.testing.assert_allclose(a.depth,v.depth,atol=.001)
    np.testing.assert_allclose(a.se,v.se,atol=.001)
    print('Reproduced local windows. N, depth, formal error, score, scale and scaled score:',np.round(x,3))
    h=measure({110:extract(tid,110,84.10967,-24.24487)},p0,t0,d0)
    np.testing.assert_allclose(h[:2],[275.029876,136.444896],atol=.01)
    print('Fixed S110 test',np.round(h,3))
    samples=np.load('checks/fit_full_32497.npz')['samples']
    y=summary(samples)
    med=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
    np.testing.assert_allclose(y.median().values,med.values,rtol=1e-7)
    print('Posterior medians agree.')
    if '--grid' in sys.argv:
        from controls import init,rad,search,factor
        b,f=init();freq,r=search(b,factor(rad),freq=f)
        k=np.argmax(r[:,0]);best=1/freq[k];score=r[k,0]
        print('Peak',best,score,'at top of',len(f),'periods')
        np.testing.assert_allclose([best,score],[2.142773382557,7.446249],rtol=1e-5)
    print('PASS')
if __name__=='__main__':main()

