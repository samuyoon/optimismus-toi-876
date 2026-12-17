import requests,concurrent.futures as cf,time,os,re,hashlib,threading,json,io,sys
from pathlib import Path
import numpy as np, pandas as pd
from astropy.io import fits
session=threading.local()
def url(n):
    tic=n.split('-')[2]
    return 'https://stpubdata.s3.amazonaws.com/tess/public/tid/'+n.split('-')[1]+'/'+ '/'.join(tic[j:j+4] for j in range(0,16,4))+'/'+n
def fetch(n):
    tid=int(n.split('-')[2]);s=int(n.split('-')[1][1:])
    path=Path(f'data/{tid}/{s}.npz')
    if path.exists():return 0
    path.parent.mkdir(parents=True,exist_ok=True)
    if not hasattr(session,'r'):session.r=requests.Session()
    for attempt in range(3):
        try:
            uri=url(n)
            if attempt==2:uri='https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'+n
            r=session.r.get(uri,timeout=(10,22))
            r.raise_for_status()
            with fits.open(io.BytesIO(r.content),memmap=False) as f:
                hd=f[0].header;lc=f[1].data;hl=f[1].header
                assert int(hd['TICID'])==tid and int(hd['SECTOR'])==s
                headers={k:hd.get(k) for k in ('TESSMAG','TEFF','RADIUS','RA_OBJ','DEC_OBJ','LOGG','SECTOR','CAMERA','CCD','TICID','PROCVER')}
                headers.update({k:hl.get(k) for k in ('CROWDSAP','FLFRCSAP','CDPP0_5','CDPP1_0','CDPP2_0','BJDREFI')})
                out={'url':uri,'fn':n,'sha256':hashlib.sha256(r.content).hexdigest(),'meta':json.dumps(headers)}
                for col in ['TIME','QUALITY','PDCSAP_FLUX','SAP_FLUX','SAP_BKG','PDCSAP_FLUX_ERR','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2','CADENCENO','TIMECORR']:
                    out[col]=lc[col]
                with path.with_suffix('.part').open('wb') as o:np.savez(o,**out)
                path.with_suffix('.part').replace(path)
            return len(r.content)
        except Exception as e:
            if attempt==2:print('failed',n,type(e).__name__,str(e)[:150]);return 0
            if attempt==0 and not isinstance(e,requests.exceptions.HTTPError):print('retry',n,type(e).__name__,str(e)[:130])
            time.sleep(1.5*(attempt+1))
def batch(tics,idx,nthread=7):
    jobs=[nm for t in tics for s,nm in sorted(idx[str(t)].items(),key=lambda a:int(a[0]),reverse=True) if not Path(f'data/{t}/{s}.npz').exists()]
    total=0;start=time.time()
    print('sectors',len(jobs),'stars',len(tics))
    with cf.ThreadPoolExecutor(nthread) as pool:
        for j,b in enumerate(pool.map(fetch,jobs)):
            total+=b
            if j%30==0 or j==len(jobs)-1:print(j+1,'/',len(jobs),round(total/1e6,1),'MB',round(time.time()-start,1),'s')
