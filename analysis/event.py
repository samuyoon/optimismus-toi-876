from light import *
from astropy.io import fits
import pandas as pd
def qlc(tid,sec,col='KSPSAP_FLUX'):
    tab=fits.getdata(f'qlp/{tid}/{sec}.fits')
    if col=='KSPSAP_FLUX' and col not in tab.names:col='DET_FLUX'
    t,y=tab['TIME'].astype(float),tab[col].astype(float)
    good=np.isfinite(t+y)&(tab['QUALITY']==0)
    y=(y/np.nanmedian(y[good])-1)*1e6
    return t[good],y[good]
def slc(tid,sec,col='SAP_FLUX'):
    with np.load(f'data/{tid}/{sec}.npz') as z:
        t=z['TIME'].astype(float)
        y=z[col].astype(float)
        good=(z['QUALITY']==0)&np.isfinite(t+y)&(y>0)
        y=(y/np.nanmedian(y[good])-1)*1e6
        return t[good],y[good]
def calc(t,y,c,d,deg=1):
    x=(t-c)/d
    m=(abs(x)<2.)&np.isfinite(x+y)
    x=x[m];u=y[m]
    g=(abs(x)>.75)
    if len(u)<6 or g.sum()<max(4,deg+1):return
    pred=np.polyval(np.polyfit(x[g],u[g],deg),x)
    for i in range(3):
        ok=g&(np.abs(u-pred)<4.3*mad((u-pred)[g]))
        if ok.sum()<deg+2:return
        pred=np.polyval(np.polyfit(x[ok],u[ok],deg),x)
    y0=u-pred
    sc=mad(y0[ok])
    tr=abs(x)<.5
    if not tr.sum():return
    dep=-np.mean(y0[tr])
    err=sc*np.sqrt(1/tr.sum()+1/ok.sum())
    return [int(tr.sum()),np.sum((x<0)&ok),np.sum((x>0)&ok),dep,err,dep/err]
def events(tid,p,t0,h,mask=False,deg=1,cols=['PDCSAP_FLUX','SAP_FLUX'],includeqlp=True):
    out=[]
    for typ,ls in [('s',list(Path(f'data/{tid}').glob('*.npz'))),('q',list(Path(f'qlp/{tid}').glob('*.fits')) if includeqlp else [])]:
        for f in ls:
            for col in cols:
                t,y=slc(tid,f.stem,col) if typ=='s' else qlc(tid,f.stem,{'PDCSAP_FLUX':'KSPSAP_FLUX'}.get(col,col))
                if mask:
                    k=known(t,tid)
                    t,y=t[k],y[k]
                if len(t)==0:continue
                for n in range(int(np.floor((t[0]-t0)/p)),int(np.ceil((t[-1]-t0)/p))+1):
                    tc=t0+n*p
                    res=calc(t,y,tc,h/24,deg)
                    if res:
                        nearest=min(((abs(phases(tc,p1,t1))*24,nm)for nm,p1,t1,h1 in eph().get(str(tid),[])),default=(100,''))
                        out.append([tid,typ,int(f.stem),col[:2],n,tc,*res,*nearest])
    return pd.DataFrame(out,columns=['tic','src','s','col','n','tc','N','prev','post','dep','err','sn','diffH','near']).sort_values(['tc','src','col']).reset_index(drop=True)
