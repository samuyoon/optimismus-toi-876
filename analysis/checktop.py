from event import *
from forecast import trap
from scipy.stats import ttest_1samp
def score(tid,p,tc,hr,use=None,mask=True,deg=1,cols=('PDCSAP_FLUX','SAP_FLUX'),extra=(),plot=False):
    dur=hr/24
    results=[]
    for fn in sorted(Path(f'data/{tid}').glob('*.npz')):
        sec=int(fn.stem)
        if use and sec not in use:continue
        z=np.load(fn)
        t=z['TIME'];q=z['QUALITY']
        v=z['PDCSAP_FLUX']
        i=np.isfinite(t+v)&(q==0)&(v>0)
        if mask:i&=known(t,tid,sc=1.03)
        for a,b,c in extra:i&=abs(phases(t,a,b))>c/24*.9
        phi=phases(t,p,tc)
        i&=(np.abs(phi)<min(2.8*dur,.49*p))
        if not i.any():continue
        ts=t[i];ph=phi[i]/dur
        n=np.rint((ts-tc)/p).astype(int)
        cs=np.r_[0,np.where(n[1:]!=n[:-1])[0]+1,len(n)]
        yy=[z[col][i].astype(float) for col in cols]
        for j,h in zip(cs[:-1],cs[1:]):
            x=ph[j:h]
            if min((x<-.78).sum(),(x>.78).sum())<.4*dur*720 or (abs(x)<.5).sum()<dur*720*.6:continue
            shape=trap(ts[j:h],p,tc,1.09*dur,.12,2./1440.)
            outside=abs(x)>.71
            core=abs(x)<.5
            a=np.vander(x,deg+1)
            res=[sec,n[j],tc+n[j]*p]
            for col,y in zip(cols,yy):
                b=y[j:h].copy()
                b=(b/np.nanmedian(b)-1)*1e6
                bg=outside&np.isfinite(b)
                if bg.sum()<6:break
                for k in range(3):
                    win=np.linalg.lstsq(a[bg],b[bg],rcond=None)[0]
                    dy=b-a@win
                    sg=mad(dy[bg])
                    nextbg=bg&(abs(dy)<(4.5*sg))
                    if not sg>0 or nextbg.sum()<6:break
                    bg=nextbg
                if not sg>0:break
                W=shape@shape
                dep= -dy@shape/W
                variance=sg**2*(1./W+(shape@a)@np.linalg.inv(a[bg].T@a[bg])@(shape@a)/W**2)
                err=np.sqrt(variance)
                nneg=np.mean(dy[core]<0)
                res.extend([dep,err,dep/err,nneg])
            if len(res)==3+4*len(cols):results.append(res)
    if not results:return None
    return pd.DataFrame(results,columns=['sector','n','tc']+[col[:2]+v for col in cols for v in ('d','e','s','n')])
def robust(df,col):
    if df is None or not len(df):return [np.nan]*7
    err=df[col+'e'].values
    depth=df[col+'d'].values
    w=1/np.maximum(err,np.median(err)*.60)**2
    mu=np.average(depth,weights=w)
    x=np.sqrt(np.sum(w))
    z=(depth-mu)*np.sqrt(w)
    chi2=np.sum(z**2)/max(1,len(z)-1)
    ex=mu*x/max(1,np.sqrt(chi2))
    nd=np.arange(len(df))
    jack=min([np.sum((w*depth)[nd!=j])/np.sqrt(np.sum(w[nd!=j])) for j in nd]) if len(z)>=2 else 0
    return [len(z),mu,mu*x,ex,jack,chi2,np.mean(depth>0)]
def analyze(row):
    i,p,c,d=row
    q=score(i,p,c,d)
    z=robust(q,'PD')
    a=robust(q,'SA')
    return [i,p,c,d,*z,*a[1:-1]]
