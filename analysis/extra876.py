"""Follow up two single events that were paired with now-known transits in early TCE records."""
from window876 import *
from scipy.optimize import least_squares
P1=29.4829022;t1=1457.39545
@lru_cache
def observed(col,mask=True,sub=False):
 rr=[]
 for s in sectors:
    t,y,dt,z=load(s,col)
    ok=(abs(phases(t,P1,t1))>.2)&(abs(phases(t,p0,t0))>d0*.65) if mask else np.ones(len(t),bool)
    if sub:ok=abs(phases(t,P1,t1))>.20
    f=y/z
    if sub:f+=395.*trap(t,p0,t0,d0,.105,dt)
    rr.append((t[ok],f[ok],dt,s))
 return rr
def single(tc,d=2.4/24,col='SAP_FLUX',mask=True,sub=False,show=False,free=False):
 for t,f,dt,s in observed(col,mask,sub):
    if t.min()-.2>tc or t.max()+.2<tc:continue
    lo,hi=np.searchsorted(t,[tc-3.6*d,tc+3.6*d]);x=(t[lo:hi]-tc);y=f[lo:hi]
    ref=abs(x)>.93*d
    inner=abs(x)<.5*d
    if inner.sum()<.18*d/dt or ref.sum()<d/dt:continue
    A=np.column_stack((np.ones(len(x)),x/d))
    for _ in range(3):
        m=np.linalg.pinv(A[ref]);z=y-A@(m@y[ref])
        sd=mad(z[ref]);ref=ref&(abs(z)<4.6*sd)
    if show:
        vals=[]
        for left in np.arange(-.16,.16,.0125):
            sel=(x>=left)&(x<left+.0125)
            vals.append(np.mean(z[sel]) if sel.any() else np.nan)
        print('  ',np.round(np.array(vals)/100).tolist())
    templ=trap(x,100.,0.,d,.1,dt)
    q=templ/(templ@templ)
    dep=-q@z;se=sd*np.sqrt(q@q+np.sum((q@A@m)**2))
    if free:
        def obj(b):
            dtc,width,depth,ing,base,slope=b
            return (z+depth*trap(x,100.,dtc,width,ing,dt)-base-slope*x/d)/sd
        r=least_squares(obj,[0.,d,max(dep,5.),.1,0.,0.],bounds=([-d*.7,d*.35,0.,.025,-1e5,-1e5],[d*.7,d*2.,2e4,.49,1e5,1e5]),loss='soft_l1',f_scale=2.5)
        fit=np.array([24,24,1.,1.,1.,1.])
        print(col,s,round(tc,4),'baseline',round(dep),round(se),'fit',np.round(r.x[:4]*fit[:4],3),'+/-',np.round(np.sqrt(np.diag(np.linalg.pinv(r.jac.T@r.jac)))[:4]*fit[:4],3))
    return dict(s=s,tc=tc,frac=inner.sum()*dt/d,dep=dep,se=se,score=dep/se)
 return None
def scan(a=1448.18,b=2183.61):
 results=[]
 for k in range(1,135):
    pp=(b-a)/k
    alist=[]
    for val in np.r_[a+np.arange(-3,k+1+int(np.ceil(2200/pp)))*pp]:
        if min(abs(val-a),abs(val-b))<1:continue
        ans=single(val,sub=True)
        if ans is None or ans['frac']<.6:continue
        alist.append(ans)
    if len(alist):
        tab=pd.DataFrame(alist)
        w=tab.se**-2;m=np.average(tab.dep,weights=w)
        err=w.sum()**-.5
        results.append([k,pp,len(tab),m,err,m/err,','.join(f"{t.tc:.2f}={t.score:.1f}" for t in tab.iloc[:5].itertuples())])
 tab=pd.DataFrame(results,columns='k P n depth err z others'.split())
 print(tab.sort_values(by='z',ascending=False).iloc[:12].round(4).to_string(index=False))
 return tab
if __name__=='__main__':
 for val in [1448.18,2183.61]:
    for col in ['SAP_FLUX','PDCSAP_FLUX']:
        single(val,sub=True,col=col,show=True,free=True)
 for val in [1457.39545+n*29.4829022 for n in [0,1,25,26,96,97,98]]:
    single(val,mask=False,show=False,free=True)
 scan()
