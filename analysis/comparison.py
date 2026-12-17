from window876 import *
from concurrent.futures import ProcessPoolExecutor
def controls(r):
    ti,s=int(r['TICID']),int(r['s'])
    t,y=slc(ti,s)
    dt=np.median(np.diff(t))
    with np.load(f'data/{ti}/{s}.npz') as f:
        q=np.isfinite(f['TIME']+f['TIMECORR'])
        xt=f['TIME'][q];ct=f['TIMECORR'][q]
        t=t-np.interp(t,xt,ct)
    with np.load(f'data/{tid}/{s}.npz') as f:
        q=np.isfinite(f['TIME']+f['TIMECORR'])
        xt=f['TIME'][q];ct=f['TIMECORR'][q]
        t=t+np.interp(t,xt-ct,ct)
    phi=np.arange(0,1,1/100)*p0
    data={s:(t,y,dt)}
    m=np.array([measure(data,p0,t0+k,d0) for k in phi])
    loc=bn.nanmedian(m[6:-5,2]);scale=mad(m[6:-5,2])
    if scale<=0:scale=np.nan
    return [ti,s,r['sep'],*m[0],loc,scale,*((m[:,2]-loc)/scale)]
def run():
    d=pd.read_csv('checks/comparison_stars.csv')
    rows=d.to_dict(orient='records')
    with ProcessPoolExecutor(2) as pool:v=list(pool.map(controls,rows))
    z=pd.DataFrame(v,columns='tid sector sep depth se score count loc scale'.split()+[f'phase{i}' for i in range(100)])
    z.to_csv('checks/field_controls.csv',index=False)
    good=z[(z['count']>=4)&z.phase0.notna()]
    x=good.phase0
    print(len(good),good.tid.nunique(),'median',x.median(),'MAD',mad(x.values),'range',x.min(),x.max(),'exceed',(abs(x)>3).sum())
    print(good.groupby('sector').phase0.agg(['count','median','min','max']).round(2))
    print(good.nlargest(3,'phase0')[['tid','sector','phase0','score']])
    yy=good.groupby('tid')[[f'phase{i}' for i in range(100)]].mean()
    ynorm=yy.median(0).to_numpy()
    print('median star',ynorm[0],'pct',np.mean(ynorm<ynorm[0]),'middle98',np.nanpercentile(ynorm,[1,99]))
if __name__=='__main__':run()
