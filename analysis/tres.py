import numpy as np,pandas as pd,glob,re
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d as gauss
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from pathlib import Path
c=299792.458
def read(f):
    d,h=fits.getdata(f,header=True)
    s=''.join([str(h[k]).ljust(68) for k in h if k.startswith('WAT2_')])
    a=re.findall('spec[0-9]+ = "([^"]+)"',s)
    W=[]
    for j,row in enumerate(a):
        z=np.array(row.split(),float)
        assert z[2]==2 and z[11]==2 and z[5]==len(d[j]) and z[0]==j+1
        norm=((np.arange(int(z[5]))+1)*2-z[13]-z[14])/(z[14]-z[13])
        w=(np.polynomial.legendre.legval(norm,z[15:15+int(z[12])])+z[10])*z[9]/(1+z[6])
        W.append(w)
    assert len(W)==len(d)
    return np.array(W),d.astype(float),h
def solve(mask,hi=15,smooth=.8,maxv=160,dv=.25):
    folds=[]
    f1,f2=sorted(glob.glob('spec/TIC00*.fits'))
    w0,d0,h0=read(f1); w1,d1,h1=read(f2)
    b0=h0['BCV'];b1=h1['BCV']
    n=int(maxv/dv);grid=np.arange(-n,n+1)*dv;vel=grid+b1-b0
    for j,(wa,wb,ya,yb) in enumerate(zip(w0,w1,d0,d1)):
        x=np.log(wa)*c;z=np.log(wb)*c
        u=np.arange(max(x[90],z[90]),min(x[-90],z[-90]),dv)
        used=np.zeros(len(u),bool)
        for l,h in mask:used|=(u>=c*np.log(l))&(u<=c*np.log(h))
        if used.sum()*dv<270:continue
        def norm(t,y):
            g=gauss(y,hi)
            r=(y-g)/np.maximum(np.nanmedian(g)*.6,g)
            r=np.clip(r,-.92,.38)
            v=CubicSpline(t,gauss(r,smooth))(u)
            v[~used]=0
            return v
        a=norm(x,ya);b=norm(z,yb)
        cc=correlate(b,a,mode='full',method='fft')/np.sqrt((a@a)*(b@b))
        out=cc[len(a)-1-n:len(a)+n]
        if np.isfinite(out).all():folds.append((j,wa[1152],out))
    def peak(y):
        i=np.argmax(y)
        if i<3 or i>=len(y)-3:return vel[i]
        xx=np.polyfit(vel[i-3:i+4]-vel[i],y[i-3:i+4],2)
        return vel[i]-.5*xx[1]/xx[0]
    C=np.array([a[2] for a in folds])
    rng=np.random.default_rng(4816)
    boots=[peak(np.mean(C[k],axis=0)) for k in rng.integers(0,len(C),size=(1500,len(C)))]
    single=pd.DataFrame([(j,w,peak(cc),cc.max()) for j,w,cc in folds],columns='order center_A peak_kms corr'.split())
    print(len(C),'dBCV',b1-b0,'observed shift',round(peak(C.mean(axis=0))-b1+b0,3),'corrected shift',round(peak(C.mean(axis=0)),3),'contr',np.round(np.percentile(boots,[2.5,16,50,84,97.5]),3),'median',round(single.peak_kms.median(),3),'r',C.mean(axis=0).max().round(3))
    return vel,C.mean(axis=0),single
if __name__=='__main__':
    print('clean lines')
    clean=[(4750,6250),(6350,6500),(6600,6810),(7400,7550),(7740,7920),(8430,8720)]
    vel,main,z=solve(clean)
    z.to_csv('checks/tres_orders.csv',index=False)
    for sig in [.55,1.15]:solve(clean,smooth=sig)
    print("blue only");solve([(4700,6200)])
    print('terrestrial oxygen bands')
    _,tel,_=solve([(6866,6894),(7595,7680)])
    pd.DataFrame(dict(velocity_kms=vel,star=main,oxygen=tel)).to_csv('checks/tres.csv',index=False)
    q=pd.read_csv('checks/fit_full_32497.csv',index_col=0)
    for mult in [1,2]:
        p=mult*q.loc['period_days','0.5'];t0=q.loc['btjd','0.5']
        ph=np.array([((read(f)[2]['HJDN']-2457000+.0008-t0)/p)%1 for f in sorted(glob.glob('spec/TIC00*.fits'))])
        print('phase',mult,ph,'delta sin',np.diff(np.sin(2*np.pi*ph)))
