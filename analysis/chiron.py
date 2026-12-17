"""Cross-instrument sanity check only. Not a high-precision RV analysis.
Use the offset of O2 bands to estimate the relative zero point between the wavelength
scales of two TRES exposures and two CHIRON exposures. Compare the stellar absorption
on orders with little atmospheric absorption and add the differential BCV.
"""
from tres import *
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy.time import Time
from astropy import units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
def normalized(w,x,hi=16):
    a=c*np.log(w.astype('float64'))
    g=gauss(x.astype(float),hi)
    good=np.median(g)
    if good<=0: return None
    r=(x-g)/np.maximum(g,.65*good)
    return a,gauss(np.clip(r,-.92,.45),.82)
def velocity(tres,chi,mask,hi=16,dv=.25):
    wt,ft=tres
    wc,fc=chi
    vel=np.arange(-160,160+dv/2,dv);n=len(vel)//2
    res=[]
    for i,(wx,fx) in enumerate(zip(wc,fc)):
        if np.any(np.diff(wx)<=0):continue
        result=normalized(wx,fx,hi)
        if result is None:continue
        x,v=result
        obs=[]
        for j,(ww,ff) in enumerate(zip(wt,ft)):
            if ww[30]>wx[-30] or ww[-30]<wx[30]:continue
            r=normalized(ww,ff,hi)
            if r is None:continue
            u0,y0=r
            for lo,high in mask:
                grid=np.arange(max(c*np.log(lo),u0[55],x[55]),min(c*np.log(high),u0[-55],x[-55]),dv)
                if len(grid)*dv<330:continue
                a=CubicSpline(u0,y0)(grid);b=CubicSpline(x,v)(grid)
                # Exclude the ends of both orders using a short cosine taper.
                taper=np.ones(len(a))
                e=np.sin(np.linspace(0,np.pi/2,150))**2
                taper[:150]=e;taper[-150:]=e[::-1]
                a=(a-a.mean())*taper;b=(b-b.mean())*taper
                cc=correlate(b,a,mode='full',method='fft')/np.sqrt((a@a)*(b@b))
                out=cc[len(a)-1-n:len(a)+n];obs.append((len(a),out))
        if obs:
            y=np.average([v[1] for v in obs],axis=0,weights=[v[0] for v in obs])
            if np.isfinite(y).all():res.append((i,y))
    def peak(y):
        j=y.argmax()
        if j<5 or j>=len(y)-5:return vel[j]
        a,b,_=np.polyfit(vel[j-5:j+6]-vel[j],y[j-5:j+6],2)
        return vel[j]-.5*b/a
    rng=np.random.default_rng(78126)
    mat=np.array([r[1] for r in res])
    ctr=peak(mat.mean(axis=0))
    boost=[peak(mat[k].mean(axis=0)) for k in rng.integers(len(mat),size=(1500,len(mat)))]
    return len(mat),ctr,np.percentile(boost,[2.5,97.5]),[peak(m) for m in mat]
def run():
    loc=EarthLocation.from_geodetic(-70.8065,-30.169,2200)
    tar=SkyCoord(84.109687,-24.244892,unit='deg')
    clean=[(4750,6250),(6350,6500),(6600,6810),(7400,7550),(7740,7920),(8430,8720)]
    oxygen=[(6866,6894),(7595,7680)]
    out=[]
    for a in sorted(glob.glob('spec/TIC00*.fits')):
        wt,ft,h=read(a);bc1=h['BCV']
        for b in sorted(glob.glob('spec/*-ct*.fits')):
            z,g=fits.getdata(b,header=True)
            wc,fc=z[:,:,0].astype('float64'),z[:,:,1].astype('float64')
            t=Time(g['DATE-OBS'],location=loc)+g['EXPTIME']*.5*u.s
            bc2=tar.radial_velocity_correction(obstime=t).to_value('km/s')
            jd=(t.tdb+t.light_travel_time(tar)).jd
            geo=bc2-bc1
            nt,tt,tq,peaks=velocity((wt,ft),(wc,fc),oxygen)
            for kind,bands in [('clean',clean),('blue',[(4750,6200)])]:
                ns,st,sq,_=velocity((wt,ft),(wc,fc),bands)
                delta=geo-tt
                out.append(dict(TRES=Path(a).stem,CHIRON=Path(b).stem,CHIRON_bjd_tdb=jd,BCV_diff=geo,oxygen_orders=nt,oxygen_peak=tt,oxygen_individual=' '.join('%.3f'%v for v in peaks),bands=kind,orders=ns,stellar_peak=st,delta_kms=st+delta,low_orderboot=sq[0]+delta,high_orderboot=sq[1]+delta))
    q=pd.DataFrame(out)
    q.to_csv('checks/chiron.csv',index=False)
    print(q[['BCV_diff','oxygen_peak','oxygen_individual','bands','orders','stellar_peak','delta_kms','low_orderboot','high_orderboot']].round(3).to_string(index=False))
if __name__=='__main__':run()
