from orbit876 import *
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun,get_body
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
src=SkyCoord(84.109687,-24.244892,unit='deg',frame='icrs')
sites={
 'Cerro Tololo, Chile':(-70.8065,-30.169,2200),
 'Sutherland, South Africa':(20.81,-32.3794,1798),
 'Siding Spring, Australia':(149.0661,-31.2733,1165),
 'Haleakala, Hawaii':(-156.257,20.707,3050),
 'El Teide, Spain':(-16.51,28.3,2390),
 'Mount Hopkins, Arizona':(-110.885,31.68,2300),
}
def to_utc(bjd,site):
    t=Time(bjd,format='jd',scale='tdb',location=site)
    f=t
    for i in range(3):f=t-f.light_travel_time(src,kind='barycentric')
    return f.utc
def fmt(t):
    t=t.utc.copy();t.precision=0
    return t.isot
def forecast():
    chain=np.load('checks/fit_full_32497.npz')['samples']
    r=summary(chain)
    P=r.period_days.to_numpy();T=r.btjd.to_numpy();d=r.duration_h.to_numpy()
    n=np.arange(1001,1150)
    tb=2457000+T[:,None]+n[None,:]*P[:,None]
    allow=(np.median(tb,axis=0)>Time("2026-12-17T00:00:00").jd)&(np.median(tb,axis=0)<Time('2027-04-01').jd)
    n=n[allow];tb=tb[:,allow]
    ts=np.quantile(tb,[.025,.16,.5,.84,.975],axis=0)
    bjd=ts[2]
    ti=np.median(tb-d[:,None]/48,axis=0);te=np.median(tb+d[:,None]/48,axis=0)
    win=[]
    for nm,(lon,lat,height) in sites.items():
        loc=EarthLocation.from_geodetic(lon,lat,height)
        tc=to_utc(bjd,loc)
        ingress=to_utc(ti,loc);egress=to_utc(te,loc)
        margin=2.25*u.hour
        tt=tc[:,None]+np.linspace(-1,1,19)[None,:]*margin
        a=AltAz(obstime=tt,location=loc,pressure=0*u.hPa)
        u0=src.transform_to(a)
        alt=u0.alt.deg
        sun=get_sun(tt).transform_to(a).alt.deg
        moon=get_body('moon',tc,loc)
        ang=moon.separation(src.transform_to(moon.frame)).deg
        malt=moon.transform_to(AltAz(obstime=tc,location=loc,pressure=0*u.hPa)).alt.deg
        peak=np.min(alt,axis=1);night=np.max(sun,axis=1)
        for j,cycle in enumerate(n):
            if (peak[j]<23 or night[j]>-12):continue
            strict=peak[j]>=30 and night[j]<=-18 and (ang[j]>35 or malt[j]<0)
            win.append([int(cycle),nm,lon,lat,height,fmt(tc[j]-margin),fmt(ingress[j]),fmt(tc[j]),fmt(egress[j]),fmt(tc[j]+margin),round(bjd[j],7),round((ts[2,j]-ts[0,j])*1440,2),round((ts[4,j]-ts[2,j])*1440,2),round(peak[j],1),round(alt[j,9],1),round(night[j],1),round(ang[j],1),round(malt[j],1),int(strict)])
    w=pd.DataFrame(win,columns='cycle site longitude latitude elevation_m start_utc ingress_utc center_utc egress_utc end_utc bjd_tdb lo95_min hi95_min min_alt_deg mid_alt_deg max_sun_deg moon_sep_deg moon_alt_deg best'.split()).sort_values(['cycle','best','min_alt_deg'],ascending=[True,False,False])
    w.to_csv('checks/observing_windows.csv',index=False)
    print(len(w),'suitable',w.best.sum(),'stronger')
    print(w[w.best>0][['cycle','site','center_utc','min_alt_deg','max_sun_deg','moon_sep_deg','lo95_min','hi95_min']].head(10).to_string(index=False))
    q=pd.DataFrame(dict(cycle=n,center_bjd_tdb=bjd,q025=ts[0],q16=ts[1],q84=ts[3],q975=ts[4],first_bjd_tdb=ti,last_bjd_tdb=te))
    q.to_csv("checks/transit_predictions.csv",index=False,float_format="%.9f")
if __name__=='__main__':forecast()
