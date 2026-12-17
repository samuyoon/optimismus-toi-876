"""Check public ZTF catalog photometry near predicted times.
Use exposure midpoint, BJD_TDB, 2 arcsec Gaia matching and catalog flags equal to zero.
Detection-conditioned samples have a faint-limit bias. No non-detection is used to exclude an eclipse.
"""
from lcofield import *
from orbit876 import summary
from astropy.coordinates import SkyCoord
def go():
 z=pd.read_csv('follow/catalogs/ztf2.csv')
 sky=SkyCoord(z.ra,z.dec,unit='deg')
 target=pd.read_csv('gaia/dr4/dr4.csv');ngbr=pd.read_csv('gaia/dr4/near_astrometry.csv')
 g=pd.concat([z0[['source_id','ra','dec']] for z0 in (target,ngbr)],ignore_index=True)
 ids=[2963392606627366912,2963392610925224832,2963392606627502720,2963392297389844736]
 g=g.set_index('source_id').loc[ids]
 g['tic']=[32497972,32497970,708386557,708386547]
 pairs=SkyCoord(g.ra,g.dec,unit='deg')
 ix,d2,_=sky.match_to_catalog_sky(pairs)
 z['tic']=g.tic.to_numpy()[ix];z['sep']=d2.arcsec
 z=z[(z.sep<2.)&(z.catflags==0)].copy()
 ref=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
 post=summary(np.load('checks/fit_full_32497.npz')['samples'])
 tp=Time(z.mjd.values,format='mjd',scale='utc',location=EarthLocation.from_geodetic(-116.86,33.36,1713))+z.exptime.values*.5*u.s
 z['bjd']=(tp.tdb+tp.light_travel_time(star)).jd
 z['hjd_check_s']=((tp.utc+tp.light_travel_time(star,kind='heliocentric')).jd-z.hjd.values)*86400
 n=np.rint((z.bjd-2457000-ref.btjd)/ref.period_days).values
 z['cycle']=n.astype(int)
 z['hour']=24*(z.bjd-2457000-ref.btjd-ref.period_days*n)
 dx=24*(z.bjd.values[None,:]-2457000-post.btjd.values[:,None]-post.period_days.values[:,None]*n[None,:])
 z['prob_in']=np.mean(abs(dx)<post.duration_h.values[:,None]*.5,axis=0)
 z['inside']=z.prob_in>.90
 z['baseline_mag']=z.oid.map(z[z.prob_in<.01].groupby('oid').mag.median())
 z['faint_mag']=z.mag-z.baseline_mag
 z['loss_pct']=100*(1-10**(-.4*z.faint_mag))
 z['formal_pct']=.4*np.log(10)*(100-z.loss_pct)*z.magerr
 z.to_csv('checks/ztf.csv',index=False)
 s=z.groupby(['tic','filtercode','oid'],as_index=False).agg(n=('mag','count'),in_window=('inside','sum'),typical_error_mag=('magerr','median'),nearest_hr=('hour',lambda x:abs(x).min()),baseline_mag=('baseline_mag','first'))
 s.to_csv('checks/ztf_summary.csv',index=False)
 print(s.round(4).to_string(index=False))
 print(z[z.inside][['tic','filtercode','hour','prob_in','baseline_mag','mag','magerr','loss_pct','formal_pct','limitmag','hjd_check_s']].round(3).to_string(index=False))
if __name__=='__main__':go()
