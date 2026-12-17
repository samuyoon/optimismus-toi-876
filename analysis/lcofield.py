"""Query public Las Cumbres Observatory science frame metadata by field of view.
Keep only frame identity, date/time, duration, site and filter. No proprietary access.
"""
import requests,time,math
from pathlib import Path
import numpy as np,pandas as pd
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
iers.conf.auto_download=False
iers.conf.auto_max_age=None
star=SkyCoord(84.10967,-24.24487,unit='deg')
url='https://archive-api.lco.global/frames/'
params={'covers':'POINT(84.10967 -24.24487)','reduction_level':91,'limit':100}
def get():
 out=[];seen=set()
 while True:
    r=requests.get(url,params=params,timeout=(14,100))
    if not r.ok:
        print(r.status_code,r.text[:250])

    r.raise_for_status();a=r.json()
    if len(out)==0:print('archive',a.get('count'),list(a['results'][0]) if a.get('results') else [])
    prior=len(seen)
    for b in a.get('results',[]):
        if b['id'] in seen:continue
        seen.add(b['id'])
        out.append({k:b[k] for k in ('id','filename','observation_date','exposure_time','site_id','primary_optical_element','configuration_type','reduction_level','instrument_id','target_name') if k in b})
    print(len(out))
    if len(a.get('results',[]))<params['limit'] or len(seen)==prior or len(out)>=45000:break
    # Limit each public query to the previous time segment. Some responses estimate a total of one.
    params['end']=min(b['observation_date'] for b in a['results'])
    time.sleep(.25)
 if out:pd.DataFrame(out).to_csv('follow/catalogs/lco_frame_index.csv',index=False)
def timing():
 d=pd.read_csv('follow/catalogs/lco_frame_index.csv')
 print(d.iloc[:1].to_string(index=False))
 if 'observation_date' not in d:return
 d=d.dropna(subset=['observation_date'])
 stamp=pd.to_datetime(d.observation_date,utc=True,format='mixed')
 t=Time(stamp.dt.tz_localize(None).to_numpy(dtype='datetime64[ns]'),format='datetime64',scale='utc',location=EarthLocation.from_geocentric(0,0,0,unit='m'))+d.exposure_time.fillna(0).values*.5*u.s
 bjd=(t.tdb+t.light_travel_time(star)).jd
 phase=24*((bjd-2459221.602347358+2.14277621723/2.)%2.14277621723-2.14277621723/2.)
 d['bjd_approx']=bjd;d['offset_hr']=phase;d['abs_hr']=np.abs(phase);d['night']=stamp.dt.strftime('%Y-%m-%d')
 print('num_overlap',len(d[d.abs_hr<.82]),'closest',d.abs_hr.min())
 s=d.groupby(['site_id','night'],as_index=False).agg(n=('id','size'),closest=('abs_hr','min'),start=('bjd_approx','min'),end=('bjd_approx','max'))
 print(s.sort_values('closest').head(22).round(4).to_string(index=False))
 s.to_csv('checks/lco_nights.csv',index=False)
 d.drop(columns=['target_name'],errors='ignore').sort_values('bjd_approx').to_csv('checks/lco_frame_index.csv',index=False)
if __name__=='__main__':
 if not Path('follow/catalogs/lco_frame_index.csv').exists():get()
 if Path('follow/catalogs/lco_frame_index.csv').exists():timing()
