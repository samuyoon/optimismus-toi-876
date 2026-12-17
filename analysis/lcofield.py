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
def frame_index(first_url):
    """Return public frame metadata only. The archive's total count can be an estimate."""
    fields = ("id", "filename", "observation_date", "exposure_time", "site_id",
              "primary_optical_element", "configuration_type", "reduction_level", "instrument_id")
    results = {}
    query = {}
    while True:
        response = requests.get(first_url, params=query, timeout=(14, 100))
        response.raise_for_status()
        page = response.json()["results"]
        before = len(results)
        for frame in page:
            results[frame["id"]] = {key: frame[key] for key in fields}
        if len(page) < params["limit"]:
            break
        if len(results) == before:
            raise ValueError("LCO pagination stopped advancing")
        # The last frame can appear again at the end of the next time interval.
        query["end"] = min(frame["observation_date"] for frame in page)
        time.sleep(0.25)
    return pd.DataFrame(results.values(), columns=fields).to_csv(index=False).encode()


def get():
    destination = Path("follow/catalogs/lco_frame_index.csv")
    destination.parent.mkdir(exist_ok=True, parents=True)
    destination.write_bytes(frame_index(requests.Request("GET", url, params=params).prepare().url))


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
