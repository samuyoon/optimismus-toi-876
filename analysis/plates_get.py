"""Retrieve archival POSS-I scientific data and Gaia DR3 positions for local astrometric ties."""
import requests,concurrent.futures as cf
from pathlib import Path
from urllib.parse import urlencode
from astropy.io import fits
import hashlib,io,json
root=Path('follow/plates')
root.mkdir(exist_ok=True,parents=True)
d={x+'.fits':'https://archive.stsci.edu/cgi-bin/dss_search?'+urlencode(dict(v=x,r='84.1096',d='-24.24476',e='J2000',h='14.0',w='14.0',f='fits',c='none',fov='NONE',v3='')) for x in ['poss1_red','poss1_blue']}
q="SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,phot_bp_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',84.1096,-24.24476,0.165))"
d['field.csv']='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
def request(item):
 name,u=item
 try:
    f=root/name
    if f.exists():return
    r=requests.get(u,timeout=(14,80))
    print(name,r.status_code,len(r.content),r.content[:58])
    if r.ok and name.endswith('fits') and r.content.startswith(b'SIMPLE'):
        h=fits.getheader(io.BytesIO(r.content))
        print(name,h.get('DATE-OBS'),h.get('PLATEID'),h.get('PLTLABEL'),h.get('NAXIS1'))
    elif r.ok and name.endswith('.csv') and r.content.startswith(b'source_id'):pass
    else:return
    f.write_bytes(r.content);f.with_suffix('.url').write_text(u)
 except Exception as e:print(str(e)[:123])
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as p:list(p.map(request,d.items()))
