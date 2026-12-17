"""Download a single public Sky Patrol V3 reduced-aperture light curve by Gaia identifier."""
import json
from pathlib import Path
from asassnV3 import Client
def load_public():
 c=Client(base_url='https://asassn-v3.ifa.hawaii.edu',token='',notices=False,timeout=55,retries=1,threads=1,downloads=1)
 r=c.star_lc('Gaia DR3 2963392606627366912')
 p=Path('follow/catalogs')
 p.mkdir(exist_ok=True,parents=True)
 x=r.to_pandas()
 print('measurements',len(x),x.columns.tolist())
 print(list(r.header.keys()),str(r.header.get('citation'))[:188])
 x.to_csv(p/'asassn_to876.csv',index=False)
 (p/'asassn_to876.json').write_text(json.dumps(r.header,indent=2,default=str))
 print(x.iloc[:2,:15].to_string(index=False))
if __name__=='__main__':load_public()
