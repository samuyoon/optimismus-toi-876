"""Public PHOENIX/ACES model spectra (Husser et al.) for the conditional line-profile test."""
import requests,hashlib,io
from pathlib import Path
from astropy.io import fits
base='https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/'
name='PHOENIX-ACES-AGSS-COND-2011'
files={'wave.fits':'WAVE_'+name+'.fits'}
for T,logg in [(3900,4.50),(3600,5.),(4200,4.50)]:
 files[f't{T}.fits']=f'{name}/Z-0.0/lte{T:05d}-{logg:.2f}-0.0.{name}-HiRes.fits'
def get():
 root=Path('follow/phoenix')
 root.mkdir(exist_ok=True,parents=True)
 for n,href in files.items():
    dst=root/n
    if dst.exists():continue
    try:
        url=base+href;r=requests.get(url,timeout=(20,85))
        print(n,r.status_code,len(r.content),r.content[:41])
        if r.ok and r.content.startswith(b'SIMPLE'):
            data=fits.getdata(io.BytesIO(r.content));print(n,len(data),data[:2],data[-2:])
            dst.write_bytes(r.content);dst.with_suffix('.url').write_text(url)
    except Exception as e: print(str(e)[:168])
if __name__=='__main__':get()
