"""TRICERATOPS 1.1.0 conditional astrophysical check.
Uses the actual SPOC target aperture files and Sector 110 extraction aperture.
Reconstructs the target from the supplied tabular snapshots. No online query needed.
"""
import sys,time,json,numpy as np,pandas as pd
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
from triceratops import triceratops as tr
tid=32497972
def init():
    # Restore only the catalogue columns required by TRICERATOPS 1.1.0.
    # The snapshot predates updating the stellar properties in this function.
    x=tr.target.__new__(tr.target)
    x.ID=tid
    x.mission="TESS"
    x.search_radius=8
    x.N_pix=18
    x.pix_coords=[]
    x.TESS_images=[]
    x.col0s=[]
    x.row0s=[]
    x.trilegal_fname="32497972_gaia_background.csv"
    x.trilegal_url=None
    x.background_population_source="gaia"
    x.stars=pd.read_csv("checks/tri_stars.csv",dtype={"ID":str},float_precision='round_trip')

    x.sectors=np.array([5,6,32,33,98,107,108,109,110])
    aps=[]
    for param,value in [('mass',.590),('rad',.600),('Teff',3904),('plx',12.81115)]:
        x.update_star(tid,param,value)
    assert x.stars.rad.iloc[0]==.60
    # Epoch-dependent Gaia positions for the three brightest sources within 30 arcsec.
    g=pd.read_csv('gaia/32497972.csv')
    for s in x.sectors:
        typ='pixel' if s!=110 else 'ffi'
        with fits.open(f'{typ}/32497972/{s}.fits') as h:
            w=WCS(h[2].header)
            ra=x.stars.ra.values.copy();dec=x.stars.dec.values.copy()
            dt=(np.nanmedian(h[1].data['TIME'])+2457000.-2457389.)/365.25
            for j in range(len(x.stars)):
                sep=3600*np.hypot((g.ra-ra[j])*np.cos(np.deg2rad(dec[j])),g.dec-dec[j])
                row=g.iloc[sep.idxmin()]
                if sep.min()<3.5 and np.isfinite(row.pmra+row.pmdec):
                    ra[j]=row.ra+row.pmra*dt/3.6e6/np.cos(np.deg2rad(row.dec))
                    dec[j]=row.dec+row.pmdec*dt/3.6e6
            coords=np.stack(w.world_to_pixel_values(ra,dec),axis=1)
            x.pix_coords.append(coords)
            if s==110:
                yy,xx=np.indices(h[2].data.shape)
                a,b=w.world_to_pixel_values(84.10967,-24.24487)
                sel=np.hypot(xx-a,yy-b)<=2.
            else:sel=(h[2].data&2)>0
            aps.append(np.argwhere(sel)[:,::-1])
    x.calc_depths(tdepth=.000400,all_ap_pixels=aps,dilution_corrected=True)
    print(x.stars[x.stars.tdepth>0][['ID','rad','mass','Tmag','fluxratio','tdepth','sep (arcsec)']].to_string(index=False))
    x.stars.to_csv('checks/tri_apertures.csv',index=False)
    assert Path(x.trilegal_fname).exists()
    return x
def light(binsize=6,data='all'):
    pars=pd.read_csv('checks/fit_full_32497.csv',index_col=0)
    p=float(pars.loc['period_days','0.5']);tc=float(pars.loc['btjd','0.5'])
    q=pd.read_csv('checks/photometry.csv')
    if data=='train':q=q[q.sector!=110]
    if data=='no108':q=q[q.sector!=108]
    x=(q.btjd.values-tc-q.cycle.values*p)*1440.
    y=q.flux_ppm.values
    w=1/(q.noise_ppm.values*1.18)**2
    nb=int(150/binsize)
    edges=(np.arange(-nb,nb+2)-.5)*binsize
    W=np.histogram(x,bins=edges,weights=w)[0]
    # Bin centers are weighted mean times within each bin.
    b=np.histogram(x,bins=edges,weights=w*y)[0]/W
    t=np.histogram(x,bins=edges,weights=w*x)[0]/W
    sigma=np.median(1/np.sqrt(W))
    print('bins, scatter, error',len(t),np.std(b[np.abs(t)>65]),sigma)
    pd.DataFrame(dict(minutes=t,ppm=b,err_ppm=W**-.5)).to_csv(f'checks/tri_input_{data}_{binsize}.csv',index=False)
    return t/1440,1.+b/1e6,sigma/1e6,p
def curve(filt):
    x,y=np.loadtxt(f'follow/{tid}/TOI876I-cc20200210_{filt}_table.dat').T
    # Use only separations >= 0.1 arcsec and a monotone conservative lower envelope.
    k=(x>=.10)&(y>0);x=x[k];y=y[k]
    z=np.minimum.accumulate(y[::-1])[::-1]
    ids=np.r_[np.diff(z)>0,True]
    f=f'checks/contrast_{filt}.csv'
    np.savetxt(f,np.column_stack([x[ids],z[ids]]),delimiter=',')
    return f
def multi(repeats,N,case='none',data='all',bins=6,seed=618300):
    x=init()
    dir0=Path(f'checks/tri_{case}_{data}_{bins}_{N}')
    dir0.mkdir(exist_ok=True)
    t,v,err,p=light(bins,data)
    file=None
    if case=='880':file=curve('880')
    if case=='bounded':
        C=np.loadtxt(curve('880'),delimiter=',')
        C=np.vstack((C,[2.2,C[-1,1]+1.e-4]))
        file='checks/contrast_bounded.csv'
        np.savetxt(file,C,delimiter=',')
    if case=='soar':
        # Conservative I-band approximation read below points and curve in SOAR 2019-11-09 figure.
        # No extra constraint beyond the last reasonably secure contrast at 1 arcsec.
        C=np.array([[.10,1.5],[.15,2.1],[.20,3.4],[.32,4.35],[1.00,4.5],[2.20,4.501]])
        file='checks/contrast_soar.csv'
        np.savetxt(file,C,delimiter=',')
    for i in range(repeats):
        path=dir0/f'{seed+i}.csv'
        if path.exists():continue
        np.random.seed(seed+i)
        st=time.time()
        x.calc_probs(time=t,flux_0=v,flux_err_0=err,P_orb=p,N=N,parallel=True,verbose=int(i==0),contrast_curve_file=file,filt='TESS',exptime=bins/1440.,nsamples=5,dilution_corrected=True)
        print(seed+i,'sec',round(time.time()-st,2),'FPP',x.FPP,'NFPP',x.NFPP,'degenerate',x.FPP_degenerate,flush=True)
        if not x.FPP_degenerate:x.probs.to_csv(path,index=False)
        if i==0:print(x.probs[['ID','scenario','prob']].sort_values('prob',ascending=False).head(12).to_string(index=False))
if __name__=='__main__':multi(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4],int(sys.argv[5]),int(sys.argv[6]))
