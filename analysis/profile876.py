"""Line-profile diagnostic using the two CHIRON exposures and PHOENIX-ACES.
These are observer-frame lags, not precision RVs. A displaced copy of the empirical
correlation tests sensitivity to twin stars only. No planet probability is inferred.
"""
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate,find_peaks,peak_widths
from scipy.interpolate import CubicSpline
from functools import lru_cache
C=299792.458
root=Path('follow/phoenix')
step=.25
vel=np.arange(-130.,130.+step/2.,step)
# Intervals are in air angstroms, chosen to avoid the stronger atmospheric bands.
bands=[(4750,6250),(6350,6500),(6600,6810),(7400,7550),(7740,7920),(8430,8720)]
@lru_cache
def template(T):
 w=fits.getdata(root/'wave.fits').astype(float)
 f=fits.getdata(root/f't{T}.fits').astype(float)
 use=(w>4710)&(w<8760)
 vac=w[use];y=f[use]
 sig2=(1.e4/vac)**2
 air=vac/(1.+.05792105/(238.0185-sig2)+.00167917/(57.362-sig2))
 return C*np.log(air),y
def norm(y,width):
 sm=gaussian_filter1d(y,width)
 return np.clip((y-sm)/np.maximum(.58*np.median(sm),sm),-.95,.38)
def ccf(file,T):
 a,h=fits.getdata(file,header=True);R=h['RESOLUTN']
 x,y=template(T);model_sig=C/R/2.355/step
 n=len(vel)//2
 results=[]
 for i,order in enumerate(a):
    wa,fl=order.astype(float).T
    if not np.all(np.diff(wa)>0) or not np.isfinite(fl).all() or np.median(fl)<=0:continue
    l=C*np.log(wa);line=[]
    for lo,hi in bands:
        p=np.arange(max(l[75],C*np.log(lo)),min(l[-75],C*np.log(hi)),step)
        if len(p)*step<700:continue
        fobs=CubicSpline(l,fl)(p)
        fmod=gaussian_filter1d(np.interp(p,x,y),model_sig)
        zz=norm(fobs,36./step);mm=norm(fmod,36./step)
        taper=np.ones(len(p))
        n0=round(100./step)
        taper[:n0]=np.sin(np.linspace(0,np.pi/2,n0))**2
        taper[-n0:]=taper[:n0][::-1]
        zz=(zz-zz.mean())*taper;mm=(mm-mm.mean())*taper
        v=correlate(zz,mm,method='fft',mode='full')/np.sqrt((zz@zz)*(mm@mm))
        part=v[len(zz)-1-n:len(zz)+n]
        if np.isfinite(part).all():line.append((len(p),part))
    if line:results.append(np.average([z[1] for z in line],axis=0,weights=[z[0] for z in line]))
 return np.array(results)
def outer_fraction(time):
    # The 180 degree node ambiguity does not change the absolute line splitting.
    z=pd.read_csv('gaia/dr4/dr4binary.csv')
    z=z[(z.source_id==2963392606627366912)&(z.solution_type=='Orbital')].iloc[0]
    M=(Time(time,format='jd',scale='tdb').tcb.jd-Time(2017.5,format='jyear',scale='tcb').jd-z.t_periastron)*2*np.pi/z.period
    e=z.eccentricity;w=np.deg2rad(z.arg_periastron)
    E=M
    for _ in range(16):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2((1+e)**.5*np.sin(E/2),(1-e)**.5*np.cos(E/2))
    return abs(np.cos(nu+w)+e*np.cos(w))*np.sin(np.deg2rad(z.inclination))*29.7847*(1.18/(z.period/365.25))**(1/3)/np.sqrt(1-e*e)
def measure(y):
    i=y.argmax()
    u=vel[i];norm=y[i]
    x=vel-u
    l=np.interp(.5*norm,y[i-18*4:i+1],x[i-18*4:i+1])
    r=np.interp(.5*norm,y[i:i+18*4][::-1],x[i:i+18*4][::-1])
    idx=find_peaks(y)[0]
    subset=idx[(abs(x[idx])>=8.)&(abs(x[idx])<80.)]
    j=subset[np.argmax(y[subset])] if len(subset) else None
    return dict(primary_lag=u,peak=norm,fwhm=r-l,next_max_rel=y[j]/norm if j is not None else np.nan,next_sep=x[j] if j is not None else np.nan)
def run():
    tab=[];curves={'lag_kms':vel};inj=[]
    midpoint=pd.read_csv('checks/chiron.csv').CHIRON_bjd_tdb.mean()
    expected=outer_fraction(midpoint)
    for f in sorted(Path('spec').glob('*-ct*.fits')):
        for t in [3600,3900,4200]:
            vals=ccf(f,t);corr=np.mean(vals,axis=0)
            lab=f.stem.split('_')[-1]+'_'+str(t)
            curves[lab]=corr
            result=measure(corr)
            tab.append(dict(exposure=f.stem,model_T=t,orders=len(vals),**result))
            if t!=3900:continue
            # Use the observed mean correlation itself as a single-star profile.
            # This experiment copies noise together with signal and does not bound flux.
            for shift in [0.,4.,6.,8.,10.,expected,12.,15.,20.,30.]:
                u=vel-result['primary_lag']
                y2=corr+np.interp(u-shift,u,corr,left=0,right=0)
                base=y2.max()
                peak=find_peaks(y2,prominence=.1*base)[0]
                peak=peak[(u[peak]>-4)&(u[peak]<shift+4)&(y2[peak]>.50*base)]
                v=np.min(y2[peak[0]:peak[-1]+1])/np.min(y2[peak]) if len(peak)>1 else 1.
                inj.append(dict(exposure=f.stem,separation_kms=shift,significant_peaks=len(peak),valley_drop=1.-v,nominal_orbit_spacing=shift==expected))
                if shift==expected:curves[lab+'_clone']=y2
    a=pd.DataFrame(tab);b=pd.DataFrame(inj)
    print(a.round(4).to_string(index=False))
    print(b.head(10).round(4).to_string(index=False))
    a.to_csv('checks/spectral_profile.csv',index=False);b.to_csv('checks/twin_sensitivity.csv',index=False)
    pd.DataFrame(curves).to_csv('checks/velocity_profiles.csv',index=False)
if __name__=='__main__':run()
