"""Historical sky check. Measure the position of TOI-876 and any fixed background
at its later position, with empirical field stars as calibration. The POSS-I scans are
nonlinear photographic densities. No hard contrast limit or stellar exclusion results.
"""
from pathlib import Path
import pandas as pd,numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
path=Path('follow/plates');ticstar=2963392606627366912
def mad(a):
 return 1.4826*np.median(abs(a-np.median(a)))
def pos(g,epoch,w):
    ra=g.ra.values+(epoch-2016)*g.pmra.fillna(0).values/3.6e6/np.cos(np.deg2rad(g.dec.values))
    dec=g.dec.values+(epoch-2016)*g.pmdec.fillna(0).values/3.6e6
    return np.stack(w.world_to_pixel_values(ra,dec),axis=1)
def dist(xy):
 return np.linalg.norm(xy,axis=-1)
def centroid(a,vec):
    x,y=vec
    i,j=round(x),round(y)
    b=a[j-10:j+11,i-10:i+11];Y,X=np.indices(b.shape)
    r=np.hypot(X+i-10-x,Y+j-10-y)
    level=np.median(b[(r>7)&(r<10)])
    z=np.clip(b-level-1.0*mad(b[(r>7)&(r<10)]),0,None)*(r<6.5)
    if z.sum()<=0:return np.array([np.nan,np.nan])
    return np.array([np.sum(z*(X+i-10))/z.sum(),np.sum(z*(Y+j-10))/z.sum()])
def astrometry(a,w,g,epoch):
    xy=pos(g,epoch,w);nn=cKDTree(xy).query(xy,2)[0][:,1]
    valid=(np.min(xy,axis=1)>24)&(np.max(xy,axis=1)<min(a.shape)-24)
    prior=(g.phot_g_mean_mag.between(13.,17.5).values)&valid&(nn>13)&np.isfinite(g.pmra)
    ix=np.flatnonzero(prior)
    cent=np.array([centroid(a,v) for v in xy[ix]])
    diff=cent-xy[ix]
    X=lambda v:np.column_stack((np.ones(len(v)),(v-416)/416.))
    ok=np.isfinite(diff[:,0])&(dist(diff)<4.)
    for _ in range(5):
       beta=np.linalg.lstsq(X(xy[ix][ok]),diff[ok],rcond=None)[0]
       residual=dist(diff-X(xy[ix])@beta)
       ok=residual<max(.8,3.*np.median(residual[ok]))
    rms=np.mean(residual[ok]**2)**.5
    project=lambda v:v+X(v)@beta
    return project,valid,nn,int(ok.sum()),rms,beta
def estimate(a,x,y,scale=1.6):
    i,j=round(x),round(y)
    b=a[j-5:j+6,i-5:i+6];Y,X=np.indices(b.shape)
    u=X+i-5-x;v=Y+j-5-y
    rad2=u*u+v*v
    ok=rad2<25
    # A local intercept and slopes remove a sky gradient or a diffuse wing.
    A=np.column_stack([np.exp(-.5*rad2[ok]/scale**2),np.ones(ok.sum()),u[ok],v[ok]])
    w=np.linalg.pinv(A)[0]
    return w@b[ok]
def one(color):
    a,h=fits.getdata(path/f'poss1_{color}.fits',header=True)
    epoch=Time(h['DATE-OBS']).jyear;w=WCS(h)
    g=pd.read_csv(path/'field.csv')
    g0=g[g.source_id==ticstar]
    project,valid,nn,n,rms,beta=astrometry(a,w,g,epoch)
    xy=project(pos(g,epoch,w))
    center=project(pos(g0,epoch,w))[0]
    c=centroid(a,center)
    deg=pos(g0,epoch+1,w)-pos(g0,epoch,w)
    pixscale=np.hypot(g0.pmra.iloc[0],g0.pmdec.iloc[0])/(1e3*dist(deg)[0])
    print(color,h['PLTLABEL'],round(epoch,3),n,'refs rms arcsec',round(rms*pixscale,3),'pred',center.round(2),'measured',c.round(2),'star residual',round(dist(c-center)*pixscale,3))
    # Use equal-radius azimuths near the old star to characterize the photographic halo.
    # Samples are correlated, not independent draws. The radial trend is preserved.
    rows=[];field=[]
    test=(np.array([2018.94,2020.96,2026.88]))
    for year in test:
        xp=project(pos(g0,year,w))[0];dx=xp-center;rad=dist(dx)
        angles=np.linspace(0,2*np.pi,180,endpoint=False)
        ring=center+rad*np.column_stack([np.cos(angles),np.sin(angles)])
        off=ring[dist(ring-xp)>5]
        sky=np.array([estimate(a,x,y) for x,y in off])
        val=estimate(a,*xp);med=np.median(sky);sd=mad(sky)
        row=dict(color=color,plate=h['PLTLABEL'],date=h['DATE-OBS'],plate_year=epoch,year=year,scale_arcsec_per_pixel=pixscale,reference_count=n,reference_rms_arcsec=rms*pixscale,target_residual_arcsec=dist(c-center)*pixscale,old_x=center[0],old_y=center[1],new_x=xp[0],new_y=xp[1],separation_arcsec=rad*pixscale,plate_score=val,ring_median=med,ring_scatter=sd,ring_scaled_score=(val-med)/sd,ring_percentile=np.mean(val>sky),ring_max=sky.max())
        print('later epoch',year,'offset',round(rad*pixscale,2),'ring scores',np.round([val,med,sd,(val-med)/sd],2))
        rows.append(row)
    # Reference-star responses provide context only. No approximation of completeness.
    use=valid&(nn>11)&np.isfinite(g.pmra)&(g.source_id!=ticstar)
    for j in np.nonzero(use)[0]:
        v=estimate(a,*xy[j]);r=g.iloc[j]
        field.append(dict(color=color,source_id=g.source_id.iloc[j],rp=r.phot_rp_mean_mag,bp=r.phot_bp_mean_mag,G=r.phot_g_mean_mag,response=v))
    df=pd.DataFrame(field)
    m=df.rp if color=='red' else df.bp
    df['mag_bin']=np.floor(m)
    df['over5']=df.response>rows[-1]['ring_median']+5*rows[-1]['ring_scatter']
    print(df.groupby('mag_bin').agg(n=('G','count'),median=('response','median'),brighter=('over5','sum')).round(1).loc[15:21])
    return pd.DataFrame(rows),df
def run():
 res=[one(c) for c in ('red','blue')]
 for k,name in enumerate(['positions','field']):
    pd.concat([t[k] for t in res]).to_csv('checks/plates_'+name+'.csv',index=False)
if __name__=='__main__':run()
