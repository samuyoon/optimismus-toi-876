import numpy as np, re
from astropy.wcs import WCS
from astropy.io import fits
from pathlib import Path
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares
from functools import lru_cache
@lru_cache
def combine(cam,ccd,cx,cy):
    opts={}
    for f in Path('prf').glob(f'*-prf-{cam}-{ccd}-*.fits'):
        y,x=map(int,re.search('row([0-9]+)-col([0-9]+)',f.stem).groups())
        opts[(x,y)]=f
    gx,gy=[sorted(set(v[i] for v in opts)) for i in (0,1)]
    def weights(v,g):
        j=np.clip(np.searchsorted(g,v),1,len(g)-1)
        b=np.clip((v-g[j-1])/(g[j]-g[j-1]),0,1)
        return [(g[j-1],1-b),(g[j],b)]
    out=sum(fits.getdata(opts[(x,y)])*a*b for x,a in weights(cx,gx) for y,b in weights(cy,gy))
    return spline_filter(out,order=3)
def sample(img,dx,dy):
    return map_coordinates(img,np.array([58+9*dy,58+9*dx]),order=3,mode='constant',prefilter=False)
def props(h):
    a,b=h[0].header,h[2].header;w=WCS(b)
    y,x=np.indices(h[2].data.shape)
    pr=combine(a['CAMERA'],a['CCD'],int(b['CRVAL1P']+np.median(x)),int(b['CRVAL2P']+np.median(y)))
    return w,x,y,pr
def refpos(t,stars):
    yr=(np.nanmedian(t)+2457000.-2457389.)/365.25
    ra=stars.ra.to_numpy()+yr*stars.pmra.fillna(0).to_numpy()/3.6e6/np.cos(np.deg2rad(stars.dec.to_numpy()))
    dec=stars.dec.to_numpy()+yr*stars.pmdec.fillna(0).to_numpy()/3.6e6
    return ra,dec
def cal(w,X,Y,prf,starra,stardec,flux):
    x,y=w.world_to_pixel_values(starra,stardec)
    xy0=np.array([x[0],y[0]])
    R=np.hypot(X-x[0],Y-y[0]);sel=(R<=3.2)&np.isfinite(flux)
    u,v=X[sel],Y[sel];z=flux[sel]
    floor=np.percentile(z,20)
    total=(z-floor).sum()
    def err(q):
        a,b,s,h=q
        return (total*s*sample(prf,u-a,v-b)+h-z)/np.sqrt(10+np.abs(z))
    fit=least_squares(err,[*xy0,1.,floor],loss='soft_l1',f_scale=.4)
    xp,yp,scale,base=fit.x
    coords=np.array([x+xp-x[0],y+yp-y[0]]).T
    delta0=w.pixel_to_world_values(x[0],y[0])
    ex=np.array(w.world_to_pixel_values(starra[0]+1/3600/np.cos(np.deg2rad(stardec[0])),stardec[0]))-xy0
    ey=np.array(w.world_to_pixel_values(starra[0],stardec[0]+1/3600))-xy0
    return coords,total*scale,base,np.stack([ex,ey],axis=1),xy0,fit.fun.std()
