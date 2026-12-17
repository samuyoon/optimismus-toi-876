from heldout import *
from astropy.wcs import WCS
def extract(tid,s,ra,dec,r=2):
    with fits.open(f"ffi/{tid}/{s}.fits") as h:
        d=h[1].data
        W=WCS(h[2].header)
        x,y=W.world_to_pixel_values(ra,dec)
        cube=d['FLUX'].astype('float64')
        Y,X=np.indices(cube.shape[1:]);R=np.hypot(X-x,Y-y)
        ap=R<=r
        bg=(R>=4)&(R<7)
        good=(d['QUALITY']==0)&np.isfinite(d['TIME'])&np.isfinite(cube[:,ap]).all(axis=1)&np.isfinite(cube[:,bg]).all(axis=1)
        t=d['TIME'][good].astype(float);dt=np.nanmedian(np.diff(t))
        im=cube[good]
        med=np.nanmedian(im,axis=0)
        usebg=bg&(med<np.median(med[bg])+3*mad(med[bg]))
        sky=np.median(im[:,usebg],axis=1)
        im-=sky[:,None,None]
        src=im[:,ap].sum(axis=1)
        xc=(im[:,ap]@X[ap])/src;yc=(im[:,ap]@Y[ap])/src
        ok=(src>0)&othermask(t,tid)
        for v in [sky,xc,yc,src]:ok&=np.abs(v-np.median(v))<6*mad(v)
        f=(src/np.median(src[ok])-1)*1e6
        print(s,round(r,2),len(ok),ok.sum(),np.round([x,y,np.median(xc),np.median(yc)],3),ap.sum(),usebg.sum(),round(np.median(src)),np.round([mad(f[ok]),mad(np.diff(f[ok]))/1.414,dt*86400],2))
        return t[ok],f[ok],dt
def examine(tid,s,ra=84.10967,dec=-24.24487,r=2.,detailed=True):
    a=json.load(open(f'predictions/{tid}.json'))
    p,tc,dur=a['period'],a['center'],a['duration_h']/24
    data={s:extract(tid,s,ra,dec,r)}
    result=measure(data,p,tc,dur,diagnose=detailed)
    print(tid,s,'depth, formal error, z, n',np.round(result,2))
    if detailed:
        z=np.array([measure(data,p,tc+i,dur) for i in np.linspace(dur*1.8,p-dur*1.8,241)])
        print('offset scores',np.round(np.nanpercentile(z[:,2],[0,16,50,84,100]),2),'scaled',round(result[2]/mad(z[:,2]),1))
    return result
if __name__=='__main__':
    for s in [109,110]:examine(32497972,s)
    for r in [1.2,1.55,2.35,2.7]:
        for s in [109,110]:examine(32497972,s,r=r,detailed=False)
