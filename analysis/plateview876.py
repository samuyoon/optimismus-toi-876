"""Sample two registered public astronomical observations on one tangent grid.
Produces numerical grid, per-frame alignment check and source markers for the brief.
"""
from plates876 import *
def make():
    g=pd.read_csv(path/'field.csv')
    old=1953.8615427
    new=Time('2021-10-31T08:43:41.870').jyear
    ta=g[g.source_id==ticstar].iloc[0]
    nb=g[g.source_id==2963392610925224832].iloc[0]
    def star(star,year):
        return np.array([star.ra+(year-2016)*star.pmra/3.6e6/np.cos(np.deg2rad(star.dec)),star.dec+(year-2016)*star.pmdec/3.6e6])
    obj=np.array([star(ta,old),star(ta,new),star(nb,new)])
    center=obj[1]
    scale=np.array([np.cos(np.deg2rad(center[1]))*3600.,3600.])
    points=(obj-center)*scale
    X=np.linspace(30.,-30.,601);Y=np.linspace(24.,-24.,481)
    x,y=np.meshgrid(X,Y)
    RA=center[0]+x/scale[0];DEC=center[1]+y/scale[1]
    rows=[]
    result=dict(east_arcsec=X,north_arcsec=Y,marks=points)
    for j,name in enumerate(['poss1_red','ctio']):
        a,h=fits.getdata(path/(name+'.fits'),header=True)
        w=WCS(h,naxis=2)
        year=[old,new][j]
        project,valid,nn,n,rms,beta=astrometry(a,w,g,year)
        # Calibrate a linear mapping to the plate after applying its native WCS.
        u,v=w.world_to_pixel_values(RA,DEC)
        px=project(np.column_stack([u.ravel(),v.ravel()]))
        data=map_coordinates(a.astype(float),[px[:,1],px[:,0]],order=1).reshape(x.shape)
        pred=project(np.column_stack(w.world_to_pixel_values(*obj[j])))
        ps=pred[0];obs=centroid(a,ps)
        size=1./dist(np.column_stack(w.world_to_pixel_values(*(obj[j]+np.array([1./scale[0],0.]))))[0]-np.column_stack(w.world_to_pixel_values(*obj[j]))[0])
        yc,xc=np.indices(a.shape)
        sky=a[(np.abs(yc-ps[1])<105)&(np.abs(xc-ps[0])<105)&(np.hypot(yc-ps[1],xc-ps[0])>23./size)]
        base=np.median(sky);sig=mad(sky)
        rows.append(dict(frame=name,epoch=year,n_ref=n,rms_arcsec=rms*size,target_resid_arcsec=dist(obs-ps)*size,level=base,scatter=sig,flux_max=data.max(),pixel_arcsec=size))
        result[name]=data.astype(np.float32)
    print('markers, east, north',points)
    v=pd.DataFrame(rows)
    print(v.round(4).to_string(index=False))
    v.to_csv('checks/field_registration.csv',index=False)
    np.savez_compressed('checks/field_registration.npz',**result)
if __name__=='__main__':make()
