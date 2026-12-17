"""Rebuild small analysis tables from the public target measurements.
No network. Use only a fresh extraction of the analysis bundle before regenerating outputs.
"""
from window876 import *
from orbit876 import summary,model
from astropy.coordinates import SkyCoord
from pathlib import Path
def results():
    a=combine()
    samples={
        'all':a,
        'even':a[a.cycle%2==0],'odd':a[a.cycle%2==1],
        'earlier_5_to_33':a[a.sector<=33],'later_98_to_110':a[a.sector>=98],
        'exclude_110':a[a.sector<110], 'exclude_108':a[a.sector!=108]}
    for s,b in a.groupby('sector'):samples[f'S{s}']=b
    for key,kw in [('secondary',dict(tref=t0+.5*p0)),('standard_mask_only',dict(cut=False)),('quadratic',dict(degree=2)),('longer',dict(dtmult=3.6)),('shorter',dict(dtmult=2.)),('PDCSAP_in_5_to_109',dict(col='PDCSAP_FLUX')),('exact15over7',dict(p=15/7,tref=t0+(np.median(a.cycle))*(p0-15/7)))]:samples[key]=combine(**kw)
    for s in sectors:samples['drop_'+str(s)]=a[a.sector!=s]
    rows=[[k,*stat(q),int(sum(q.depth>0)),stat(q)[2]*max(1.,stat(q)[4])] for k,q in samples.items()]
    q=pd.DataFrame(rows,columns='subset count depth_ppm formal_error_ppm formal_score rms_ratio score_after_scaling n_positive scaled_error_ppm'.split())
    q.to_csv('checks/subsets.csv',index=False)
    print(q[['subset','count','depth_ppm','formal_error_ppm','scaled_error_ppm']].head(7).round(2))
    data={}
    rows=[]
    for s in (110,109):
        t,f,dt=extract(tid,s,84.10967,-24.24487)
        corr=correct(s,t)
        data[s]=t,f,dt
        pd.DataFrame(dict(sector=s,btjd_cutout=t,btjd_target_approx=corr,flux_ppm=f,cadence_days=dt)).to_csv(f'checks/ffi_{s}.csv',index=False)
        row=measure({s:data[s]},p0,t0,d0)
        rows.append(['TESSCut',s,2,*row])
        for r in [1.2,1.55,2.35,2.7]:
            alt=measure({s:extract(tid,s,84.10967,-24.24487,r)},p0,t0,d0)
            rows.append(['TESSCut',s,r,*alt])
    if Path('qlp/32497972').exists():
        for c in ['SAP_FLUX','KSPSAP_FLUX']:
            d=preparedata(tid,[5,6,32,33,98],c)
            for key in list(d)+['combined']:
                rows.append(['QLP_'+c,key,np.nan,*measure(d if key=='combined' else {key:d[key]},p0,t0,d0)])
    v=pd.DataFrame(rows,columns='source sector aperture_px depth_ppm formal_error_ppm score n'.split())
    v.to_csv('checks/extractions.csv',index=False)
    print(v.iloc[[0,-7,-1]].round(2))
    t,f,dt=data[110]
    z=pd.DataFrame([[ph,*measure({110:data[110]},p0,t0+ph*p0,d0)] for ph in np.linspace(d0*1.8/p0,1.-d0*1.8/p0,241)],columns='phase depth_ppm formal_error_ppm score n'.split())
    z.to_csv('checks/holdout_controls.csv',index=False)
    samp=np.load('checks/fit_full_32497.npz')['samples']
    params=summary(samp).median()
    p=params.period_days;tc=params.btjd
    r=pd.read_csv('checks/photometry.csv')
    x=(r.btjd.to_numpy()-tc-p*r.cycle.to_numpy())*1440.
    w=(1.18*r.noise_ppm.to_numpy())**-2
    y=r.flux_ppm.to_numpy()
    edges=(np.arange(-18,20)-.5)*10.
    def hist(z):return np.histogram(x,bins=edges,weights=z)[0]
    weight=hist(w)
    tab=pd.DataFrame(dict(minutes=hist(w*x)/weight,flux_ppm=hist(w*y)/weight,error_ppm=weight**-.5,count=hist(np.ones(len(w)))))
    tab.to_csv('checks/fold_10min.csv',index=False)
    med=np.median(samp,axis=0)
    time=np.linspace(-185,185,1481)
    pd.DataFrame(dict(minutes=time,model_ppm_120s=model(med,time*60.),model_ppm_200s=model(med,time*60.,200))).to_csv('checks/model_profile.csv',index=False)
    g=pd.read_csv('gaia/32497972.csv')
    for year in (2016.,2026.96):
        dt=year-2016.
        x=3600.*(g.ra.values-g.ra.iloc[0])*np.cos(np.deg2rad(g.dec.iloc[0]))+dt*(g.pmra.fillna(0).values-g.pmra.iloc[0])/1000.
        y=3600.*(g.dec.values-g.dec.iloc[0])+dt*(g.pmdec.fillna(0).values-g.pmdec.iloc[0])/1000.
        g[f'east_{int(year)}']=x;g[f'north_{int(year)}']=y;g[f'sep_{int(year)}']=np.hypot(x,y)
    g.sort_values('sep_2026').to_csv('checks/sky_field.csv',index=False)
    print(g.sort_values('sep_2026')[['source_id','sep_2026','east_2026','north_2026','phot_g_mean_mag']].head(3))
if __name__=='__main__':results()
