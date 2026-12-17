"""Independent Gaia DR4 timing, G photometry and velocities, using supplied public data.
Assumes linear ephemeris for the short-period signal, without additional timing variation.
"""
import numpy as np,pandas as pd
from pathlib import Path
from astropy.time import Time
from orbit876 import summary
from scipy.optimize import brentq
from astropy.constants import M_sun,M_jup,au
root=Path('gaia/dr4')
p=pd.read_csv('checks/fit_full_32497.csv',index_col=0)['0.5']
post=summary(np.load('checks/fit_full_32497.npz')['samples'])
src=2963392606627366912
def bjd(t):
    return Time(np.asarray(t)+2455197.5,format='jd',scale='tcb').tdb.jd
def phot():
    epochs=[];rows=[];ap=pd.read_csv('checks/tri_apertures.csv')
    for tic,filename in [(32497972,'target'),(32497970,'neighbor'),(708386557,'708386557'),(708386547,'708386547')]:
        q=pd.read_csv(root/(filename+'.csv')).dropna(subset=['g_obs_time','g_flux','g_flux_error'])
        t=bjd(q.g_obs_time)
        q['tic']=tic;q['bjd_tdb']=t
        n=np.rint((t-2457000.-p.btjd)/p.period_days).astype(int)
        q['cycle']=n;q['hour']=(t-2457000.-p.btjd-p.period_days*n)*24
        dx=24*(t[None,:]-2457000.-post.btjd.values[:,None]-post.period_days.values[:,None]*n[None,:])
        q['prob_in']=np.mean(np.abs(dx)<post.duration_h.values[:,None]*.5,axis=0)
        q['nominal_in']=q.hour.abs()<p.duration_h*.5
        q['g_err_pct']=100.*q.g_flux_error/q.g_flux
        q['good']=q.g_n_obs.ge(5)&q.g_err_pct.lt(5)&q.g_flux.gt(0)
        base=q.loc[(q.prob_in<.01)&q.good,'g_flux'].median()
        q['loss_pct']=100.*(1.-q.g_flux/base)
        q['relative_error_pct']=100.*q.g_flux_error/base
        r=q[(q.prob_in>.9)&q.good]
        r0=q[(q.prob_in<.01)&q.good]
        expected=100.*ap.loc[ap.ID==tic,'tdepth'].iloc[0]
        rms=1.482602*np.median(abs(r0.loss_pct-r0.loss_pct.median()))
        # Trivial equal-weight diagnostic; no assumption that epoch errors are independent.
        rows.append(dict(tic=tic,n=len(q),nominal_in=int(q.nominal_in.sum()),useful_in=len(r),expected_TESS_percent=expected,median_G_loss_pct=r.loss_pct.median(),mean_G_loss_pct=r.loss_pct.mean(),outside_MAD_scaled_pct=rms,outside_rms_pct=r0.loss_pct.std(),outside_n=len(r0)))
        epochs.append(q[['tic','source_id','transit_id','bjd_tdb','cycle','hour','prob_in','nominal_in','good','g_n_obs','g_mag','loss_pct','relative_error_pct','g_err_pct']])
    d=pd.concat(epochs,ignore_index=True)
    d.to_csv('checks/gaia_epochs.csv',index=False)
    m=pd.DataFrame(rows)
    m.to_csv('checks/gaia_summary.csv',index=False)
    print(m.round(4).to_string(index=False))
    print(d[d.prob_in>.04][['tic','cycle','hour','prob_in','loss_pct','g_err_pct','good']].round(3).to_string(index=False))
def rv():
    q=pd.read_csv(root/'rvs.csv')
    orbital=pd.read_csv(root/'dr4binary.csv')
    z=orbital[(orbital.source_id==src)&(orbital.solution_type=='Orbital')].iloc[0]
    BJD=bjd(q.obs_time_rv)
    A=Time(2017.5,format='jyear',scale='tcb').jd+z.t_periastron
    M=(q.obs_time_rv.values+2455197.5-A)*2*np.pi/z.period
    E=M.copy();e=z.eccentricity
    for i in range(13):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    nu=2*np.arctan2((1+e)**.5*np.sin(E/2),(1-e)**.5*np.cos(E/2))
    w=np.deg2rad(z.arg_periastron)
    curve=np.cos(nu+w)+e*np.cos(w)
    phi=2*np.pi*(BJD-2457000-p.btjd)/p.period_days
    phi2=2*np.pi*(BJD-2458457.39545)/29.4829022
    q['bjd_tdb']=BJD;q['phase']=phi/(2*np.pi)%1
    out=[]
    for label,use in [('valid',q.rv_validity_flag),('no_flags',q.rv_validity_flag&(q.outlier_status==0))]:
        for case,columns in [('inner',{'2.14':np.sin(phi)}),('outer',{'717':curve}),('joint',{'2.14':np.sin(phi),'29.48':np.sin(phi2),'717':curve}),('double',{'4.29':np.sin(phi/2),'29.48':np.sin(phi2),'717':curve})]:
            X=np.stack([np.ones(len(q)),*columns.values()],axis=1)[use]
            v=q.radial_velocity.values[use];sd=q.radial_velocity_error.values[use]
            X=X/sd[:,None];y=v/sd
            C=np.linalg.inv(X.T@X);est=C@(X.T@y)
            r=y-X@est;sc=np.sqrt(r@r/(len(y)-X.shape[1]))
            for key,value,err in zip(['gamma']+list(columns),est,np.sqrt(np.diag(C))*max(1,sc)):
                out.append(dict(sample=label,model=case,term=key,rv_coefficient_kms=value,formal_scaled_error_kms=err,n=len(y),scatter_factor=sc))
    v=pd.DataFrame(out)
    v.to_csv('checks/gaia_rv.csv',index=False)
    print(v[(v.model=='joint')].round(3).to_string(index=False))
    # Exploratory dark-companion calculation for the catalogued outer signal only.
    a=z.semi_major_axis/z.parallax
    M1=.590;yr=z.period/365.25
    m=brentq(lambda m: (yr**2*(M1+m))**(1/3)*m/(M1+m)-a,0,3)
    K=2*np.pi*a*au.value/1000.*np.sin(np.deg2rad(z.inclination))/(z.period*86400*np.sqrt(1-e*e))
    d={'photocenter_au':a,'dark_limit_mass_jup':m*M_sun.value/M_jup.value,'M1_prior_solar':M1,'dark_limit_K_kms':K,'relative_semimajor_au_if_dark':(yr**2*(M1+m))**(1/3)}
    pd.DataFrame([d]).to_csv('checks/gaia_outer_conditional.csv',index=False)
    print(d)
if __name__=='__main__':phot();rv()

