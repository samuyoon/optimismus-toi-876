from event import *
from scipy.optimize import least_squares
from scipy.interpolate import interp1d
def othermask(t,ti):
    ok=known(t,ti,sc=.95)
    return ok
def trap(t,p,tc,total,ramp=.15,exp=0.0):
    # Finite exposure integrates a linearly tapered transit.
    dx=phases(t,p,tc)
    def inst(u):return np.clip((.5*total-np.abs(u))/(total*ramp),0,1)
    if exp<=0:return inst(dx)
    return np.mean([inst(dx+exp*j) for j in np.linspace(-.45,.45,10)],axis=0)
def prepare(tid,period,t0,hr):
    t,y,s,e=get(tid,dt=1.15,edge=.16,extra=())
    k=othermask(t,tid)
    t,y,s,e=[a[k] for a in (t,y,s,e)]
    n=round((np.median(t)-t0)/period)
    x0=t0+n*period
    c0=hr/24
    dep= -np.average(y[np.abs(phases(t,period,t0))<.45*c0],weights=e[np.abs(phases(t,period,t0))<.45*c0]**-2)
    j=abs(phases(t,period,t0))<c0*2.1
    at,ay,ae=t[j],y[j],e[j]
    tspan=np.ptp(t)
    def residuals(v):
        P,center,total,depth=v
        box=trap(at,P,center,total,.105)
        return (ay+box*depth)/ae
    a=[period,x0,c0*1.1,dep]
    b=[.52*c0*period/tspan,c0*.42,.65*c0,dep*.75]
    fit=least_squares(residuals,a,bounds=(np.subtract(a,b),np.add(a,b)),loss='soft_l1',f_scale=2.,x_scale=b)
    cov=np.linalg.inv(fit.jac.T@fit.jac)
    P,tc,d,dip=fit.x
    print(tid,'start',a,'end',fit.x,'formal errors',np.sqrt(np.diag(cov)))
    out={'tic':tid,'training_sectors':list(map(int,np.unique(s))),'period':P,'center':tc,'duration_h':24*d,'depth':dip,'nominal_cov':cov.tolist(),'held_out':[110],'test':'QLP SAP flux. Mask companion predictions, quality = 0, linear local baselines outside 0.75 transit widths. Fixed time and period. Integrate trapezoid over exposures. Confirm sign and stacked depth with out-of-transit time shifts. Check QLP detrended flux independently as robustness check.'}
    Path('predictions').mkdir(exist_ok=True)
    Path('predictions',str(tid)+'.json').write_text(json.dumps(out,indent=2))
