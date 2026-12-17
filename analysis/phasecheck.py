from window876 import *
from concurrent.futures import ProcessPoolExecutor
def sample(i):
    z=t0+p0*i
    a=combine(tref=z,controls=True)
    if not len(a):return
    return [i,*stat(a)]
def run():
 phi=np.linspace(d0*1.75/p0,1.-d0*1.75/p0,241)
 with ProcessPoolExecutor(3) as pool:arr=list(pool.map(sample,phi,chunksize=21))
 u=pd.DataFrame([a for a in arr if a is not None],columns="phase count depth se nominal factor scaled".split())
 u.to_csv('checks/offphase.csv',index=False)
 print(u[['depth','nominal','scaled']].describe().round(2))
 print('mad, nominal, scaled',mad(u.nominal.values),mad(u.scaled.values),'std depth',u.depth.std())
 a=combine()
 q=stat(a)
 print('depth to scatter',q[1]/u.depth.std())
 for i in range(2,7):
    vals=[stat(combine(tref=t0+p0*n/i,controls=True)) for n in range(1,i)]
    print(i, np.round([v[1] for v in vals],2),np.round([v[-1] for v in vals],2))
if __name__=='__main__':run()
