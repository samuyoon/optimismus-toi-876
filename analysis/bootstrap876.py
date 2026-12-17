from source876 import *
from time import time as timenow
def stacked(data,q,n=8000):
    t=timenow();grid=np.arange(-26.,26.001,1.)
    l,b=np.meshgrid(grid,grid)
    pts=np.column_stack([l.ravel(),b.ravel()])
    values=np.array([metric(data,pt) for pt in pts])
    v=values[:,:,0].copy();w=values[:,:,1].copy()
    boot=np.random.default_rng(12162026)
    groups=np.concatenate([[z['sector']]*len(ev) for z,_,_,ev in data])
    print('eval',round(timenow()-t,1),'s')
    k=len(groups)
    sel=np.array([np.ones(k)]+[1.*(groups!=j) for j in np.unique(groups)])
    boots=boot.multinomial(k,np.full(k,1/k),size=n)
    bysector=boot.multinomial(len(data),np.full(len(data),1/len(data)),size=n)[:,np.searchsorted(np.unique(groups),groups)]
    I=np.vstack([sel,boots,bysector])
    def calc(A):return (A@v.T)/np.sqrt((A@w.T).clip(1e-18))
    def pos(A):
        z=calc(A);pk=np.nanargmax(z,axis=1);ii,jj=np.divmod(pk,len(grid))
        pts0=pts[pk].copy()
        valid=(ii>0)&(jj>0)&(ii<len(grid)-1)&(jj<len(grid)-1)
        for i,delta in enumerate([1,len(grid)]):
            a,b,c=[z[np.flatnonzero(valid),pk[valid]+j] for j in [-delta,0,delta]]
            pts0[valid,i]+=np.clip(.5*(a-c)/np.minimum(-1e-8,a+c-2*b),-.5,.5)
        return pts0
    positions=np.vstack([pos(I[j:j+250]) for j in range(0,len(I),250)])
    peak=positions[0]
    for mode,arr in [('events',positions[len(sel):len(sel)+n]),('sectors',positions[-n:])]:
        print(mode,'med',np.median(arr,axis=0).round(2),'sd',arr.std(axis=0).round(2),'p68,95,99',np.percentile(np.linalg.norm(arr-peak,axis=1),[68.27,95,99]).round(2),'PcloserNear',round(np.mean(np.linalg.norm(arr,axis=1)>np.linalg.norm(arr-np.array([13.5,-4.7]),axis=1)),4))
    print('best',peak.round(2),'drop sector offsets',np.round(positions[1:len(sel)],1).tolist())
    neighbor=np.stack([metric(data,by=i) for i in (0,24,37)])
    nscore=(I@neighbor[:,:,0].T)/np.sqrt((I@neighbor[:,:,1].T).clip(1e-20))
    print('on-near Z difference',np.round(np.percentile(nscore[len(sel):len(sel)+n,0]-nscore[len(sel):len(sel)+n,1],[.5,2.5,50,97.5]),3))
    np.savez('checks/'+q+'.npz',grid=grid,score=calc(sel[:1]).reshape(l.shape),peak=peak,scores=nscore,boot=positions[len(sel):len(sel)+n],sectorboot=positions[-n:],drop=positions[1:len(sel)],groups=groups)
def main():
    tid=32497972
    g=pd.read_csv(f'gaia/{tid}.csv')
    a=json.load(open(f'predictions/{tid}.json'))
    p,tc,d=a['period'],a['center'],a['duration_h']/24
    sec={s:loadsec(tid,s,g) for s in a['training_sectors']}
    Path("checks").mkdir(exist_ok=True)
    for motion in [True,False]:
        events=[e for z in sec.values() for e in diff(z,p,tc,d,[(29.4829022,1457.39545,.15)],motion)]
        data=assemble(sec,events)
        k=metric(data)
        f=pd.DataFrame([{i:e[i] for i in ['s','n','tc','src','ns']} for e in events])
        f['dep']=k[:,0]/k[:,1];f['err']=k[:,1]**-.5; f['z']=k[:,0]*f.err
        print('motion',motion,len(f),'odds',score(k[f.n%2==1]).round(2),'evens',score(k[f.n%2==0]).round(2),'pos',(f.z>0).sum())
        key='motion' if motion else 'plain'
        f.to_csv('checks/'+key+'.csv',index=False)
        stacked(data,key)
if __name__=='__main__':main()
