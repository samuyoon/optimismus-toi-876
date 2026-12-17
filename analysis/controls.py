from seek import *
from concurrent.futures import ProcessPoolExecutor,as_completed
tid=32497972
rad=.603739
@lru_cache
def init():
    b=binning(get(tid,edge=.185,dt=rad*1.55),minutes=10)
    fq=pgrid(b[0],factor(rad),.42,30,2.85)
    return b,fq
def run(j):
    b,fq=init()
    t,y,s,w=b
    rng=np.random.default_rng(2026121600+j)
    if j==-1:kind='observed'
    elif j==-2:
        kind='inverted';y=-y
    else:
        kind='sector_shift' if j%2==0 else 'block_permute'
        yy=y.copy();ww=w.copy()
        for sector in np.unique(s):
            k=np.where(s==sector)[0]
            if kind=='sector_shift':ordr=np.roll(k,int(rng.integers(1,len(k))))
            else:
                size=72 # twelve hours
                origin=int(rng.integers(0,size))
                chunks=np.split(k,np.arange(origin,len(k),size))
                ordr=np.concatenate([chunks[h] for h in rng.permutation(len(chunks))])
            yy[k]=y[ordr]
            ww[k]=w[ordr]
        y,w=yy,ww
    start=time.time()
    fq,r=search((t,y,s,w),factor(rad),freq=fq)
    i=np.argmax(r[:,0])
    if j in (-1,-2):np.savez('checks/grid_'+kind+'.npz',freq=fq,score=r[:,0],depth=r[:,3])
    p=1./fq[i];tc=t[0]+p*(r[i,1]%1);dur=p*r[i,2]
    q=stats((t,y,s,w),(p,tc,dur))
    return [j,kind,float(r[i,0]),p,tc,dur*24,q['ne'],q['nsec'],q['jack'],q['js'],len(fq),time.time()-start]
if __name__=='__main__':
    path=Path('checks/nulls.csv')
    done=pd.read_csv(path).to_dict(orient='records') if path.exists() else []
    ids=set(x['id'] for x in done)
    runs=[j for j in [-1,-2]+list(range(int(sys.argv[1]))) if j not in ids]
    print(len(runs))
    with ProcessPoolExecutor(int(sys.argv[2])) as pool:
        for f in as_completed([pool.submit(run,j) for j in runs]):
            result=f.result()
            d=dict(zip('id kind peak period epoch duration_hr events sectors jack_event jack_sector n_periods seconds'.split(),result))
            done.append(d)
            tab=pd.DataFrame(done)
            if len(done)%6==0 or d['id']<0 or len(done)==len(ids)+len(runs):
                tab.sort_values('id').to_csv(path,index=False)
                print(len(done),result[:4],round(result[-1],1),tab.groupby('kind').peak.max().round(3).to_dict())
