"""Two fixed-position fit to missing light, in units of total flux of the primary in ppm.
A neighboring dip has a free amplitude with either sign. Errors are conditional on template.
Off-phase injections operate on the per-pixel depth measurements, not on the detector.
"""
from source876 import *
tid=32497972
g=pd.read_csv('gaia/32497972.csv')
a=json.load(open('predictions/32497972.json'))
p,tc,d=a['period'],a['center'],a['duration_h']/24
def matrices(data,emp=True):
    allN=[];allM=[];sect=[]
    for z,y,w,ev in data:
        shapes=np.array([z['model'](*z['position'][i],emp=emp) for i in [0,24]]).T
        A=shapes[None,:,:]-np.einsum('bp,pi->bi',w,shapes)[:,None,:]/w.sum(axis=1)[:,None,None]
        M=np.einsum('bpi,bpj,bp->bij',A,A,w)
        N=np.einsum('bpi,bp,bp->bi',A,y,w)
        allM.append(M);allN.append(N)
        sect.extend([z['sector']]*len(ev))
    return np.vstack(allM),np.vstack(allN),np.array(sect)
def calc(M,N):
    C=np.linalg.inv(M)
    a=np.einsum('...ij,...j->...i',C,N)
    sd=np.sqrt(np.diagonal(C,axis1=-2,axis2=-1))
    alone=N/np.sqrt(np.diagonal(M,axis1=-2,axis2=-1))
    return np.concatenate([a,sd,a/sd,alone],axis=-1)
def run():
    fields='target_ppm neighbor_ppm target_se neighbor_se target_conditional_z neighbor_conditional_z target_only_z neighbor_only_z'.split()
    sec={s:loadsec(tid,s,g) for s in a['training_sectors']}
    rng=np.random.default_rng(6570417)
    rows=[]
    for motion in [True,False]:
        ev=[e for z in sec.values() for e in diff(z,p,tc,d,[(29.4829022,1457.39545,.15)],motion)]
        data=assemble(sec,ev)
        for emp in [True,False]:
            M,N,S=matrices(data,emp)
            z=calc(M.sum(axis=0),N.sum(axis=0))
            print('motion',motion,'empirical',emp,'events',len(ev),'result',z.round(2))
            ix=np.unique(S)
            for by in ['events','sectors']:
                if by=='events':w=rng.multinomial(len(ev),np.full(len(ev),1./len(ev)),size=8000)
                else:w=rng.multinomial(len(ix),np.full(len(ix),1./len(ix)),size=8000)[:,np.searchsorted(ix,S)]
                boots=calc((w@M.reshape(len(ev),4)).reshape(-1,2,2),w@N)
                q=np.percentile(boots[:,:2],[2.5,50,97.5],axis=0)
                print('95%',by,q.T.round(1).tolist())
                rows.append([motion,emp,by,len(ev),*z,*q[:,0],*q[:,1]])
            if motion and emp:
                np.savez_compressed('checks/two_source_events.npz',M=M,N=N,sectors=S)
    pd.DataFrame(rows,columns=['motion','empirical','resampling','windows',*fields,'target_p025','target_p50','target_p975','neighbor_p025','neighbor_p50','neighbor_p975']).to_csv('checks/two_source.csv',index=False)
    # Test 88 offset phases, spaced closer than a duration. Controls are correlated.
    # Camera-level systematic effects and PRF mismatch are not simulated.
    tests=[]
    for i in range(7,95):
        phase=i/101.
        ev=[e for z in sec.values() for e in diff(z,p,tc+phase*p,d,[(29.4829022,1457.39545,.15),(p,tc,d*.85)],True)]
        if len(ev)<40:continue
        data=assemble(sec,ev)
        for loc,off in [('blank',None),('target',0),('neighbor',24)]:
            new=[]
            for z,y,w,evz in data:
                add=0 if off is None else z['model'](*z['position'][off],emp=False)*400.
                new.append((z,y+add,w,evz))
            M,N,S=matrices(new,True)
            fitted=calc(M.sum(axis=0),N.sum(axis=0))
            tests.append([phase,loc,len(ev),*fitted])
    q=pd.DataFrame(tests,columns=['phase','injection','windows',*fields])
    q.to_csv('checks/two_source_controls.csv',index=False)
    print(q.groupby('injection')[fields[:2]].agg(['size','mean','median','std']).round(1).to_string())
    print(q.groupby('injection').target_conditional_z.agg(['min','median','max']).round(2))
if __name__=='__main__':run()

