import numpy as np,pandas as pd
from pathlib import Path
def rows():
 for d in sorted(Path('checks').glob('tri_*_*00000')):
    if d.name.endswith('_150000'):continue
    for f in d.glob('*.csv'):
        t=pd.read_csv(f)
        p=t.prob.to_numpy()
        assert len(p)>=15 and abs(p.sum()-1)<1e-6
        assert t.scenario.iloc[[0,3,9]].tolist()==['TP','PTP','DTP']
        _,case,data,bins,N=d.name.split('_')
        yield dict(case=case,sample=data,bin_minutes=int(bins),draws=int(N),seed=int(f.stem),FPP=1-p[[0,3,9]].sum(),NFPP=p[15:].sum(),STP=p[6],TP=p[0])
if __name__=='__main__':
 a=pd.DataFrame(list(rows())).sort_values(['case','seed'])
 a.to_csv('checks/false_positive_runs.csv',index=False)
 b=a.groupby(['case','sample','bin_minutes','draws']).agg(n=('FPP','size'),mean=('FPP','mean'),sd=('FPP','std'),nfpp=('NFPP','mean'),stp=('STP','mean'))
 b.to_csv('checks/false_positive.csv')
 print(b.round(6).to_string())
