from tcecat import allcat
from pathlib import Path
import pandas as pd,numpy as np,glob
def collect():
    data=[]
    def add(name,t,id,p,e):
        v=pd.DataFrame(dict(id=t[id].astype(str),p=pd.to_numeric(t[p],errors='coerce'),e=pd.to_numeric(t[e],errors='coerce')))
        v['catalog']=name
        data.append(v)
    add('RAVEN stage 1',pd.read_csv('literature/19661443_nsfp09_table.csv'),'ticid','bls_per','bls_t0')
    y=allcat()
    y['label']=y.file+' '+y.tceid
    add('SPOC TCE',y,'label','tce_period','tce_time0bt')
    for nm,file,id,p,e in [
        ('ExoFOP TOI','toi.csv','TIC ID','Period (days)','Epoch (BJD)'),
        ('ExoFOP cTOI','ctoi.csv','TIC ID','Period (days)','Transit Epoch (BJD)'),
        ('Archive confirmed','planets.csv','pl_name','pl_orbper','pl_tranmid'),
        ('TESS EB','eb.csv','tic__tess_id','period','bjd0'),
        ('exoplanet.eu','eu.csv','name','orbital_period','tzero_tr'),
        ('Eumemic','eumemic_aug.csv','TIC','period_d','T0_BJD_TDB'),
        ('Tschudi',glob.glob('literature/md*12-09*cleaned*')[0],'tic_id','period_days','t0_btjd')]:
        add(nm,pd.read_csv(file,low_memory=False),id,p,e)
    extra=pd.concat([pd.read_csv(f) for f in sorted(glob.glob('literature/24680207_*.csv'))],ignore_index=True)
    add('Zenodo 24680207',extra,'tic','period','t0')
    return pd.concat(data,ignore_index=True)
if __name__=='__main__':
    collect().to_parquet('survey/catalog_times.parquet',compression='zstd',index=False)
