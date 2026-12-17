from pathlib import Path
import sys,json,os,re,pandas as pd,numpy as np
cols='ticid tceid tce_plnt_num sectors tce_period tce_period_err tce_time0bt tce_time0bt_err tce_ror tce_dor tce_impact tce_duration tce_depth tce_num_transits tce_full_conv tce_model_snr tce_model_chisq tce_model_dof tce_robstat tce_chisq2 tce_chisqgofdof tce_chisqgof tce_prad tce_eqt tce_ntoi tce_steff tce_slogg tce_sradius tce_sdensity tce_max_sngle_ev tce_max_mult_ev tce_bin_oedp_stat tce_bin_spc_stat tce_albedo_stat tce_ptemp_stat boot_fap boot_mesthresh tce_cap_stat tce_hap_stat tce_dicco_msky tce_dicco_msky_err tce_ditco_msky tce_ditco_msky_err tcet_period tcet_duration tcet_depth tce_ws_maxmesd tce_ws_mesmad tce_steff_prov tce_sradius_prov'.split()
def ingest():
    Path('tcepq').mkdir(exist_ok=True)
    for f in Path('tce').glob('*.csv'):
        base='-'.join(f.stem.split('-')[1:3]).split('_')[0]
        out=Path(f'tcepq/{base}.pq')
        if out.exists():continue
        try:
            t=pd.read_csv(f,comment='#',usecols=lambda k:k in cols,low_memory=False)
            if 'ticid' not in t:print('missing id',f,t.shape);continue
            t['file']=base
            t['start']=int(base.split('-')[0][1:])
            t['end']=int(base.split('-')[1][1:])
            t.to_parquet(out,index=False)
        except Exception as ex:print('bad',f,ex)
def allcat():
    import pyarrow.dataset as ds
    paths=sorted(Path('tcepq').glob('*.pq'),reverse=True)
    x=ds.dataset([str(p) for p in paths],format="parquet").to_table().to_pandas()
    return x
