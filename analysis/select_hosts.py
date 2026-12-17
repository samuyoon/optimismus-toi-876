"""Rebuild the descriptive comparison from the host and inverse grids.
The criteria and reference thresholds are retrospective and are not a false-alarm estimate.
"""
import numpy as np,pandas as pd
def main():
    ctrl=pd.read_csv('checks/paired_inversions.csv')
    ref=ctrl[(ctrl.tic==32497972)&(ctrl.kind=='safe')].iloc[0]
    prior=pd.read_csv('survey/host_periods.csv')
    selected=ctrl[(ctrl.peak>=ref.peak-1.e-9)&(ctrl.pass_initial)&(ctrl.local_sap>=ref.local_sap-1.e-5)&(ctrl.local_pdc>=ref.local_pdc-1.e-5)].copy()
    def matches(r):
        v=prior[prior.tic==r.tic]
        a=np.maximum(r.p/v.period_days,v.period_days/r.p)
        ok=v[(np.abs(a-np.rint(a))<.006*a)&(a<9.25)]
        return ' / '.join(f'{z.origin} ({z.period_days:.7f} d)' for z in ok.itertuples())
    selected['previous_match']=[matches(u) for u in selected.itertuples()]
    cols=['tic','kind','previous_match']
    archived=pd.read_csv('survey/strongest_with_matches.csv',keep_default_na=False)
    key=lambda z:z[cols].sort_values(by=['tic','kind']).reset_index(drop=True)
    pd.testing.assert_frame_equal(key(selected),key(archived))
    for kind,t in selected.groupby('kind'):
        print(kind,'total',len(t),'unmatched',t.loc[t.previous_match=='','tic'].tolist())
if __name__=='__main__':main()
