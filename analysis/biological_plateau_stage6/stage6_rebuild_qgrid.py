#!/usr/bin/env python3
"""Recompute full generalized model values at all committed compact q coordinates."""
from __future__ import annotations
import os, sys, time, json
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import compute_q_grid as cq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')

def main():
    t0=time.time()
    comp=pd.read_csv(os.path.join(HERE,'stage6_q_grid_compact.tsv.gz'),sep='\t',usecols=['combo_idx','scenario','q','log10Nc'])
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t'); xvals=sorted(s2.log10Nc.unique().tolist())
    qmap={}
    for r in comp[['combo_idx','scenario','q']].drop_duplicates().itertuples(index=False):
        qmap.setdefault((int(r.combo_idx),str(r.scenario)),[]).append(float(r.q))
    cases={}
    for (ci,sc),d in s2.groupby(['combo_idx','scenario']):
        r=d.iloc[0]; cases[(int(ci),str(sc))]=r
    tasks=[]
    for (ci,sc),qs in qmap.items():
        r=cases[(ci,sc)]
        for q in sorted(qs):
            tasks.append((0,ci,sc,str(r.kind),float(r.delta),float(r['mu']),float(r.U),float(r.g),float(r.factor),float(r.lambda_rate),float(r.lambda_unc_rel),float(r.root_quad_err),float(q),xvals))
    print('rebuild tasks',len(tasks),flush=True)
    rows=[]
    with Pool(int(os.environ.get('S6_NPROC','180'))) as pool:
        for i,part in enumerate(pool.imap_unordered(cq.work,tasks,chunksize=1)):
            rows.extend(part)
            if (i+1)%200==0: print('done',i+1,'/',len(tasks),round(time.time()-t0,1),flush=True)
    df=pd.DataFrame(rows).sort_values(['combo_idx','scenario','q','log10Nc']).reset_index(drop=True)
    keys=df[['combo_idx','scenario']].drop_duplicates().reset_index(drop=True); mp={tuple(r):i for i,r in enumerate(keys.itertuples(index=False,name=None))}
    df['case_id']=[mp[(int(ci),str(sc))] for ci,sc in zip(df.combo_idx,df.scenario)]
    df.to_csv(os.path.join(HERE,'stage6_q_grid.tsv'),sep='\t',index=False,float_format='%.15g')
    from stage6_make_compact import COLS
    df[COLS].to_csv(os.path.join(HERE,'stage6_q_grid_compact.tsv.gz'),sep='\t',index=False,float_format='%.15g',compression='gzip')
    print(json.dumps({'rows':len(df),'tasks':len(tasks),'seconds':round(time.time()-t0,1)}))

if __name__=='__main__': main()
