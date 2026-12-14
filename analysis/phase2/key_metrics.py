#!/usr/bin/env python3
"""Key directional-exposure summaries for the manuscript and figures."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('run_dir', type=Path)
p.add_argument('--out', type=Path)
a=p.parse_args()
e=pd.read_csv(a.run_dir/'phase2_entries.tsv',sep='\t')
dens=pd.read_csv('results/vgp500/v1/swdef_audit/tract_opportunity.tsv',sep='\t')
e=e.merge(dens[['species','pi_ch_core']],on='species',how='left')
rows=[]
for model in ('human_2comp','short_only','long_shift','mean_only'):
    sub=e[e.model==model]
    for cat in (0,1,2):
        for _,r in sub[sub.cat==cat].iterrows():
            rows.append(dict(kind='entry',cat=cat,model=model,species=r.species,
                n_sites=r.n_sites,n_complete=r.n_complete,
                complete_frac=r.complete_frac,sign_meanAbs=r.sign_meanAbs,
                sign_B2=r.sign_meanB2,null_sign_B2=r.null_sign_meanB2,
                sat_meanAbs=r.sat_meanAbs,
                lin_meanAbs=r.lin_meanAbs,lin_B2=r.lin_meanB2,
                null_lin_B2=r.null_lin_meanB2,
                ws_sign_opposed=r.get('ws_sign_opposes_single'),
                ws_linear_opposed=r.get('ws_linear_opposes_single'),
                null_ws_linear_opposed=r.get('null_ws_linear_opposes_single'),
                pi_ch_core=r.pi_ch_core))
    gc=sub[sub.cat.isin([0,1])]
    for sp,g in gc.groupby('species'):
        ns=g.n_complete.sum(); nl=g.lin_all_n.sum()
        rows.append(dict(kind='gc_combined',cat='GC-conserving',model=model,
            species=sp,n_sites=g.n_sites.sum(),n_complete=ns,
            complete_frac=ns/g.n_sites.sum(),
            sign_meanAbs=g.sign_sumAbs.sum()/ns,
            sign_B2=g.sign_sumB2.sum()/ns,
            null_sign_B2=g.null_sign_sumB2.sum()/ns,
            sat_meanAbs=g.sat_sumAbs.sum()/ns,
            lin_meanAbs=g.lin_all_sumAbs.sum()/nl,
            lin_B2=g.lin_all_sumB2.sum()/nl,
            null_lin_B2=g.null_lin_all_sumB2.sum()/nl,
            pi_ch_core=g.pi_ch_core.iloc[0]))
out=pd.DataFrame(rows)
if a.out: out.to_csv(a.out,sep='\t',index=False)
for cat in ['GC-conserving',0,1,2]:
    z=out[(out.kind==('gc_combined' if cat=='GC-conserving' else 'entry')) &
          (out.cat==cat) & (out.model=='human_2comp')]
    if not len(z): continue
    print('\nCATEGORY',cat,'n',len(z))
    for col in ['sign_meanAbs','sign_B2','null_sign_B2','sat_meanAbs',
                'lin_meanAbs','lin_B2','null_lin_B2','ws_sign_opposed',
                'ws_linear_opposed','null_ws_linear_opposed']:
        if col in z and z[col].notna().any():
            print(col, 'median',z[col].median(),'mean',z[col].mean(),
                  'range',z[col].min(),z[col].max())
    if len(z)>2:
        for col in ['sign_B2','null_sign_B2','lin_B2','null_lin_B2',
                    'ws_sign_opposed','ws_linear_opposed']:
            if col in z:
                print('rho(pi_ch)',col,spearmanr(z.pi_ch_core,z[col]).statistic)
