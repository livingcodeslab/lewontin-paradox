#!/usr/bin/env python3
"""Absolute direction contrasts for the exploratory parental phase run."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('summary', type=Path)
p.add_argument('out', type=Path)
a=p.parse_args()
d=pd.read_csv(a.summary,sep='\t')
z=d[(d.model=='human_2comp')&(d.focal=='all')&(d.direction!='pooled')]
rows=[]
for pair,g in z.groupby('pair'):
    if len(g)<2: continue
    row={'pair':pair,'directions':len(g)}
    for c in ['kept','any_ws','both_sides','tie_given_multi',
              'all_same_given_multi','pair_sign_product','concordant_ws_ends']:
        row[c+'_abs_direction_difference']=abs(g[c].iloc[0]-g[c].iloc[1])
    rows.append(row)
out=pd.DataFrame(rows)
a.out.parent.mkdir(parents=True,exist_ok=True)
out.to_csv(a.out,sep='\t',index=False)
print(out.describe().to_string())
