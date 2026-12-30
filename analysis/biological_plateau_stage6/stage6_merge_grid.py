#!/usr/bin/env python3
"""Merge coarse q grid with fine active-case q refinement grid."""
from __future__ import annotations
import os, sys, json, time
import pandas as pd
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__));
HERE = os.path.dirname(os.path.abspath(__file__))

def main():
    coarse_p = os.path.join(HERE, 'stage6_q_grid.tsv')
    fine_p = os.path.join(HERE, 'stage6_q_grid_fine_active.tsv')
    if not os.path.exists(fine_p):
        print('no fine grid; nothing to merge')
        return
    coarse = pd.read_csv(coarse_p, sep='\t')
    fine = pd.read_csv(fine_p, sep='\t')
    if 'case_id' in fine: fine = fine.drop(columns=['case_id'])
    if 'case_id' in coarse: coarse = coarse.drop(columns=['case_id'])
    comb = pd.concat([coarse, fine], ignore_index=True)
    comb = comb.drop_duplicates(subset=['combo_idx', 'scenario', 'q', 'log10Nc'], keep='first')
    comb = comb.sort_values(['combo_idx', 'scenario', 'q', 'log10Nc']).reset_index(drop=True)
    # reassign stable case_id matching sorted (combo,scenario) enumeration
    keys = comb[['combo_idx', 'scenario']].drop_duplicates().reset_index(drop=True)
    maps = {tuple(r): i for i, r in enumerate(keys.itertuples(index=False, name=None))}
    comb['case_id'] = [maps[(int(ci), str(sc))] for ci, sc in zip(comb.combo_idx, comb.scenario)]
    comb.to_csv(coarse_p, sep='\t', index=False, float_format='%.15g')
    print(json.dumps({'coarse_rows': len(coarse), 'fine_rows': len(fine), 'merged_rows': len(comb)}))

if __name__ == '__main__':
    main()
