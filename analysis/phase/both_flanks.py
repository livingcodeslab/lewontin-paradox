#!/usr/bin/env python3
"""Reproduce the core union, then estimate coverage of both flanks from the same bins.
Run from the repository root. Inputs are unchanged. Needs NumPy and pandas.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, default=Path('results/vgp500/v1'))
    ap.add_argument('--out', type=Path, default=Path('phase-pilot-results'))
    args=ap.parse_args()
    p=args.root
    f=p/'swdef_audit'
    out=args.out
    out.mkdir(exist_ok=True, parents=True)
    raw=pd.read_csv(p/'tract_opportunity.tsv.gz',sep='\t',names=['pair','direction','kind','left','right','n'])
    h=raw.loc[raw.kind.eq('core_tract')].copy()
    sizes=raw[raw.kind.eq('core_con_sites')].set_index(['pair','direction']).left
    counts=h.groupby(['pair','direction']).n.sum()
    assert counts.sort_index().equals(sizes[sizes.gt(0)].astype(counts.dtype).sort_index())
    lookup=pd.read_table(f/'tract_opportunity_by_pair.tsv').set_index('pair')
    ref=pd.read_table(f/'tract_opportunity.tsv').set_index('species')
    h['species']=h.pair.map(lookup.species)
    assert h.species.notna().all()
    for k in ['left','right']:
        assert h[k].between(1,25).all()
    ij=h.left.to_numpy(int)*26 + h.right.to_numpy(int)
    # Cell-level calculation follows tract_opportunity.R, using the same log bin midpoints.
    by=h.groupby('species')
    res=ref[['clade','flag','has_census','core_n','pi_ch_core']].loc[by.n.sum().index].copy()
    assert res.core_n.eq(by.n.sum()).all()
    screened=(res.has_census.astype(str).str.lower()=='true') & (res.flag==0)
    ia,ib=np.divmod(np.arange(26*26),26)
    rows=[]
    models={'human_2comp':([.99475,.00525],[16.9,724.7]),'short_only':([1],[16.9]),
            'long_shift':([.98,.02],[16.9,724.7]),'mean_only':([1],[20.6])}
    for name,(freq,means) in models.items():
        w=np.multiply(freq,means)
        w=w/w.sum()
        lq=np.log1p(-1/np.array(means))
        def K(d):return np.exp(d[:,None]*lq)@w
        def mean_col(cell):
            return (h.n*cell[ij]).groupby(h.species).sum()/res.core_n
        def dist(i,midpoint=True):
            if midpoint:return np.where(i==25,np.inf,10**((i-.5)/4))
            return np.where(i==25,np.inf,np.ceil(10**((i-1.)/4)))
        a,b=dist(ia),dist(ib)
        both=K(a+b)
        union=K(a)+K(b)-both
        u=mean_col(union)
        t=mean_col(both)
        np.testing.assert_allclose(u,ref.loc[res.index,'core_'+name],rtol=1e-10,atol=2e-13)
        assert (t>=0).all() and (t<=u+1e-12).all()
        # X,Y independent Exp(rho) nearest-neighbor distances, as in the paper.
        rho=res.pi_ch_core.to_numpy(float)[:,None]
        z=rho/(rho-lq)
        null_b=(z*z)@w
        null_u=(2*z-z*z)@w
        if name=='human_2comp':
            np.testing.assert_allclose(null_u,ref.loc[res.index,'core_random_human_2comp'],atol=1e-12)
        tab=res.copy()
        tab['any_ws']=u
        tab['both_sides']=t
        tab['both_given_any']=t/u
        tab['ref_any']=null_u
        tab['ref_both']=null_b
        tab['ref_both_given_any']=null_b/null_u
        # Bound the effect of binning. No upper edge in the last finite bin.
        def upper(i):return np.where(i>=24,np.inf,np.ceil(10**(i/4))-1)
        tab['both_bin_low']=mean_col(K(upper(ia)+upper(ib)))
        tab['both_bin_high']=mean_col(K(dist(ia,False)+dist(ib,False)))
        if name=='human_2comp':
            tab.to_csv(out/'both_flanks_by_entry.tsv',sep='\t',float_format='%.12g')
            print('Core entries',len(tab),'screened',screened.sum())
            print(tab[tab.index.str.contains('Spea bombifrons|Electrona antarctica')].to_string())
        for subset,r in [('all_core',tab),('screened_census',tab[screened])]:
            rows.append({'model':name,'subset':subset,'n':len(r),
                         **{k:r[k].median() for k in tab.columns[5:]},
                         'q25_both':r.both_sides.quantile(.25),'q75_both':r.both_sides.quantile(.75),
                         'n_above_ref':int((r.both_sides>r.ref_both).sum()),
                         'n_bin_low_above_ref':int((r.both_bin_low>r.ref_both).sum())})
    summary=pd.DataFrame(rows)
    summary.to_csv(out/'both_flanks_summary.tsv',sep='\t',float_format='%.12g',index=False)
    print(summary.to_string(index=False))
if __name__=='__main__':main()
