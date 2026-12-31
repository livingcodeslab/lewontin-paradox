#!/usr/bin/env python3
"""Direct recomputation checks for selected exact-target Stage 6 witnesses."""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import compute_q_grid as cq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = ['E25_all_substitutions', 'E25_excluding_CpG_to_TpG']
TARGET_VALS = sl.TARGETS
_BG = {}

def get_bg(mu, pb):
    key = (float(mu), round(float(pb), 15))
    if key not in _BG: _BG[key] = sl.mr.background_arrays(float(mu), float(pb))
    return _BG[key]

def exact_f(lo, hi, pb, q, target):
    if lo > hi + sl.TOL: return None
    Slo=sl.mixture_share(lo,pb,q); Shi=sl.mixture_share(hi,pb,q)
    if Slo > target + 1e-11 or Shi < target - 1e-11: return None
    t=(2*pb-1)**2; r=1-t/3; bg=2*(1-t)/(3-t) if t<1-1e-15 else 0.0
    den=q - r*bg - target*(1-r)
    f=r*(target-bg)/den if abs(den)>1e-300 else np.nan
    if not (np.isfinite(f) and lo-1e-9<=f<=hi+1e-9):
        a,b=lo,hi
        for _ in range(80):
            m=.5*(a+b)
            if sl.mixture_share(m,pb,q)<target: a=m
            else: b=m
        f=.5*(a+b)
    f=min(max(f,lo),hi)
    return f, float(sl.mixture_share(f,pb,q))

def eval_task(args):
    row, q, cases, tname, pref = args
    target = TARGET_VALS[tname]
    kind=str(cases['kind']); delta=float(cases['delta']); mu=float(cases['mu']); U=float(cases['U'])
    g=float(cases['g']); factor=float(cases['factor']); lam=float(cases['lambda_rate'])
    rel=float(cases['lambda_unc_rel']); rqe=float(cases['root_quad_err']); xvals=cases['xvals']
    rows=cq.work((0,int(row['combo_idx']),row['scenario'],kind,delta,mu,U,g,factor,lam,rel,rqe,float(q),xvals))
    d=pd.DataFrame(rows).sort_values('log10Nc')
    a=sl.dense_case_arrays(d.log10Nc.to_numpy(),d['T'].to_numpy(),d['beta'].to_numpy(),
                           d['p_mean'].to_numpy(),d['T_err_base'].to_numpy(),
                           d['beta_err_base'].to_numpy(),float(d['coupling_err'].iloc[0]),scale=1.0)
    supp=float(row['background_suppression_scale']); pb=float(row['p_bg']); fw=sl.WILLIAMS_RATE/U
    emp_lo=float(row['envelope_low']); emp_hi=float(row['envelope_high'])
    Tb,Bb,Eb=get_bg(mu,pb); Tbg=supp*Tb
    m=sl.model_interval_conservative(a,Tbg,Bb,Eb)
    cov=sl.e04_coverage_f_interval(U); e05=sl.e05_f_interval(mu,pb)
    feasible=False; fstar=np.nan; share=np.nan; reason=''
    if pref.startswith('e04_'):
        if not m.get('feasible'):
            reason='model_interval_empty'
        elif cov is None or e05 is None:
            reason='coverage_or_e05_interval_empty'
        else:
            gc=sl.gc_f_interval(a['p_min'],a['p_max'],pb,m['lo'],m['hi'],emp_lo,emp_hi)
            if not gc.get('ok'):
                reason='gc_interval_empty'
            else:
                noe=sl.intersect_interval(gc['lo'],gc['hi'],cov[0],cov[1])
                inter=sl.intersect_interval(noe[0],noe[1],e05[0],e05[1]) if noe is not None else None
                res=exact_f(inter[0],inter[1],pb,q,target) if inter is not None else None
                if res is None:
                    reason='exact_target_not_in_feasible_share_range'
                else:
                    fstar,share=res; feasible=True; reason='ok'
    else:
        if not (np.isfinite(fw) and 0<=fw<=1): reason='fw_outside_unit'
        elif not m.get('feasible'): reason='model_interval_empty'
        elif not (m['lo']-sl.TOL<=fw<=m['hi']+sl.TOL): reason='fw_outside_model_interval'
        else:
            pmin=fw*a['p_min']+(1-fw)*pb; pmax=fw*a['p_max']+(1-fw)*pb
            if pmin < emp_lo-sl.TOL or pmax > emp_hi+sl.TOL: reason='fw_outside_empirical_gc'
            else:
                val,ok,_=sl.e05_range_at_f(mu,fw,pb)
                if not ok: reason='fw_outside_e05'
                else:
                    fstar=fw; share=float(sl.mixture_share(fw,pb,q)); feasible=True; reason='ok'
    if feasible:
        Tagg=fstar*a['Tcentral']+(1-fstar)*Tbg
        Bagg=(fstar*a['Tcentral']*a['Bcentral']+(1-fstar)*Tbg*Bb)/Tagg
        pmin=fstar*a['p_min']+(1-fstar)*pb; pmax=fstar*a['p_max']+(1-fstar)*pb
        maxT=float(np.max(Tagg)); maxB=float(np.max(np.abs(Bagg)))
    else:
        maxT=maxB=pmin=pmax=np.nan
    return dict(row_idx=int(row['row_idx']), combo_idx=int(row['combo_idx']), scenario=row['scenario'],
                target=tname, pref=pref, q_check=float(q), direct_feasible=feasible, reason=reason,
                direct_witness_f=float(fstar) if np.isfinite(fstar) else np.nan,
                direct_share=float(share) if np.isfinite(share) else np.nan,
                target_share=float(target), share_margin=float(share-target) if np.isfinite(share) else np.nan,
                direct_max_T=maxT, direct_max_abs_beta=maxB,
                direct_gc_min=float(pmin) if np.isfinite(pmin) else np.nan,
                direct_gc_max=float(pmax) if np.isfinite(pmax) else np.nan)

def main():
    t0=time.time()
    long=pd.read_csv(os.path.join(HERE,'stage6_feasibility_classifications.tsv.gz'),sep='\t')
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t'); xvals=sorted(s2.log10Nc.unique().tolist())
    case_cache={}
    def get_case(ci,sc):
        k=(int(ci),str(sc))
        if k not in case_cache:
            d=s2[(s2.combo_idx==ci)&(s2.scenario==sc)].iloc[0]
            case_cache[k]=dict(kind=str(d.kind),delta=float(d.delta),mu=float(d['mu']),U=float(d.U),
                               g=float(d.g),factor=float(d.factor),lambda_rate=float(d.lambda_rate),
                               lambda_unc_rel=float(d.lambda_unc_rel),root_quad_err=float(d.root_quad_err),xvals=xvals)
        return case_cache[k]
    picks=[]
    for t in TARGETS:
        for pref in ['e04_cons','will_cons']:
            sub=long[(long.target==t)&long[f'{pref}_{t}_min_q_refined'].notna()].copy()
            if len(sub)==0: continue
            qcol=f'{pref}_{t}_min_q_refined'
            med=(sub[qcol]-sub[qcol].median()).abs().idxmin()
            idxs=[sub[qcol].idxmin(),sub[qcol].idxmax(),med]
            # explicit auditor regression row 8229 raw E04 if now a witness
            if t=='E25_all_substitutions' and pref=='e04_cons':
                z=sub.index[sub.row_idx==8229].tolist()
                idxs += z
            chosen=[]
            for idx in idxs:
                ridx=int(sub.loc[idx,'row_idx'])
                if ridx not in chosen: chosen.append(ridx)
            for ridx in chosen:
                r=sub[sub.row_idx==ridx].iloc[0]
                picks.append((ridx,t,pref,float(r[qcol])))
    tasks=[]
    for ridx,t,pref,q in picks:
        rr=s5[s5.row_idx==ridx].iloc[0]
        rowdict=rr.to_dict(); rowdict['row_idx']=ridx
        tasks.append((rowdict,q,get_case(rr.combo_idx,rr.scenario),t,pref))
    out=[]
    with Pool(min(len(tasks),int(os.environ.get('S6_NPROC','80')))) as pool:
        for r in pool.imap_unordered(eval_task,tasks,chunksize=1): out.append(r)
    df=pd.DataFrame(out).sort_values(['target','pref','q_check']).reset_index(drop=True)
    df.to_csv(os.path.join(HERE,'stage6_direct_witness_checks.tsv'),sep='\t',index=False,float_format='%.15g')
    summary=dict(n_checks=len(df), n_feasible=int(df.direct_feasible.sum()),
                 all_direct_feasible=bool(df.direct_feasible.all()),
                 min_share_margin=float(df.share_margin.min()) if df.direct_feasible.any() else np.nan,
                 max_abs_share_error=float((df.share_margin.abs()).max()) if df.direct_feasible.any() else np.nan,
                 max_direct_max_T=float(df.direct_max_T.max()) if df.direct_feasible.any() else np.nan,
                 max_direct_max_abs_beta=float(df.direct_max_abs_beta.max()) if df.direct_feasible.any() else np.nan,
                 row8229_checked=bool((df.row_idx==8229).any()),
                 row7529_checked=bool((df.row_idx==7529).any()))
    with open(os.path.join(HERE,'stage6_direct_witness_checks.json'),'w') as fh:
        json.dump(summary,fh,indent=2); fh.write('\n')
    print(json.dumps(summary,default=str))
    if not bool(df.direct_feasible.all()):
        raise SystemExit(1)


if __name__=='__main__': main()
