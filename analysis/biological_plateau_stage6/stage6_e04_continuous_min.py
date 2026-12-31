#!/usr/bin/env python3
"""Global uniform-q scan and continuous bisection for E04 exact-target minima.

Every E04 witness row is searched from its analytic coverage/E05 lower bound
q_lb to its previously certified witness q_hi on a uniform 0.0025 (configurable
S6_E04_SCAN_STEP) recomputed q grid, evaluating all four census-point model
constraints by the supplied generalized model.  The first feasible sampled
interval is refined by direct bisection to <2.5e-6, and a feasible witness is
reported at the upper bracket; no sampled preceding coordinate is presented
as a global lower bound.
"""
from __future__ import annotations
import os, sys, json, math, time
import numpy as np
import pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, HERE)
import stage6_lib as sl
import stage6_feasibility as sf
import compute_q_grid as cq
S2 = os.path.join(REPO, 'analysis', 'biological_plateau_stage2')
S5 = os.path.join(REPO, 'analysis', 'biological_plateau_stage5')
TARGETS = {'E25_all_substitutions': 520763.0/618192.0,
           'E25_excluding_CpG_to_TpG': 407157.0/504586.0}
PREFS = ['e04_cons','e04_nom','e04_opt']
STEP = float(os.environ.get('S6_E04_SCAN_STEP','0.0025'))
_BG = {}

def get_bg(mu, pb):
    k=(float(mu),round(float(pb),15))
    if k not in _BG: _BG[k]=sl.mr.background_arrays(float(mu),float(pb))
    return _BG[k]

def eval_case_q(args):
    ci, scen, q, case_params, specs = args
    kind,delta,mu,U,g,factor,lam,rel,rqe,xvals = case_params
    rows=cq.work((0,ci,str(scen),kind,delta,mu,U,g,factor,lam,rel,rqe,float(q),xvals))
    d=pd.DataFrame(rows).sort_values('log10Nc')
    a=sl.dense_case_arrays(d.log10Nc.to_numpy(),d['T'].to_numpy(),d['beta'].to_numpy(),
                           d['p_mean'].to_numpy(),d['T_err_base'].to_numpy(),
                           d['beta_err_base'].to_numpy(),float(d['coupling_err'].iloc[0]),scale=1.0)
    out={}
    for sp in specs:
        row=sp['row']; pref=sp['pref']; target=TARGETS[sp['target']]; pb=float(row['p_bg']); supp=float(row['background_suppression_scale'])
        emp_lo=float(row['envelope_low']); emp_hi=float(row['envelope_high'])
        Tb,Bb,Eb=get_bg(mu,pb); Tbg=supp*Tb
        cov=sl.e04_coverage_f_interval(U); e05=sl.e05_f_interval(mu,pb)
        inter=None
        if pref=='e04_cons':
            m=sl.model_interval_conservative(a,Tbg,Bb,Eb)
            if m.get('feasible') and cov is not None and e05 is not None:
                gc=sl.gc_f_interval(a['p_min'],a['p_max'],pb,m['lo'],m['hi'],emp_lo,emp_hi)
                if gc.get('ok'):
                    noe=sl.intersect_interval(gc['lo'],gc['hi'],cov[0],cov[1])
                    if noe is not None: inter=sl.intersect_interval(noe[0],noe[1],e05[0],e05[1])
        elif pref=='e04_nom':
            m=sl.model_interval_nominal(a,Tbg,Bb)
            if m.get('feasible') and cov is not None and e05 is not None:
                gc=sl.gc_f_interval(a['p_min'],a['p_max'],pb,m['lo'],m['hi'],emp_lo,emp_hi)
                if gc.get('ok'):
                    noe=sl.intersect_interval(gc['lo'],gc['hi'],cov[0],cov[1])
                    if noe is not None: inter=sl.intersect_interval(noe[0],noe[1],e05[0],e05[1])
        else:
            opt=sl.full_envelope_interval(a,Tb,Bb,pb,supp,a['p_min'],a['p_max'],emp_lo,emp_hi)
            if opt.get('feasible') and cov is not None and e05 is not None:
                noe=sl.intersect_interval(opt['lo'],opt['hi'],cov[0],cov[1])
                if noe is not None: inter=sl.intersect_interval(noe[0],noe[1],e05[0],e05[1])
        res=sf.exact_witness(inter[0],inter[1],pb,q,target) if inter is not None else None
        out[(sp['key'], float(q))] = (res is not None, res[0] if res else np.nan, res[1] if res else np.nan,
                          inter[0] if inter is not None else np.nan, inter[1] if inter is not None else np.nan)
    return out

def eval_batch(tasks, nproc):
    res={}
    with Pool(nproc) as pool:
        for i,part in enumerate(pool.imap_unordered(eval_case_q,tasks,chunksize=1)):
            res.update(part)
            if (i+1)%200==0: print('evaluated tasks',i+1,'/',len(tasks),flush=True)
    return res

def main():
    t0=time.time()
    long=pd.read_csv(os.path.join(HERE,'stage6_feasibility_classifications.tsv.gz'),sep='\t',low_memory=False)
    scan=pd.read_csv(os.path.join(HERE,'stage6_min_q_scan.tsv'),sep='\t')
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t'); xvals=sorted(s2.log10Nc.unique().tolist())
    # setup entries for every E04 row/base/target that has either a refined witness or
    # any nonempty sampled interval over the committed q grid (all potential rows).
    entries=[]; bycase={}
    long_idx={(int(r.row_idx),str(r.target)):r for r in long.itertuples(index=False)}
    for t,tv in TARGETS.items():
        for pref in PREFS:
            for row_idx in range(len(s5)):
                lr=long_idx[(row_idx,t)]
                qref=float(getattr(lr,f'{pref}_{t}_min_q_refined'))
                bsh=float(scan.iloc[row_idx][f'{pref}_best_share_high_{t}']) if row_idx < len(scan) else np.nan
                if not (np.isfinite(qref) or np.isfinite(bsh)):
                    continue
                row=s5.iloc[row_idx]; mu=float(row.mu); U=float(row.U); pb=float(row.p_bg)
                cov=sl.e04_coverage_f_interval(U); e05=sl.e05_f_interval(mu,pb)
                ce=sl.intersect_interval(cov[0],cov[1],e05[0],e05[1]) if (cov and e05) else None
                qlb=max(2.0/3.0, sl.q_required(ce[1],pb,tv)) if (ce is not None and ce[1]>0) else 2.0/3.0
                qhi=float(qref) if np.isfinite(qref) else 1.0
                if qlb>qhi: qlb=qhi
                key=(int(row_idx),t,pref)
                ent=dict(key=key,row_idx=int(row_idx),target=t,pref=pref,case=(int(row.combo_idx),str(row.scenario)),
                         qlb=float(qlb),qhi=float(qhi),row=row.to_dict())
                entries.append(ent); bycase.setdefault(ent['case'],[]).append(ent)
    print('entries',len(entries),'cases',len(bycase),flush=True)
    # build uniform scan points per case plus all entry qlb/qhi
    cand_by_case={}
    for case,ents in bycase.items():
        lo=min(e['qlb'] for e in ents); hi=max(e['qhi'] for e in ents)
        qs=set()
        n=int(math.ceil((hi-lo)/STEP))
        for k in range(n+1): qs.add(round(lo+k*STEP,12))
        for e in ents:
            qs.add(round(e['qlb'],12)); qs.add(round(e['qhi'],12))
        cand_by_case[case]=sorted(q for q in qs if lo-1e-12<=q<=hi+1e-12)
    # case params
    params={}
    for (ci,sc),d in s2.groupby(['combo_idx','scenario']):
        r=d.iloc[0]
        params[(int(ci),str(sc))]=(str(r.kind),float(r.delta),float(r['mu']),float(r.U),float(r.g),
                                   float(r.factor),float(r.lambda_rate),float(r.lambda_unc_rel),float(r.root_quad_err),xvals)
    tasks=[]; key_eval={}
    for case,ents in bycase.items():
        for q in cand_by_case[case]:
            specs=[]
            for e in ents:
                spec=dict(key=e['key'],row=e['row'],pref=e['pref'],target=e['target'])
                specs.append(spec)
            tasks.append((case[0],case[1],q,params[case],specs))
    print('scan tasks',len(tasks),flush=True)
    res=eval_batch(tasks,int(os.environ.get('S6_NPROC','180')))
    # find first feasible sample per entry; collect bracket
    brackets={}
    for e in entries:
        case=e['case']; qs=[q for q in cand_by_case[case] if e['qlb']-1e-12<=q<=e['qhi']+1e-12]
        feasible=[q for q in qs if res.get((e['key'],q),(False,))[0]]
        if not feasible:
            # require qhi evaluation maybe absent due rounding; evaluate qhi directly next round
            brackets[e['key']]=dict(lo=e['qlb'],hi=e['qhi'],found=False,info=None)
            continue
        qfirst=min(feasible)
        lower=[q for q in qs if q<qfirst-1e-12]
        qlo=lower[-1] if lower else e['qlb']
        info=res[(e['key'],qfirst)]
        brackets[e['key']]=dict(lo=qlo,hi=qfirst,found=True,info=info,q_analytic_lower=e['qlb'])
    print('found samples',sum(1 for v in brackets.values() if v['found']),'/',len(entries),flush=True)
    # bisection rounds for found entries to tolerance 2.5e-6
    for rnd in range(11):
        need={}
        for e in entries:
            k=e['key']; b=brackets[k]
            if not b['found']: continue
            if (b['hi']-b['lo'])>3.0e-6:
                mid=0.5*(b['lo']+b['hi'])
                need.setdefault(e['case'],[]).append((e,mid))
        if not need: break
        btasks=[]
        # one task per unique (case,q)
        case_mid={}
        for case,items in need.items():
            for e,mid in items:
                case_mid.setdefault((case,round(mid,15)),[]).append(e)
        for (case,q),items in case_mid.items():
            specs=[dict(key=e['key'],row=e['row'],pref=e['pref'],target=e['target']) for e in items]
            btasks.append((case[0],case[1],q,params[case],specs))
        print('bisection round',rnd,'tasks',len(btasks),flush=True)
        rres=eval_batch(btasks,int(os.environ.get('S6_NPROC','180')))
        for (case,q),items in case_mid.items():
            for e in items:
                k=e['key']; val=rres.get((k,q),(False,np.nan,np.nan,np.nan,np.nan))
                if val[0]:
                    brackets[k]['hi']=q; brackets[k]['info']=val
                else:
                    brackets[k]['lo']=q
    # finalize; for entries not found initially verify at qhi directly
    missing=[e for e in entries if not brackets[e['key']]['found']]
    if missing:
        mtasks=[]
        for e in missing:
            mtasks.append((e['case'][0],e['case'][1],e['qhi'],params[e['case']],
                           [dict(key=e['key'],row=e['row'],pref=e['pref'],target=e['target'])]))
        mr=eval_batch(mtasks,int(os.environ.get('S6_NPROC','180')))
        for e in missing:
            info=mr.get((e['key'],e['qhi']))
            if info and info[0]:
                brackets[e['key']]=dict(lo=e['qlb'],hi=e['qhi'],found=True,info=info,q_analytic_lower=e['qlb'])
    rows=[]
    for e in entries:
        b=brackets[e['key']]
        if not b['found']:
            continue
        info=b['info']
        rows.append(dict(row_idx=e['row_idx'],target=e['target'],pref=e['pref'],
                         q_analytic_lower=float(b.get('q_analytic_lower',e['qlb'])),
                         q_min_lower=float(b['lo']),q_min_upper=float(b['hi']),
                         witness_f=float(info[1]),witness_share=float(info[2]),
                         interval_lo=float(info[3]),interval_hi=float(info[4]),
                         q_req=float(sl.q_required(info[1],float(e['row']['p_bg']),TARGETS[e['target']]))))
    out=pd.DataFrame(rows).sort_values(['target','pref','row_idx']).reset_index(drop=True)
    out.to_csv(os.path.join(HERE,'stage6_e04_continuous_minima.tsv'),sep='\t',index=False,float_format='%.15g')
    summary=dict(entries=len(entries),refined=len(out),scan_step=STEP,tasks=len(tasks),
                 found_all=bool(len(out)==len(entries)),seconds=round(time.time()-t0,1),
                 max_bracket_width=float((out.q_min_upper-out.q_min_lower).max()) if len(out) else None)
    with open(os.path.join(HERE,'stage6_e04_continuous_minima.json'),'w') as fh:
        json.dump(summary,fh,indent=2); fh.write('\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
