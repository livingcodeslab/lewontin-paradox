#!/usr/bin/env python3
"""Independent fresh continuous-q search and bisection for E04 exact-target minima.

Every run recomputes continuous feasibility from the generalized model; it never
reads a pre-existing stage6_e04_continuous_minima.tsv.  Grid-witnessed entries
have their lower crossing bisected from the preceding q-grid coordinate.  An
additional targeted multilevel local search (uniform 25-point zooms from the
coarse q-grid neighbourhood of near-target non-witness entries) detects narrow
interior feasible windows that a coarse uniform scan can alias past.  The
reported bracket is the local bisection estimate; no global proof beyond the
explicit scan/zoom resolution is claimed.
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
PREFS_REQ = ['e04_cons','e04_nom','e04_opt']
BISECT_TOL = 3.0e-6
ZOOM_N = 25
ZOOM_LEVELS = 4
CAND_MARGIN = 0.01
_BG = {}

def get_bg(mu, pb):
    k=(float(mu),round(float(pb),15))
    if k not in _BG: _BG[k]=sl.mr.background_arrays(float(mu),float(pb))
    return _BG[k]

def required_f(pb, q, target):
    t=(2.0*float(pb)-1.0)**2
    r=1.0-t/3.0
    bg=2.0*(1.0-t)/(3.0-t) if t < 1.0-1e-15 else 0.0
    den=float(q)-r*bg-float(target)*(1.0-r)
    if abs(den) < 1e-300:
        return np.nan
    return r*(float(target)-bg)/den

def violation_at_f(a, Tbg, Bb, Eb, pb, supp, pref, emp_lo, emp_hi, U, mu, q, target, f):
    if not np.isfinite(f):
        return 1e9
    v = max(-float(f), float(f)-1.0)
    if pref == 'e04_cons':
        m = sl.model_interval_conservative(a, Tbg, Bb, Eb)
        rawlo = float(m.get('raw_lo', m.get('lo', np.nan)))
        rawhi = float(m.get('raw_hi', m.get('hi', np.nan)))
        if not (np.isfinite(rawlo) and np.isfinite(rawhi)):
            return 1e9
        v = max(v, rawlo-float(f), float(f)-rawhi)
        v = max(v, float(f)*(float(a['p_max'])-emp_hi) + (1.0-float(f))*(pb-emp_hi),
                float(f)*(emp_lo-float(a['p_min'])) + (1.0-float(f))*(emp_lo-pb))
    elif pref == 'e04_nom':
        m = sl.model_interval_nominal(a, Tbg, Bb)
        rawlo = float(m.get('lo', np.nan)); rawhi = float(m.get('hi', np.nan))
        if not (np.isfinite(rawlo) and np.isfinite(rawhi)):
            return 1e9
        v = max(v, rawlo-float(f), float(f)-rawhi)
        v = max(v, float(f)*(float(a['p_max'])-emp_hi) + (1.0-float(f))*(pb-emp_hi),
                float(f)*(emp_lo-float(a['p_min'])) + (1.0-float(f))*(emp_lo-pb))
    else:
        opt = sl.full_envelope_interval(a, Tb=None, Bb=None, pb=pb, supp=supp,
                                        pc_min=None, pc_max=None, emp_lo=None, emp_hi=None) if False else None
        # full_envelope_interval needs raw copying background Tb; caller stores it in extra
        # (handled below through optional argument replacement)
        raise RuntimeError('opt violation handled in eval_case_q')
    cov = sl.e04_coverage_f_interval(U)
    e05 = sl.e05_f_interval(mu, pb)
    if cov is None or e05 is None:
        return 1e9
    v = max(v, cov[0]-float(f), float(f)-cov[1], e05[0]-float(f), float(f)-e05[1])
    return float(v)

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
        row=sp['row']; pref=sp['pref']; target=TARGETS[sp['target']]
        pb=float(row['p_bg']); supp=float(row['background_suppression_scale'])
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
        f_req=required_f(pb,q,target)
        # signed feasibility margin at the exact-target-required f (usable even if inter is None)
        if not np.isfinite(f_req):
            v=1e9
        else:
            v=max(-f_req, f_req-1.0)
            if pref=='e04_cons':
                m2=sl.model_interval_conservative(a,Tbg,Bb,Eb)
                rl=float(m2.get('raw_lo',m2.get('lo',np.nan))); rh=float(m2.get('raw_hi',m2.get('hi',np.nan)))
                if np.isfinite(rl) and np.isfinite(rh): v=max(v, rl-f_req, f_req-rh)
                else: v=max(v,1e9)
                v=max(v, f_req*(float(a['p_max'])-emp_hi)+(1.0-f_req)*(pb-emp_hi),
                          f_req*(emp_lo-float(a['p_min']))+(1.0-f_req)*(emp_lo-pb))
            elif pref=='e04_nom':
                m2=sl.model_interval_nominal(a,Tbg,Bb)
                rl=float(m2.get('lo',np.nan)); rh=float(m2.get('hi',np.nan))
                if np.isfinite(rl) and np.isfinite(rh): v=max(v, rl-f_req, f_req-rh)
                else: v=max(v,1e9)
                v=max(v, f_req*(float(a['p_max'])-emp_hi)+(1.0-f_req)*(pb-emp_hi),
                          f_req*(emp_lo-float(a['p_min']))+(1.0-f_req)*(emp_lo-pb))
            else:
                opt2=sl.full_envelope_interval(a,Tb,Bb,pb,supp,a['p_min'],a['p_max'],emp_lo,emp_hi)
                rl=float(opt2.get('raw_lo',opt2.get('lo',np.nan))); rh=float(opt2.get('raw_hi',opt2.get('hi',np.nan)))
                if np.isfinite(rl) and np.isfinite(rh): v=max(v, rl-f_req, f_req-rh)
                else: v=max(v,1e9)
            if cov is None or e05 is None:
                v=max(v,1e9)
            else:
                v=max(v, cov[0]-f_req, f_req-cov[1], e05[0]-f_req, f_req-e05[1])
            v=float(v)
        out[(sp['key'], float(q))] = (res is not None, res[0] if res else np.nan, res[1] if res else np.nan,
                          inter[0] if inter is not None else np.nan, inter[1] if inter is not None else np.nan,
                          float(v))
    return out

def eval_batch(tasks, nproc):
    res={}
    if not tasks: return res
    with Pool(nproc) as pool:
        for i,part in enumerate(pool.imap_unordered(eval_case_q,tasks,chunksize=1)):
            res.update(part)
            if (i+1)%200==0: print('evaluated tasks',i+1,'/',len(tasks),flush=True)
    return res

def make_spec(e):
    return dict(key=e['key'],row=e['row'],pref=e['pref'],target=e['target'])

def main():
    t0=time.time()
    # Remove stale output first so this run cannot accidentally reuse it.
    out_path=os.path.join(HERE,'stage6_e04_continuous_minima.tsv')
    if os.path.exists(out_path):
        os.remove(out_path)
    scan=pd.read_csv(os.path.join(HERE,'stage6_min_q_scan.tsv'),sep='\t')
    s5=pd.read_csv(os.path.join(S5,'stage5_joint_feasibility.tsv'),sep='\t'); s5['row_idx']=np.arange(len(s5),dtype=int)
    s2=pd.read_csv(os.path.join(S2,'stage2_stationary.tsv'),sep='\t'); xvals=sorted(s2.log10Nc.unique().tolist())
    qg=pd.read_csv(os.path.join(HERE,'stage6_q_grid_compact.tsv.gz'),sep='\t',usecols=['combo_idx','scenario','q']).drop_duplicates()
    qmap={}
    for (ci,sc),d in qg.groupby(['combo_idx','scenario'],sort=True):
        qmap[(int(ci),str(sc))]=np.sort(d.q.unique().astype(float))
    params={}
    for (ci,sc),d in s2.groupby(['combo_idx','scenario']):
        r=d.iloc[0]
        params[(int(ci),str(sc))]=(str(r.kind),float(r.delta),float(r['mu']),float(r.U),float(r.g),
                                   float(r.factor),float(r.lambda_rate),float(r.lambda_unc_rel),float(r.root_quad_err),xvals)
    entries=[]; bycase={}
    for row_idx in range(len(scan)):
        sr=scan.iloc[row_idx]; row=s5.iloc[row_idx]; ci=int(row.combo_idx); sc=str(row.scenario)
        qlist=qmap[(ci,sc)]
        for t,tv in TARGETS.items():
            for pref in PREFS:
                qgv=float(sr[f'{pref}_min_q_grid_{t}'])
                bsh=float(sr[f'{pref}_best_share_high_{t}'])
                bsl=float(sr[f'{pref}_best_share_low_{t}'])
                qc=float(sr[f'{pref}_best_share_high_q_{t}']) if f'{pref}_best_share_high_q_{t}' in sr else np.nan
                mu=float(row.mu); U=float(row.U); pb=float(row.p_bg)
                cov=sl.e04_coverage_f_interval(U); e05=sl.e05_f_interval(mu,pb)
                ce=sl.intersect_interval(cov[0],cov[1],e05[0],e05[1]) if (cov and e05) else None
                qlb=max(2.0/3.0, sl.q_required(ce[1],pb,tv)) if (ce is not None and ce[1]>0) else 2.0/3.0
                key=(int(row_idx),t,pref)
                ent=dict(key=key,row_idx=int(row_idx),target=t,pref=pref,case=(ci,sc),
                         qlb=float(qlb),row=row.to_dict())
                if np.isfinite(qgv):
                    qlist_c=list(qlist)
                    prev=[q for q in qlist_c if q < qgv-1e-12]
                    qlo=max(ent['qlb'], float(prev[-1]) if prev else ent['qlb'])
                    qhi=min(1.0,float(qgv))
                    if qlo>qhi: qlo=ent['qlb']
                    ent.update(mode='grid',qcenter=qhi,search_lo=qlo,search_hi=qhi)
                    entries.append(ent); bycase.setdefault(ent['case'],[]).append(ent)
                elif np.isfinite(bsh):
                    is_cand=bool((bsl<=tv<=bsh) or ((tv>bsh) and (tv-bsh<CAND_MARGIN)) or ((tv<bsl) and (bsl-tv<CAND_MARGIN)))
                    if is_cand and np.isfinite(qc):
                        idx=int(np.argmin(np.abs(qlist-qc)))
                        loq=float(qlist[max(0,idx-1)]); hiq=float(qlist[min(len(qlist)-1,idx+1)])
                        loq=max(ent['qlb'],loq); hiq=min(1.0,hiq)
                        if hiq<=loq:
                            loq=max(ent['qlb'],min(loq,qc)); hiq=min(1.0,max(loq+1e-4,qc+1e-4))
                        ent.update(mode='cand',qcenter=float(qc),search_lo=float(loq),search_hi=float(hiq),initial_zoom_width=float(hiq-loq))
                        entries.append(ent); bycase.setdefault(ent['case'],[]).append(ent)
    print('entries grid',sum(e['mode']=='grid' for e in entries),'candidates',sum(e['mode']=='cand' for e in entries),
          'cases',len(bycase),flush=True)
    probes={}
    # Targeted multilevel local zoom for candidate non-witness entries.
    cands=[e for e in entries if e['mode']=='cand']
    max_last_level_eval_spacing=0.0
    if cands:
        for lev in range(ZOOM_LEVELS):
            task_specs={}
            for e in cands:
                lo=e['search_lo']; hi=e['search_hi']
                if lev==ZOOM_LEVELS-1:
                    max_last_level_eval_spacing=max(max_last_level_eval_spacing,(hi-lo)/(ZOOM_N-1))
                qs=np.linspace(lo,hi,ZOOM_N)
                for q in qs:
                    keytask=(e['case'][0],e['case'][1],round(float(q),15))
                    task_specs.setdefault(keytask,{})[e['key']]=make_spec(e)
            tasks=[]
            for (ci,sc,qr),spmap in task_specs.items():
                tasks.append((ci,sc,qr,params[(ci,sc)],list(spmap.values())))
            print('zoom level',lev,'tasks',len(tasks),flush=True)
            res=eval_batch(tasks,int(os.environ.get('S6_NPROC','180')))
            for (key,q),val in res.items():
                probes.setdefault(key,{})[q]=val
            for e in cands:
                lo=e['search_lo']; hi=e['search_hi']
                pr=probes.get(e['key'],{})
                inb=[(float(q),v) for q,v in pr.items() if lo-1e-12<=q<=hi+1e-12]
                if not inb: continue
                qstar,vstar=min(inb,key=lambda z:z[1][5])
                h=0.5*(hi-lo)/(ZOOM_N-1)*1.5
                e['search_lo']=max(e['qlb'],qstar-h)
                e['search_hi']=min(1.0,qstar+h)
    # Build initial brackets for grid entries and feasible candidate discoveries.
    brackets={}; meta={}
    for e in entries:
        k=e['key']
        if e['mode']=='grid':
            brackets[k]=dict(lo=e['search_lo'],hi=e['search_hi'],info=None,found=True)
            meta[k]=dict(q_analytic_lower=e['qlb'])
        else:
            pr=probes.get(k,{})
            feas=[(float(q),v) for q,v in pr.items() if v[0]]
            if not feas: continue
            qf,vf=min(feas,key=lambda z:z[0])
            lower=[(float(q),v) for q,v in pr.items() if q<qf-1e-15 and not v[0]]
            qlo=max(lower,key=lambda z:z[0])[0] if lower else e['qlb']
            brackets[k]=dict(lo=float(qlo),hi=float(qf),info=vf,found=True)
            meta[k]=dict(q_analytic_lower=e['qlb'])
    # Common parallel bisection of all lower brackets.
    for rnd in range(12):
        task_specs={}
        mids={}
        for e in entries:
            k=e['key']; b=brackets.get(k)
            if b is None or not b['found']: continue
            if (b['hi']-b['lo'])>BISECT_TOL:
                mid=0.5*(b['lo']+b['hi']); mids[k]=mid
                keytask=(e['case'][0],e['case'][1],round(float(mid),15))
                task_specs.setdefault(keytask,{})[k]=make_spec(e)
        if not mids: break
        tasks=[(ci,sc,qr,params[(ci,sc)],list(spmap.values())) for (ci,sc,qr),spmap in task_specs.items()]
        print('bisection round',rnd,'tasks',len(tasks),flush=True)
        res=eval_batch(tasks,int(os.environ.get('S6_NPROC','180')))
        for (key,q),val in res.items():
            probes.setdefault(key,{})[q]=val
        for k,mid in mids.items():
            pri=probes.get(k,{})
            # find result at the rounded task q nearest mid
            cand=[(q,v) for q,v in pri.items() if abs(q-mid)<1e-12]
            if not cand: continue
            val=cand[0][1]
            b=brackets[k]
            if val[0]:
                b['hi']=mid; b['info']=val
            else:
                b['lo']=mid
    # Verify fresh feasibility at any bracket high that lacks a fresh feasible info.
    missing=[e for e in entries if e['key'] in brackets and brackets[e['key']]['found'] and brackets[e['key']]['info'] is None]
    if missing:
        task_specs={}
        for e in missing:
            b=brackets[e['key']]; keytask=(e['case'][0],e['case'][1],round(float(b['hi']),15))
            task_specs.setdefault(keytask,{})[e['key']]=make_spec(e)
        tasks=[(ci,sc,qr,params[(ci,sc)],list(spmap.values())) for (ci,sc,qr),spmap in task_specs.items()]
        print('verify-high tasks',len(tasks),flush=True)
        res=eval_batch(tasks,int(os.environ.get('S6_NPROC','180')))
        for (key,q),val in res.items():
            probes.setdefault(key,{})[q]=val
            if key in brackets and val[0]: brackets[key]['info']=val
    rows=[]
    for e in entries:
        k=e['key']; b=brackets.get(k)
        if b is None or not b['found'] or b['info'] is None: continue
        info=b['info']
        rows.append(dict(row_idx=e['row_idx'],target=e['target'],pref=e['pref'],
                         q_analytic_lower=float(meta[k]['q_analytic_lower']),
                         q_min_lower=float(b['lo']),q_min_upper=float(b['hi']),
                         witness_f=float(info[1]),witness_share=float(info[2]),
                         interval_lo=float(info[3]),interval_hi=float(info[4]),
                         q_req=float(sl.q_required(info[1],float(e['row']['p_bg']),TARGETS[e['target']]))))
    out=pd.DataFrame(rows).sort_values(['target','pref','row_idx']).reset_index(drop=True)
    out.to_csv(out_path,sep='\t',index=False,float_format='%.15g')
    summary=dict(entries=len(entries),grid_entries=sum(e['mode']=='grid' for e in entries),
                 candidate_entries=sum(e['mode']=='cand' for e in entries),
                 refined=len(out),bisect_tolerance=BISECT_TOL,zoom_n=ZOOM_N,zoom_levels=ZOOM_LEVELS,
                 candidate_margin=CAND_MARGIN,
                 found_all_grid=bool(len(out)>=sum(e['mode']=='grid' for e in entries)),
                 additional_candidate_witnesses=int(sum(1 for e in entries if e['mode']=='cand' and e['key'] in brackets and brackets[e['key']]['info'] is not None)),
                 max_candidate_initial_bracket_width=float(max((e.get('initial_zoom_width',0.0) for e in entries if e['mode']=='cand'),default=0.0)),
                 max_last_level_evaluated_spacing=float(max_last_level_eval_spacing),
                 max_bracket_width=float((out.q_min_upper-out.q_min_lower).max()) if len(out) else None)
    with open(os.path.join(HERE,'stage6_e04_continuous_minima.json'),'w') as fh:
        json.dump(summary,fh,indent=2); fh.write('\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
