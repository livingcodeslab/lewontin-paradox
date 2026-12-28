#!/usr/bin/env python3
"""Run Stage 3 Stage2 matched predictions, exact bounds, thresholds and diagnostics."""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
from model import (unlinked_prediction, unlinked_elasticities, q_lower_bound,
    tract_kernel, r_physical, r_effective, MU, U, DELTA, S0, A_CLASS, R_BP_DEFAULT,
    D_DEFAULT, TARGET_LEVEL, continuous_level_root, continuous_beta_root)
OUT=Path(__file__).resolve().parent
NCS=np.logspace(2,13,45)

def main():
    rows=[]
    for kind in ('neutral','direct','saturating'):
        for Nc in NCS:
            u=unlinked_prediction(kind,float(Nc),1.0); el=unlinked_elasticities(kind,float(Nc),1.0)
            rows.append(dict(scenario=('neutral' if kind=='neutral' else 'unlinked_'+kind),
                bias_kind=kind, Nc=float(Nc), Ne=u['Ne'], M=u['M'], pi_ch=u['pi_ch'],
                pi_co=u['pi_co'], pi_total=u['pi_total'], beta_pi_ch=el['beta_pi_ch'],
                beta_pi_co=el['beta_pi_co'], beta_pi_total=el['beta_pi_total'],
                s_eff=u['s_eff'], F_saturation=u['F_saturation'],
                pi_co_generator_lower_bound=q_lower_bound(u['M'],u['s_eff'])))
    pred=pd.DataFrame(rows); pred.to_csv(OUT/'stage3_predictions.tsv',sep='\t',index=False,float_format='%.12g')
    # diagnostic budget: what suppression of unlinked total would benchmarks require (not linked prediction)
    brows=[]
    for kind in ('direct','saturating'):
        for Nc in NCS:
            u=unlinked_prediction(kind,float(Nc),1.0); el=unlinked_elasticities(kind,float(Nc),1.0)
            Sreq=max(0.0,1.0-TARGET_LEVEL/u['pi_total']) if u['pi_total']>0 else np.nan
            brows.append(dict(bias_kind=kind,Nc=float(Nc),M=float(u['M']),s_eff=float(u['s_eff']),
                pi_ch=u['pi_ch'],pi_co=u['pi_co'],pi_total=u['pi_total'],
                beta_total=el['beta_pi_total'],required_total_suppression=float(Sreq),
                level_ok_unlinked=bool(u['pi_total']<=TARGET_LEVEL),
                elasticity_ok_unlinked=bool(0<=el['beta_pi_total']<=0.1),
                simultaneous_unlinked=bool(u['pi_total']<=TARGET_LEVEL and 0<=el['beta_pi_total']<=0.1)))
    budget=pd.DataFrame(brows); budget.to_csv(OUT/'stage3_suppression_budget.tsv',sep='\t',index=False,float_format='%.12g')
    # tract/recomb kernel table and sensitivity grid metadata (exact chain sensitivity in checks)
    srows=[]
    for d in [0,1,2,5,10,20,37,50,100,300,725,2000]:
        for rbp in [0,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5]:
            srows.append(dict(d_bp=float(d),r_bp=float(rbp),K_d=tract_kernel(d),
                r_phys=r_physical(d,rbp),r_eff=r_effective(d,rbp)))
    pd.DataFrame(srows).to_csv(OUT/'stage3_linkage_sensitivity.tsv',sep='\t',index=False,float_format='%.12g')
    # deterministic limits
    det=[]
    for kind in ('direct','saturating'):
        a=A_CLASS
        if kind=='direct':
            s_eff=S0; F=1.0
            disc=(s_eff-2*a)**2+4*s_eff*a; pS=((s_eff-2*a)+math.sqrt(disc))/(2*s_eff)
        else:
            pS=0.9989; F=1.0
            for _ in range(100):
                H=2*pS*(1-pS); F=float(__import__('model').stage2.saturation_factor(H)); s_eff=S0*F
                disc=(s_eff-2*a)**2+4*s_eff*a; pSn=((s_eff-2*a)+math.sqrt(disc))/(2*s_eff)
                if abs(pSn-pS)<1e-16: pS=pSn; break
                pS=pSn
        H=2*pS*(1-pS); xW=(1-pS)/2; xS=pS/2; Q=2*(xW*xW+xS*xS); T=H+Q
        det.append(dict(bias_kind=kind,s_eff=float(s_eff),F_saturation=float(F),
            focal_S_frequency=float(pS),neighbor_S_frequency=float(pS),D_f_y=0.0,
            pi_ch=float(H),pi_co=float(Q),pi_total=float(T),
            note='product deterministic fixed point; linked=unlinked at M->infinity'))
    pd.DataFrame(det).to_csv(OUT/'stage3_deterministic_limits.tsv',sep='\t',index=False,float_format='%.12g')
    roots={}
    for kind in ('direct','saturating'):
        roots[kind]={'level_unlinked_root_Nc':continuous_level_root(kind,1.0),
                     'beta_unlinked_root_Nc':continuous_beta_root(kind,1.0)}
    metrics={'stage':3,'run':'d-20261227T124609-d028f4ff','base_commit':'b4889f3',
        'status':'unresolved_across_intermediate_finite_population',
        'model':{'joint_haplotypes':8,'copying':'additive class-only genic drift s_eff p_h[(I_c-p)+(I_y-y)]',
                 'mutation':'focal symmetric Jukes-Cantor mu/3; neighbor symmetric class flip a=2mu/3',
                 'tract_kernel':'K(d) corrected mixture f=(0.99475,0.00525), m=(16.9,724.7)',
                 'recombination':'r_eff(d) capped 1/2 from r_phys and neighbor conversion u(1-K)',
                 'focal_generator':'L_full f(x)=L_Stage2 f(x)+s_eff sum_b d_b partial_b f(x)',
                 'no_envelope':True},
        'mapping':{'Ne_over_Nc':0.1,'M_over_Nc':0.2,'Nc_min':1e2,'Nc_max':1e13,'n':45},
        'benchmarks':{'pi_total_target':TARGET_LEVEL,'beta_total_range':[0.0,0.1]},
        'continuous_roots':roots,'deterministic_limits':det,
        'scenarios':{},'diagnostic_budget':{}}
    for sc in pred.scenario.unique():
        sub=pred[pred.scenario==sc]
        metrics['scenarios'][sc]={'n_rows':int(len(sub)),'pi_total_last':float(sub.sort_values('Nc').iloc[-1].pi_total),
            'beta_total_last':float(sub.sort_values('Nc').iloc[-1].beta_pi_total),
            'min_q_lower_bound':float(sub.pi_co_generator_lower_bound.min())}
    for kind in ('direct','saturating'):
        b=budget[budget.bias_kind==kind]
        metrics['diagnostic_budget'][kind]={'level_ok_points':int(b.level_ok_unlinked.sum()),
            'elasticity_ok_points':int(b.elasticity_ok_unlinked.sum()),
            'simultaneous_unlinked_points':int(b.simultaneous_unlinked.sum()),
            'required_suppression_max':float(b.required_total_suppression.max())}
    def san(o):
        if isinstance(o,dict): return {k:san(v) for k,v in o.items()}
        if isinstance(o,list): return [san(v) for v in o]
        if isinstance(o,float) and not math.isfinite(o): return None
        return o
    (OUT/'stage3_metrics.json').write_text(json.dumps(san(metrics),indent=2)+'\n')
    print(json.dumps(san(metrics),indent=2))
if __name__=='__main__': main()
