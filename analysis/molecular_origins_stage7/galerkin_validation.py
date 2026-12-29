#!/usr/bin/env python3
import os,sys,json
import pandas as pd, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import model as m, galerkin as g
rows=[]
for gv,fac,name in [(.05,.5,'sw_g0.05_half'),(.05,1,'sw_g0.05_full'),(.178,.5,'sw_g0.178_half'),(.178,1,'sw_g0.178_full')]:
    lam=fac*m.lambda_roots(gv)['central']
    for Nc,Nv in [(1e8,24),(1e9,80)]:
        qs,_,_=g.solve_gal_spec(Nc,gv,lam,K=1,Nv=Nv)
        cond=m.conditional_slice(Nc,gv,lam)['QS']
        rows.append(dict(scenario=name,Nc=Nc,K=1,Nv=Nv,galerkin_QS=qs,
                         conditional_QS=cond,conditional_minus_galerkin=cond-qs))
# full-joint Galerkin beta at Nc=1e8 for full-root scenarios
for gv,name in [(.05,'sw_g0.05_full'),(.178,'sw_g0.178_full')]:
    lam=1.0*m.lambda_roots(gv)['central']; h=1e-3
    qp=g.solve_gal_spec(1e8*np.exp(h),gv,lam,K=1,Nv=24)[0]
    qm=g.solve_gal_spec(1e8*np.exp(-h),gv,lam,K=1,Nv=24)[0]
    q0=g.solve_gal_spec(1e8,gv,lam,K=1,Nv=24)[0]
    pm=m.p_moments(1e8); T0=pm['H']+pm['QW']+q0
    beta=((qp-qm)/(2*h))/T0
    rows.append(dict(scenario=name,Nc=1e8,K=1,Nv=24,galerkin_QS=q0,
                     conditional_QS=float('nan'),conditional_minus_galerkin=float('nan'),
                     galerkin_beta=beta))
pd.DataFrame(rows).to_csv(os.path.join(HERE,'stage7_galerkin_validation.tsv'),sep='\t',index=False,float_format='%.12g')
print(pd.DataFrame(rows).to_string(index=False))
