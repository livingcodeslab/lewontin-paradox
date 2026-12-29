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
# full-joint Galerkin beta (H+QW+QS) at Nc=1e8 for full-root scenarios
for gv,name in [(.05,'sw_g0.05_full'),(.178,'sw_g0.178_full')]:
    lam=1.0*m.lambda_roots(gv)['central']; h=1e-3
    betas={}
    for Nv in ([24,48,64] if gv==.178 else [24,48]):
        def Tg(x):
            Nc=1e8*np.exp(x); pm=m.p_moments(Nc)
            q=g.solve_gal_spec(Nc,gv,lam,K=1,Nv=Nv)[0]
            return pm['H']+pm['QW']+q
        T0=Tg(0.0); beta=((Tg(h)-Tg(-h))/(2*h))/T0; betas[Nv]=beta
        rows.append(dict(scenario=name,Nc=1e8,K=1,Nv=Nv,galerkin_QS=g.solve_gal_spec(1e8,gv,lam,K=1,Nv=Nv)[0],
                         conditional_QS=float('nan'),conditional_minus_galerkin=float('nan'),
                         galerkin_beta=beta,galerkin_beta_Nv64=betas.get(64,float('nan'))))
pd.DataFrame(rows).to_csv(os.path.join(HERE,'stage7_galerkin_validation.tsv'),sep='\t',index=False,float_format='%.12g')
print(pd.DataFrame(rows).to_string(index=False))
