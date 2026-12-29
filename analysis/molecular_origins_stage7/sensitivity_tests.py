#!/usr/bin/env python3
import os,sys,math,json
import numpy as np, pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
rows=[]
Tinf=0.016; k=2.0
for name,A in [("above",1e-4),("below",-1e-4)]:
    def T(x): return Tinf + A*math.exp(-k*x)
    for x in [8.0,10.0,12.0]:
        h=1e-3; Tp=T(x+h);Tm=T(x-h);T0=T(x)
        beta_fd=((Tp-Tm)/(2*h*math.log(10)))/T0
        beta_true=(-k*A*math.exp(-k*x)/math.log(10))/T0
        eps=1e-8; beta_err=((Tp+eps-(Tm-eps))/(2*h*math.log(10)))/T0
        rows.append(dict(test="synthetic_curve",case=name,x=x,T_minus_limit=T0-Tinf,
                         beta_true=beta_true,beta_recovered=beta_fd,
                         beta_perturbed=beta_err,err=abs(beta_fd-beta_true)+abs(beta_err-beta_fd),
                         sign_ok=bool((beta_fd>0)==(A<0))))
def chain(theta):
    a=math.exp(theta); b=0.5; c=1.3
    Q=np.array([[-a-b,a,b],[0.4,-0.4-c,c],[0.7,0.2,-0.9]])
    A=Q.T.copy(); A[-1]=1.0; rhs=np.zeros(3); rhs[-1]=1.0
    return Q,np.linalg.solve(A,rhs)
th=0.3; eps=1e-5
Q0,pi0=chain(th); Qp,pip=chain(th+eps); Qm,pim=chain(th-eps)
dp_fd=(pip-pim)/(2*eps)
A=Q0.T.copy(); A[-1]=1.0; Ap=(Qp.T-Qm.T)/(2*eps); rd=-Ap@pi0; rd[-1]=0
dpi=np.linalg.solve(A,rd); err=float(np.max(np.abs(dpi-dp_fd)))
rows.append(dict(test="small_chain_sensitivity",case="3state_theta",x=1.0,
                 T_minus_limit=0.0,beta_true=float(dpi[0]),beta_recovered=float(dp_fd[0]),
                 beta_perturbed=float(dpi[0]),err=err,sign_ok=bool(dpi[0]*dp_fd[0]>0)))
pd.DataFrame(rows).to_csv(os.path.join(HERE,"stage7_sensitivity_tests.tsv"),sep="\t",index=False,float_format="%.12g")
assert all(r["sign_ok"] for r in rows)
assert rows[-1]["err"]<1e-6
print(pd.DataFrame(rows).to_string(index=False))
