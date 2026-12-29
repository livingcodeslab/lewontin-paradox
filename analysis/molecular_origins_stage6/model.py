#!/usr/bin/env python3
"""Stage 6 four-nucleotide focal copying with autonomous two-state sign switching.

Extension of Stage 5: b_AT=0, b_GC(t)=g*sigma(t), b[S,W]=+DELTA,
b[W,S]=-DELTA; sigma flips as a symmetric two-state Markov process at rate
lambda per generation.  Population state is x=(x_A,x_T,x_G,x_C); the sign is
shared by all copies at the site.  Calibrated constants U=7.87e-6,
MU=4.608702686559481e-9, DELTA=0.178, Ne=0.1 Nc, M=0.2 Nc.

Exact joint generator (continuous-time diffusion scaling) on (x,sigma):
  L_sigma f = sum_i [u(M_i(x,sigma)-x_i)+(mu/3)(1-4x_i)] df/dx_i
              + (1/(2M)) sum_ij x_i(delta_ij-x_j) d2f/(dx_i dx_j)
              + lambda (f(x,-sigma)-f(x,sigma)),
where M_i=x_i(1+2(B_sigma x)_i).  Exact LQ separation at alpha=0:
  LQ = 2mu/3-(1/M+8mu/3)Q
       +4U[g sigma q_S(x_C-x_G)+2 delta((1-p)q_S-p q_W)],
so the sign enters only through the correlation E[sigma q_S(x_C-x_G)];
switching terms cancel in LQ (Q is sign-independent), showing why averaging
the preference does not commute with solving the population dynamics.
Slow lambda->0 gives the static single_S limit; fast lambda->infinity gives
the averaged W/S-only limit to leading order (with O(1/lambda) corrections).

Large-census reduced model (p=p*, M->infinity): p* solves
  0=(2mu/3)(1-2p)+2u delta p(1-p),
and within-S frequency v=x_G/p follows the telegraph-driven ODE
  dv/dt = 2 u g sigma p* v(1-v) + (mu/(3 p*))(1-2v).
The exact stationary density on the support between the two stable fixed
points is obtained by quadrature of the two-state flux-balance solution
(see large_census_limit); this gives the limiting boundary lambda_max(g).
"""
from __future__ import annotations
import math, functools, importlib.util, warnings
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi, eval_jacobi
from scipy.linalg import solve as dense_solve
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad, IntegrationWarning
import mpmath as mp
from numpy.polynomial.legendre import leggauss

STAGE5 = Path(__file__).resolve().parents[1] / "molecular_origins_stage5"
_spec = importlib.util.spec_from_file_location("stage5_model_for_s6", STAGE5 / "model.py")
s5 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s5)

MU = s5.MU; U = s5.U; DELTA = s5.DELTA; S0 = s5.S0
NE_OVER_NC = s5.NE_OVER_NC
TARGET_LEVEL = s5.TARGET_LEVEL   # 0.01643
TARGET_BETA = s5.TARGET_BETA     # 0.1
BMAX = 0.5


def sign_value(s):
    if s in (1, "+", "pos", True): return 1
    if s in (-1, "-", "neg", False): return -1
    raise ValueError(s)


def flip_prob(lam):
    """One-generation flip probability of symmetric two-state CTMC rate lambda.

    For dP_+/dt=-lam P_+ + lam P_-, P_+(t)=(1+e^{-2 lam t})/2, hence
    P(flip over one generation)=(1-e^{-2 lam})/2.  This is NOT 1-e^{-lam}.
    """
    return 0.5 * (1.0 - math.exp(-2.0 * float(lam)))


def bias_matrix(g, sign=1, delta=DELTA):
    return s5.bias_matrix(0.0, float(g) * sign_value(sign), float(delta))


def copy_event_map(freqs, g, sign=1, delta=DELTA):
    return s5.copy_event_map(freqs, bias_matrix(g, sign, delta))


def map_step(freqs, g, sign=1, mu=MU, u=U, delta=DELTA):
    B = bias_matrix(g, sign, delta)
    x = np.asarray(freqs, float).reshape(-1)
    ev = s5.copy_event_map(x, B)
    gg = (1.0 - u) * x + u * ev
    out = (1.0 - 4.0 * mu / 3.0) * gg + mu / 3.0
    out = np.maximum(out, 0.0)
    return out / out.sum()


def class_H_exact(Nc):
    return s5.class_H_exact(float(Nc))


def ws_total_exact(Nc):
    return s5.class_H_exact(float(Nc)) + s5.class_Q_ws_exact(float(Nc))


def target(Nc):
    return float(TARGET_LEVEL)


@functools.lru_cache(maxsize=1)
def pstar():
    a = 2.0 * MU / 3.0
    return float(brentq(lambda p: a * (1.0 - 2.0 * p) + 2.0 * U * DELTA * p * (1.0 - p),
                        0.0, 1.0, xtol=1e-15, rtol=1e-14))


@functools.lru_cache(maxsize=1)
def high_limits():
    p = pstar(); H = 2.0 * p * (1.0 - p); QW = 0.5 * (1.0 - p) ** 2
    return dict(p=p, H=H, QW=QW, fast_total=H + QW + 0.5 * p * p,
                neutral_total=0.75)


def static_fixed_point(g):
    """Deterministic large-M fixed point for permanent +g (Stage 5 model)."""
    return s5.deterministic_fixed_point(0.0, float(g))


def slow_limit_total(g):
    return float(static_fixed_point(g)["total"])


_GL = {}


def _gl(n):
    if n not in _GL: _GL[n] = leggauss(n)
    return _GL[n]


def _reduced_setup(g):
    """Quadratic roots and stable fixed points of the reduced p* ODE."""
    p = pstar(); a = 2.0 * U * float(g) * p; c = MU / (3.0 * p)
    if g <= 0.0:
        return dict(a=0.0, c=c, p=p, r1=0.0, r2=1.0, vlo=0.0, vhi=1.0, ap=0.0, G0=0.0)
    A = -a; B = a - 2.0 * c; C = c
    r1, r2 = np.sort(np.roots([A, B, C]))
    r1 = float(r1); r2 = float(r2)
    vlo = 1.0 - r2; vhi = r2
    ap = a * (r2 - r1)
    s1 = float(1.0 - r2); s2 = float(1.0 - r1)
    def Gp(v):
        return (1.0 / (A * (r1 - r2))) * math.log(abs((v - r1) / (v - r2)))
    def Gm(v):
        return (1.0 / (a * (s1 - s2))) * math.log(abs((v - s1) / (v - s2)))
    G0 = Gp(0.5) + Gm(0.5)
    return dict(a=a, c=c, p=p, r1=r1, r2=r2, vlo=vlo, vhi=vhi, ap=ap,
                s1=s1, s2=s2, G0=G0, A=A, Gp=Gp, Gm=Gm)


def _large_census_small(g, lam, n=512):
    """Endpoint-factored Gauss-Legendre quadrature for small eps=lam/ap <= 1."""
    st=_reduced_setup(g); a=st['a'];c=st['c'];r1=st['r1'];r2=st['r2']
    vlo=st['vlo'];vhi=st['vhi'];ap=st['ap'];Gp=st['Gp'];Gm=st['Gm'];G0=st['G0'];p=pstar()
    H=2*p*(1-p);QW=0.5*(1-p)**2;eps=float(lam)/ap;Hh=0.5*(vhi-vlo)
    def Fp(v): return a*v*(1-v)+c*(1-2*v)
    def Fm(v): return -a*v*(1-v)+c*(1-2*v)
    def logS(side,x):
        if x<=0:
            if side==0: return -lam*(math.log(r2-r1)/ap+Gm(vhi)-G0)-math.log(ap)
            return -lam*(math.log(r2-r1)/ap+Gp(vlo)-G0)-math.log(ap)
        if side==0:
            v=vhi-x; A=1.0/(ap-a*x)-x/Fm(v)
            return -lam*(math.log(r2-r1-x)/ap+Gm(v)-G0)+math.log(A)
        v=vlo+x; A=1.0/(ap-a*x)+x/Fp(v)
        return -lam*(math.log(r2-r1-x)/ap+Gp(v)-G0)+math.log(A)
    ls0=[logS(0,0.0),logS(1,0.0)]
    nodes,weights=_gl(n); yy=(nodes+1.0)/2.0; ww=weights/2.0
    lss=[np.array([logS(side,float(Hh*y)) for y in yy]) for side in (0,1)]
    mx=max(ls0+[float(arr.max()) for arr in lss])
    Z=0.0; N=0.0
    for side in (0,1):
        ls=lss[side]; S0s=math.exp(max(-745.0,min(700.0,ls0[side]-mx)))
        R=np.exp(np.clip(ls-ls0[side],-700.0,700.0))
        corr=float(np.sum(ww*(yy**(eps-1.0))*(R-1.0)))
        Zp=(Hh**eps)*S0s*(1.0/eps+corr)
        if side==0:
            vv=vhi-Hh*yy; w0=2*p*p*vhi*(1-vhi)
        else:
            vv=vlo+Hh*yy; w0=2*p*p*vlo*(1-vlo)
        wv=2*p*p*vv*(1-vv)
        corrN=float(np.sum(ww*(yy**(eps-1.0))*(R*wv-w0)))
        Np=(Hh**eps)*S0s*(w0/eps+corrN)
        Z+=Zp; N+=Np
    return H+QW+N/Z


def _large_census_direct(g, lam):
    """Direct scaled-density quadrature of the zero-flux stationary density.

    Used for eps=lambda/ap>1 where the density vanishes at both support
    endpoints.  Integrates rho(v)=exp(-lambda*(Gp+Gm-G0))*(1/Fp-1/Fm) split
    at v=.5 and the numerically located mode.  Independent of the endpoint-
    factored Gauss-Legendre branch used for eps<=1.
    """
    st=_reduced_setup(g); a=st['a'];c=st['c'];r1=st['r1'];r2=st['r2']
    vlo=st['vlo'];vhi=st['vhi'];Gp=st['Gp'];Gm=st['Gm'];G0=st['G0'];p=pstar()
    H=2*p*(1-p);QW=0.5*(1-p)**2
    def Fp(v): return a*v*(1-v)+c*(1-2*v)
    def Fm(v): return -a*v*(1-v)+c*(1-2*v)
    def logrho(v):
        try:
            d=1.0/Fp(v)-1.0/Fm(v)
            if d<=0 or not np.isfinite(d): return -1e300
            return -lam*(Gp(v)+Gm(v)-G0)+math.log(d)
        except (ValueError,ZeroDivisionError,OverflowError):
            return -1e300
    uu=np.linspace(0.0,1.0,2001); uu=(1.0-np.cos(math.pi*uu))/2.0
    vg=vlo+(vhi-vlo)*uu[1:-1]
    lr=np.array([logrho(float(v)) for v in vg])
    i=int(lr.argmax()); mx=float(lr[i]); vm=float(vg[i])
    if logrho(0.5)>mx: mx=logrho(0.5); vm=0.5
    span=0.15*(vhi-vlo); lo=max(vlo+1e-13,vm-span); hi=min(vhi-1e-13,vm+span)
    try:
        res=minimize_scalar(lambda v:-logrho(float(v)),bounds=(lo,hi),method='bounded',
                            options={'xatol':1e-13})
        if -res.fun>mx: mx=float(-res.fun); vm=float(res.x)
    except Exception:
        pass
    def rho(v):
        val=logrho(float(v))-mx
        return math.exp(val) if val>-745.0 else 0.0
    pts=sorted(set([vlo,vhi,0.5,max(vlo+1e-14,min(vhi-1e-14,vm))]))
    Z=0.0; N=0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", IntegrationWarning)
        for l,r0 in zip(pts[:-1],pts[1:]):
            if r0<=l: continue
            I,_=quad(rho,l,r0,epsabs=1e-15,epsrel=1e-12,limit=500)
            J,_=quad(lambda v:rho(v)*2.0*p*p*v*(1.0-v),l,r0,epsabs=1e-15,epsrel=1e-12,limit=500)
            Z+=I; N+=J
    return H+QW+N/Z

@functools.lru_cache(maxsize=8192)
def _large_census_total_uncached(g, lam, n=512):
    st=_reduced_setup(g); eps=float(lam)/st['ap']
    if eps <= 1.0:
        return float(_large_census_small(g,lam,n=int(n)))
    return float(_large_census_direct(g,lam))


def _large_census_total(g, lam, n=512):
    return _large_census_total_uncached(float(g),float(lam),int(n))


def large_census_limit(g, lam, n=512, return_parts=False):
    """Exact M->infinity stationary total diversity for reduced p* telegraph ODE."""
    g=float(g); lam=float(lam); p=pstar(); H=2*p*(1-p); QW=0.5*(1-p)**2
    if g<=0.0 or lam<=0.0:
        if g<=0.0: T=H+QW+0.5*p*p
        else:
            st=static_fixed_point(g); T=H+QW+2*p*p*st['v']*(1-st['v'])
    else:
        T=_large_census_total(g,lam,n=int(n))
    if return_parts: return dict(total=float(T),p=float(p),H=float(H),QW=float(QW))
    return float(T)


@functools.lru_cache(maxsize=4096)
def reduced_p1_switching_Q(Nc, g, lam):
    """Stationary reduced p=1 two-state switching diffusion Q_S=2E[v(1-v)].

    Independent spectral reference for fixed p=1: Jacobi-polynomial moments
    of the coupled telegraph Fokker-Planck generator with neutral mutation
    c=MU/3, selection drift 2*U*g*sigma*v(1-v), diffusion v(1-v)/(2M),
    M=0.2*Nc, and switching lam.  Validated against Stage5 q_s_exact_1d in
    the slow-lambda limit and against the auditor's g=.05 x=6.88 points.
    Stable/converged for log10Nc <= 9.5; N increased by x region.
    """
    Nc=float(Nc); g=float(g); lam=float(lam)
    x=math.log10(Nc)
    if x<=8.501: N=32
    elif x<=9.001: N=64
    elif x<=9.501: N=128
    else:
        raise ValueError("reduced_p1_switching_Q only calibrated for log10Nc<=9.5")
    M=0.2*Nc; beta=2.0*M*MU/3.0; a=beta-1.0; A=2.0*U*g
    Nq=max(2*N+10,50)
    xx,w=roots_jacobi(Nq,a,a)
    P=np.empty((N+2,Nq)); P[0]=1.0
    for n in range(1,N+2): P[n]=eval_jacobi(n,a,a,xx)
    dPdx=np.zeros((N+2,Nq))
    for n in range(1,N+2):
        dPdx[n]=(n+2.0*a+1.0)/2.0*eval_jacobi(n-1,a+1.0,a+1.0,xx)
    norms=np.array([np.sum(w*P[n]*P[n]) for n in range(N+2)])
    L1=A*(1.0-xx*xx)/2.0*dPdx[:N+1]
    C1=(P*w)@L1.T/norms[:,None]
    C0=np.zeros((N+2,N+1))
    for n in range(N+1): C0[n,n]=-n*(n-1.0+2.0*beta)/(2.0*M)
    K=N+1
    L=np.zeros((2*K,2*K)); b=np.zeros(2*K); L[0,0]=1.0; b[0]=1.0
    for n in range(1,N+1):
        L[n,:K]=C0[:K,n]; L[n,K:]=C1[:K,n]
    for n in range(K):
        row=K+n; L[row,:K]=C1[:K,n]; L[row,K:]=C0[:K,n]; L[row,K+n]-=2.0*lam
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol=dense_solve(L,b,assume_a="gen")
    xm=sol[:K]; f=(1.0-xx*xx)/4.0
    cf=(P[:3]*w)@f/norms[:3]
    return float(2.0*(cf@xm[:3]))


def reduced_p1_switching_total(Nc, g, lam):
    return float(class_H_exact(float(Nc)) + reduced_p1_switching_Q(float(Nc),float(g),float(lam)))


def large_census_dloglam(g, lam, h=1e-3, n=128):
    lp = math.log(lam)
    return (large_census_limit(g, math.exp(lp + h), n=n)
            - large_census_limit(g, math.exp(lp - h), n=n)) / (2.0 * h)


@functools.lru_cache(maxsize=None)
def lambda_max(g, n=128):
    """Root large_census_limit(g,lambda)=TARGET_LEVEL; exact reduced limiting boundary."""
    g = float(g)
    if g <= 0:
        return float('nan')
    # bracket using reduced selection rate a
    a = 2.0 * U * g * pstar()
    lo = a * 1e-6; hi = a * 1.0
    flo = large_census_limit(g, lo, n=n) - TARGET_LEVEL
    fhi = large_census_limit(g, hi, n=n) - TARGET_LEVEL
    # expand if needed (defensive; physical regimes bracket)
    k = 0
    while flo > 0 and k < 30:
        lo *= 0.1; flo = large_census_limit(g, lo, n=n) - TARGET_LEVEL; k += 1
    k = 0
    while fhi < 0 and k < 30:
        hi *= 10.0; fhi = large_census_limit(g, hi, n=n) - TARGET_LEVEL; k += 1
    return float(brentq(lambda l: large_census_limit(g, l, n=n) - TARGET_LEVEL,
                        lo, hi, xtol=1e-18, rtol=1e-11))


def lambda_scan(g, factors, n=128):
    lm = lambda_max(g, n=n)
    rows = []
    for fac in factors:
        lam = float(fac) * lm
        T = large_census_limit(g, lam, n=n)
        d = large_census_dloglam(g, lam, n=n)
        rows.append(dict(g=float(g), lambda_factor=float(fac), lambda_rate=lam,
                         pi_total_lim=T, dT_dloglambda=d))
    return rows
