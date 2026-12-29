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
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad, IntegrationWarning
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


def _large_census_direct(g, lam):
    """Independent direct quadrature of the exact two-state flux-balance density.

    Used when eps=lambda/(a(r2-r1)) is not small (split-endpoint quadrature is
    ill-conditioned then).  Integrates the exact positive density
    rho(v) ~ exp(-lambda(G(v)-G(.5))) (1/F_+(v)-1/F_-(v)).
    """
    g=float(g); lam=float(lam); p=pstar()
    H=2.0*p*(1.0-p); QW=0.5*(1.0-p)**2
    if g<=0.0 or lam<=0.0:
        if g<=0.0: return H+QW+0.5*p*p
        st=static_fixed_point(g); return H+QW+2.0*p*p*st['v']*(1-st['v'])
    st=_reduced_setup(g); a=st['a']; c=st['c']; vlo=st['vlo']; vhi=st['vhi']
    Gp=st['Gp']; Gm=st['Gm']; G0=st['G0']
    def Fp(v): return a*v*(1.0-v)+c*(1.0-2.0*v)
    def Fm(v): return -a*v*(1.0-v)+c*(1.0-2.0*v)
    def logrho(v):
        d=1.0/Fp(v)-1.0/Fm(v)
        if not np.isfinite(d) or d<=0: return -1e300
        return -lam*(Gp(v)+Gm(v)-G0)+math.log(d)
    # Chebyshev-clustered probe grid plus centre
    uu=np.linspace(0.0,1.0,4001); uu=(1.0-np.cos(np.pi*uu))/2.0
    vg=vlo+(vhi-vlo)*uu[1:-1]
    lr=np.array([logrho(float(x)) for x in vg])
    im=int(np.argmax(lr)); mx=float(lr[im]); vmax=float(vg[im])
    # refine around global probe max; also check centre explicitly
    if logrho(0.5)>mx: mx=logrho(0.5); vmax=0.5
    try:
        span=max(0.02,0.1*(vhi-vlo))
        lo=max(vlo+1e-14,vmax-span); hi=min(vhi-1e-14,vmax+span)
        if hi>lo:
            res=minimize_scalar(lambda v:-logrho(float(v)),bounds=(lo,hi),method='bounded',
                                options={'xatol':1e-12})
            if -res.fun>mx: mx=float(-res.fun); vmax=float(res.x)
    except Exception:
        pass
    def rho(v):
        try:
            val=logrho(float(v))-mx
        except (ValueError, ZeroDivisionError, OverflowError):
            return 0.0
        return math.exp(val) if val>-745.0 else 0.0
    pts=sorted(set([vlo,vhi,0.5,max(vlo+1e-13,min(vhi-1e-13,vmax))]))
    Z=0.0; N=0.0
    for l,r0 in zip(pts[:-1],pts[1:]):
        if r0<=l: continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", IntegrationWarning)
            I,_=quad(rho,l,r0,epsabs=1e-13,epsrel=1e-9,limit=500)
            J,_=quad(lambda v:rho(v)*2.0*p*p*v*(1.0-v),l,r0,epsabs=1e-13,epsrel=1e-9,limit=500)
        Z+=I; N+=J
    return H+QW+N/Z


def large_census_limit(g, lam, n=128, return_parts=False):
    """Exact M->infinity stationary total diversity for reduced p* telegraph ODE."""
    g = float(g); lam = float(lam); p = pstar()
    H = 2.0 * p * (1.0 - p); QW = 0.5 * (1.0 - p) ** 2
    if g > 0.0 and lam > 0.0:
        _st = _reduced_setup(g)
        if lam / _st['ap'] > 0.05:
            return _large_census_direct(g, lam)
    if g <= 0.0 or lam <= 0.0:
        if g <= 0.0:
            return (H + QW + 0.5 * p * p) if return_parts else H + QW + 0.5 * p * p
        st = static_fixed_point(g)
        T = H + QW + 2.0 * p * p * st["v"] * (1.0 - st["v"])
        return (dict(total=T, QS=2.0*p*p*st['v']*(1-st['v']), p=p, H=H, QW=QW)) if return_parts else T
    st = _reduced_setup(g); a=st['a']; c=st['c']; r1=st['r1']; r2=st['r2']; vlo=st['vlo']; vhi=st['vhi']
    ap=st['ap']; Gp=st['Gp']; Gm=st['Gm']; G0=st['G0']
    Hh = 0.5 * (vhi - vlo)
    eps = lam / ap
    nodes, weights = _gl(n); yy = (nodes + 1.0) / 2.0; ww = weights / 2.0
    # evaluate log W relative to an arbitrary constant; then subtract max over all nodes
    def build(side):
        vv = (vhi - Hh * yy) if side == 0 else (vlo + Hh * yy)
        if side == 0:
            logW = -lam * (np.log(r2 - r1 - Hh * yy) / ap + np.array([Gm(float(v)) for v in vv]) - G0)
            Fm_v = -a * vv * (1.0 - vv) + c * (1.0 - 2.0 * vv)
            Fp_v = a * vv * (1.0 - vv) + c * (1.0 - 2.0 * vv)
            # S(x) = W*(1/(ap-a*x) - x/Fm(v)) ; positive
            logA = np.log(1.0 / (ap - a * Hh * yy) - (Hh * yy) / Fm_v)
            logS = logW + logA
            logW0 = -lam * (math.log(r2 - r1) / ap + Gm(vhi) - G0)
            logS0 = logW0 - math.log(ap)
            v0 = vhi
        else:
            logW = -lam * (np.log(r2 - r1 - Hh * yy) / ap + np.array([Gp(float(v)) for v in vv]) - G0)
            Fm_v = -a * vv * (1.0 - vv) + c * (1.0 - 2.0 * vv)
            Fp_v = a * vv * (1.0 - vv) + c * (1.0 - 2.0 * vv)
            logA = np.log(1.0 / (ap - a * Hh * yy) + (Hh * yy) / Fp_v)
            logS = logW + logA
            logW0 = -lam * (math.log(r2 - r1) / ap + Gp(vlo) - G0)
            logS0 = logW0 - math.log(ap)
            v0 = vlo
        return logS, logS0, vv
    bup = build(0); blo = build(1)
    mx = max(float(np.max(bup[0])), float(bup[1]), float(np.max(blo[0])), float(blo[1]))
    def eval_half(b, wfun):
        logS, logS0, vv = b
        S = np.exp(np.clip(logS - mx, -745, 700))
        S0 = math.exp(max(-745, min(700, logS0 - mx)))
        # weight on nodes
        if wfun == 0:
            w_nodes = np.ones_like(yy); w0 = 1.0
        else:
            w_nodes = 2.0 * p * p * vv * (1.0 - vv)
            w0 = 2.0 * p * p * b[2][0] * (1.0 - b[2][0]) if len(vv) else 0.0
            # b[2][0] is v at first node not endpoint; handle v0 separately below
        if wfun == 0:
            sw = S; sw0 = S0
        else:
            # at x=0 v=v0; compute exact limit w0 from side
            side0 = True if b is bup else False
            vv0 = vhi if side0 else vlo
            w0 = 2.0 * p * p * vv0 * (1.0 - vv0)
            sw = S * w_nodes; sw0 = S0 * w0
        # integral = Hh^eps [sw0/eps + int y^{eps-1}(sw-sw0) dy]
        corr = np.sum(ww * (yy ** eps) * ((sw - sw0) / np.maximum(yy, 1e-300)))
        hp = Hh ** eps
        return hp * (sw0 / eps + corr)
    Z = eval_half(bup, 0) + eval_half(blo, 0)
    N = eval_half(bup, 1) + eval_half(blo, 1)
    QS = N / Z
    T = H + QW + QS
    if return_parts:
        return dict(total=float(T), QS=float(QS), p=float(p), H=float(H), QW=float(QW),
                    vlo=float(vlo), vhi=float(vhi), eps=float(eps), Z=float(Z))
    return float(T)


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
