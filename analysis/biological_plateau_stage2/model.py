#!/usr/bin/env python3
"""Generalized minimal four-base copying/plateau model for Stage 1 robustness.

Parameters: symmetric mutation mu, copying-event budget U, cross-class S-over-W
copying bias delta, within-S copying bias g, shared sign switching rate lambda,
Ne/Nc=0.1 (M=0.2 Nc).  Provides deterministic class equilibrium, high-census
static and switching limits, lambda thresholds and mutation-asymmetry matched
alternatives.  Adapted from the audited Stage 5/6 reduced formulas with all
three biological calibration parameters (mu,U,delta) explicit.
"""
from __future__ import annotations
import math
import warnings
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq, minimize_scalar, curve_fit
from scipy.integrate import quad, IntegrationWarning
from scipy.special import roots_genlaguerre, roots_hermitenorm, gammaln, roots_jacobi, eval_jacobi
from scipy.linalg import solve as dense_solve
import mpmath as mp


def _asym_S(a, k, nmax=5000):
    import mpmath as mp
    s = mp.mpf(1); term = mp.mpf(1)
    for n in range(1, nmax):
        term *= -((a - n) / n) * ((a + n - 1) / k)
        s += term
        if abs(term) < mp.mpf('1e-65') * abs(s):
            break
    return s

TARGET = 0.01643
BMAX = 0.5
_GL = {}

def _gl(n):
    if n not in _GL:
        from numpy.polynomial.legendre import leggauss
        _GL[n] = leggauss(n)
    return _GL[n]


class GeneralModel:
    def __init__(self, mu, U, delta, ne_over_nc=0.1):
        self.mu = float(mu); self.U = float(U); self.delta = float(delta)
        self.ne_over_nc = float(ne_over_nc)
        if self.mu <= 0 or self.U <= 0 or self.delta <= 0 or self.delta > BMAX:
            raise ValueError("mu,U>0 and 0<delta<=1/2 required")
        self._p = self._compute_pstar()

    def _compute_pstar(self):
        a = 2.0 * self.mu / 3.0
        s = 2.0 * self.U * self.delta
        return float(brentq(lambda p: s*p*(1-p) + a*(1-2*p), 0.0, 1.0,
                            xtol=1e-15, rtol=1e-14))

    @property
    def pstar(self):
        return self._p

    def H(self):
        p = self.pstar; return 2*p*(1-p)

    def QW_large(self):
        p = self.pstar; return 0.5*(1-p)**2

    def fast_total(self):
        p = self.pstar; return self.H() + self.QW_large() + 0.5*p*p

    def _static_v(self, g):
        p = self.pstar
        if g <= 0:
            return 0.5
        f = lambda v: (2.0*self.U*g*p*v*(1-v) +
                       (self.mu/(3.0*p))*(1-2*v))
        return float(brentq(f, 1e-15, 1-1e-15, xtol=1e-15, rtol=1e-14))

    def static_total(self, g):
        p = self.pstar; v = self._static_v(g)
        return float(2*p*(1-p) + 0.5*(1-p)**2 + 2*p*p*v*(1-v))

    def _reduced_setup(self, g):
        p = self.pstar
        a = 2.0 * self.U * float(g) * p
        c = self.mu / (3.0 * p)
        if g <= 0:
            return dict(a=0.0, c=c, p=p, r1=0.0, r2=1.0, vlo=0.0, vhi=1.0,
                        ap=0.0, G0=0.0, A=0.0,
                        Gp=lambda v: 0.0, Gm=lambda v: 0.0)
        A = -a; B = a - 2.0*c; C = c
        r1, r2 = np.sort(np.roots([A, B, C]))
        r1 = float(r1); r2 = float(r2)
        vlo = 1.0 - r2; vhi = r2
        ap = a * (r2 - r1)
        s1 = 1.0 - r2; s2 = 1.0 - r1
        def Gp(v):
            return (1.0/(A*(r1-r2))) * math.log(abs((v-r1)/(v-r2)))
        def Gm(v):
            return (1.0/(a*(s1-s2))) * math.log(abs((v-s1)/(v-s2)))
        G0 = Gp(0.5) + Gm(0.5)
        return dict(a=a,c=c,p=p,r1=r1,r2=r2,vlo=vlo,vhi=vhi,ap=ap,
                    s1=s1,s2=s2,G0=G0,A=A,Gp=Gp,Gm=Gm)

    def _large_small(self, g, lam, n=128):
        st = self._reduced_setup(g)
        a=st['a']; c=st['c']; r1=st['r1']; r2=st['r2']
        vlo=st['vlo']; vhi=st['vhi']; ap=st['ap']
        Gp=st['Gp']; Gm=st['Gm']; G0=st['G0']; p=self.pstar
        H=2*p*(1-p); QW=0.5*(1-p)**2; eps=float(lam)/ap; Hh=0.5*(vhi-vlo)
        def Fp(v): return a*v*(1-v)+c*(1-2*v)
        def Fm(v): return -a*v*(1-v)+c*(1-2*v)
        def logS(side,x):
            if x <= 0:
                if side == 0:
                    return -lam*(math.log(r2-r1)/ap+Gm(vhi)-G0)-math.log(ap)
                return -lam*(math.log(r2-r1)/ap+Gp(vlo)-G0)-math.log(ap)
            if side == 0:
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
            ls=lss[side]
            S0s=math.exp(max(-745.0,min(700.0,ls0[side]-mx)))
            R=np.exp(np.clip(ls-ls0[side],-700.0,700.0))
            corr=float(np.sum(ww*(yy**(eps-1.0))*(R-1.0)))
            Zp=(Hh**eps)*S0s*(1.0/eps+corr)
            if side == 0:
                vv=vhi-Hh*yy; w0=2*p*p*vhi*(1-vhi)
            else:
                vv=vlo+Hh*yy; w0=2*p*p*vlo*(1-vlo)
            wv=2*p*p*vv*(1-vv)
            corrN=float(np.sum(ww*(yy**(eps-1.0))*(R*wv-w0)))
            Np=(Hh**eps)*S0s*(w0/eps+corrN)
            Z+=Zp; N+=Np
        return H+QW+N/Z

    def _large_direct(self, g, lam):
        st=self._reduced_setup(g); a=st['a']; c=st['c']; r1=st['r1']; r2=st['r2']
        vlo=st['vlo']; vhi=st['vhi']; Gp=st['Gp']; Gm=st['Gm']; G0=st['G0']; p=self.pstar
        H=2*p*(1-p); QW=0.5*(1-p)**2
        def Fp(v): return a*v*(1-v)+c*(1-2*v)
        def Fm(v): return -a*v*(1-v)+c*(1-2*v)
        def logrho(v):
            try:
                d=1.0/Fp(v)-1.0/Fm(v)
                if d <= 0 or not np.isfinite(d): return -1e300
                return -lam*(Gp(v)+Gm(v)-G0)+math.log(d)
            except (ValueError, ZeroDivisionError, OverflowError):
                return -1e300
        uu=np.linspace(0,1,2001); uu=(1-np.cos(math.pi*uu))/2
        vg=vlo+(vhi-vlo)*uu[1:-1]
        lr=np.array([logrho(float(v)) for v in vg])
        i=int(lr.argmax()); mx=float(lr[i]); vm=float(vg[i])
        if logrho(0.5) > mx: mx=logrho(0.5); vm=0.5
        span=0.15*(vhi-vlo); lo=max(vlo+1e-13,vm-span); hi=min(vhi-1e-13,vm+span)
        try:
            res=minimize_scalar(lambda v:-logrho(float(v)),bounds=(lo,hi),
                                method='bounded',options={'xatol':1e-13})
            if -res.fun > mx: mx=float(-res.fun); vm=float(res.x)
        except Exception:
            pass
        def rho(v):
            val=logrho(float(v))-mx
            return math.exp(val) if val > -745.0 else 0.0
        pts=sorted(set([vlo,vhi,0.5,max(vlo+1e-14,min(vhi-1e-14,vm))]))
        Z=0.0; N=0.0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", IntegrationWarning)
            for l,r0 in zip(pts[:-1],pts[1:]):
                if r0 <= l: continue
                I,_=quad(rho,l,r0,epsabs=1e-15,epsrel=1e-12,limit=500)
                J,_=quad(lambda v:rho(v)*2*p*p*v*(1-v),l,r0,
                         epsabs=1e-15,epsrel=1e-12,limit=500)
                Z+=I; N+=J
        return H+QW+N/Z

    def large_census(self, g, lam, n=128):
        if g <= 0 or lam <= 0:
            if g <= 0: return self.fast_total()
            return self.static_total(g)
        st=self._reduced_setup(g); eps=float(lam)/st['ap']
        if eps <= 1.0:
            return float(self._large_small(g, lam, n=n))
        return float(self._large_direct(g, lam))

    def lambda_max(self, g, target=TARGET, n=128):
        st=self._reduced_setup(g)
        if self.static_total(g) >= target:
            return float('nan')
        lo = max(1e-18, st['ap']*1e-8)
        hi = st['ap']*2.0
        # ensure fast end above target
        while self.large_census(g,hi,n=n) < target and hi < st['ap']*1e4:
            hi *= 2.0
        return float(brentq(lambda l: self.large_census(g,l,n=n)-target,
                            lo, hi, xtol=1e-18, rtol=1e-12))


    # ------------------------------------------------------------------
    # Generalized finite-population stationary machinery
    # ------------------------------------------------------------------
    def p_quadrature(self, Nc, n_low=4, n_high=4):
        """Exact stationary p-marginal quadrature for generalized parameters."""
        Nc = float(Nc); M = 0.2 * Nc
        beta = 4.0 * M * self.mu / 3.0
        c = 4.0 * M * self.U * self.delta
        if beta <= 100.0:
            x, w = roots_genlaguerre(n_low, beta - 1.0)
            x = np.asarray(x, float); w = np.asarray(w, float)
            y = x
            p = 1.0 - y / c
            ok = (p > 0.0) & (p < 1.0) & (w > 0.0) & np.isfinite(w)
            y = y[ok]; p = p[ok]; w = w[ok]
            logfac = (beta - 1.0) * np.log(p)
            logw = np.log(w) + logfac
            logw -= np.max(logw)
            ww = np.exp(logw); ww /= ww.sum()
            return dict(p=p, w=ww, beta=beta, c=c,
                        method="genlaguerre", n=n_low)
        z, wh = roots_hermitenorm(n_high)
        z = np.asarray(z, float); wh = np.asarray(wh, float)
        y = beta + math.sqrt(beta) * z
        p = 1.0 - y / c
        ok = (y > 0.0) & (p > 0.0) & (p < 1.0) & np.isfinite(wh)
        y = y[ok]; p = p[ok]; z = z[ok]; wh = wh[ok]
        logpdf = (beta - 1.0) * np.log(y) - y - gammaln(beta)
        logfac = (beta - 1.0) * np.log(p)
        logw = np.log(np.clip(wh, 1e-300, None)) + logpdf + logfac + 0.5 * z * z
        logw -= np.max(logw)
        ww = np.exp(logw); ww /= ww.sum()
        return dict(p=p, w=ww, beta=beta, c=c, method="hermitenorm", n=n_high)

    def p_moments(self, Nc):
        """Exact H, QW and w^2 moments from high-order p-marginal quadrature.

        Uses 32/24-point quadrature as primary and 16/12 as a convergence
        diagnostic; H = 2 E[p(1-p)], QW = E[(1-p)^2] * alpha/(2 alpha+1),
        with alpha = 2 M mu / 3.
        """
        qhi = self.p_quadrature(Nc, n_low=32, n_high=24)
        qlo = self.p_quadrature(Nc, n_low=16, n_high=12)
        p = qhi["p"]; w = qhi["w"]; p0 = qlo["p"]; w0 = qlo["w"]
        H = float(np.sum(w * 2.0 * p * (1.0 - p)))
        H_lo = float(np.sum(w0 * 2.0 * p0 * (1.0 - p0)))
        Ew2 = float(np.sum(w * (1.0 - p) ** 2))
        Ew2_lo = float(np.sum(w0 * (1.0 - p0) ** 2))
        alpha = qhi["beta"] / 2.0
        qid = alpha / (2.0 * alpha + 1.0)
        QW = Ew2 * qid
        QW_lo = Ew2_lo * qid
        return dict(H=H, QW=QW, qid=qid, Ew2=Ew2, Ew2_lo=Ew2_lo,
                    H_quad=H, H_quad_err=abs(H - H_lo),
                    QW_quad_err=abs(QW - QW_lo),
                    p_mean=float(np.sum(w * p)), beta=float(qhi["beta"]),
                    c=float(qhi["c"]), method=qhi["method"])

    def mutation_only_background(self, Nc, p_bg):
        """Exact finite-pop mutation-only background at class frequency p_bg.

        Explicit parent-independent asymmetric mutation process: for target
        bases i, the mutation rate into i from any other base is
            theta_S = 2 mu/3 * p_bg      (for G and C),
            theta_W = 2 mu/3 * (1-p_bg)  (for A and T).
        Thus total target mutation rate is 4mu/3 and the class drift is
            (2mu/3)(1 + eta - 2p), eta = 2 p_bg - 1,
        whose zero is p_bg.  With M=0.2 Nc the four-allele diffusion has
        stationary Dirichlet(alpha_W,alpha_W,alpha_S,alpha_S), where
            alpha_S = 2 M theta_S = (4 M mu/3) p_bg,
            alpha_W = 2 M theta_W = (4 M mu/3)(1-p_bg).
        Hence class frequency p=x_G+x_C is Beta(2 alpha_S,2 alpha_W) and,
        conditional on p, each within-class two-allele frequency is
        Beta(alpha_class,alpha_class).  The within-S and within-W neutral
        diversity factors therefore differ when p_bg != 1/2:
            qid_S = alpha_S/(2 alpha_S + 1),
            qid_W = alpha_W/(2 alpha_W + 1).
        """
        Nc = float(Nc); p_bg = float(p_bg)
        if not (0.0 <= p_bg <= 1.0):
            raise ValueError("p_bg must be in [0,1]")
        M = 0.2 * Nc
        beta = 4.0 * M * self.mu / 3.0
        alpha_S = beta * p_bg
        alpha_W = beta * (1.0 - p_bg)
        A = 2.0 * alpha_S
        B = 2.0 * alpha_W
        denom = (A + B) * (A + B + 1.0)
        H = 0.0 if (A <= 0.0 or B <= 0.0) else 2.0 * A * B / denom
        qid_S = alpha_S / (2.0 * alpha_S + 1.0)
        qid_W = alpha_W / (2.0 * alpha_W + 1.0)
        E_p2 = 0.0 if A <= 0.0 else A * (A + 1.0) / denom
        E_w2 = 0.0 if B <= 0.0 else B * (B + 1.0) / denom
        QW = qid_W * E_w2
        QS = qid_S * E_p2
        T = H + QS + QW
        return dict(T=float(T), H=float(H), QW=float(QW), QS=float(QS),
                    qid_S=float(qid_S), qid_W=float(qid_W),
                    qid=float(0.5 * (qid_S + qid_W)),
                    beta_param=float(beta), eta=float(2.0 * p_bg - 1.0),
                    alpha_S=float(alpha_S), alpha_W=float(alpha_W))

    def mutation_only_background_beta(self, Nc, p_bg):
        """Central finite-difference stationary beta for mutation-only background."""
        Nc = float(Nc); h1 = 1.0e-3; h2 = 5.0e-4
        def b(h):
            T0 = self.mutation_only_background(Nc, p_bg)["T"]
            Tp = self.mutation_only_background(Nc * math.exp(h), p_bg)["T"]
            Tm = self.mutation_only_background(Nc * math.exp(-h), p_bg)["T"]
            return ((Tp - Tm) / (2.0 * h)) / T0
        b1 = b(h1); b2 = b(h2)
        return float(b1), float(abs(b1 - b2) + 1e-13)


    def mutation_only_background_vec(self, Nc, p_bg):
        """Vectorized exact finite-pop mutation-only background."""
        Nc = np.asarray(Nc, float); p = float(p_bg)
        beta = 4.0 * (0.2 * Nc) * self.mu / 3.0
        alpha_S = beta * p; alpha_W = beta * (1.0 - p)
        A = 2.0 * alpha_S; B = 2.0 * alpha_W
        denom = (A + B) * (A + B + 1.0)
        H = np.where((A <= 0.0) | (B <= 0.0), 0.0, 2.0 * A * B / denom)
        qid_S = alpha_S / (2.0 * alpha_S + 1.0)
        qid_W = alpha_W / (2.0 * alpha_W + 1.0)
        E_p2 = np.where(A <= 0.0, 0.0, A * (A + 1.0) / denom)
        E_w2 = np.where(B <= 0.0, 0.0, B * (B + 1.0) / denom)
        QW = qid_W * E_w2; QS = qid_S * E_p2
        return dict(T=H + QW + QS, H=H, QW=QW, QS=QS,
                    qid_S=qid_S, qid_W=qid_W, beta_param=beta)

    def mutation_only_background_beta_vec(self, Nc, p_bg, h=5.0e-4):
        """Vectorized central log-census sensitivity of background T."""
        Nc = np.asarray(Nc, float)
        T0 = self.mutation_only_background_vec(Nc, p_bg)["T"]
        Tp = self.mutation_only_background_vec(Nc * math.exp(h), p_bg)["T"]
        Tm = self.mutation_only_background_vec(Nc * math.exp(-h), p_bg)["T"]
        beta = ((Tp - Tm) / (2.0 * h)) / T0
        return beta

    def q_s_exact_1d(self, M, gamma):
        """Exact fixed-p=1 two-allele within-S diversity for generalized mu,U."""
        M = float(M); gamma = float(gamma)
        b0 = 2.0 * M * self.mu / 3.0
        if gamma == 0.0:
            return float(b0 / (2.0 * b0 + 1.0))
        a2k = (b0 * b0) / max(4.0 * M * self.U * abs(gamma), 1e-300)
        mp.mp.dps = max(120, int(3.0 * a2k / math.log(10.0)) + 120)
        b = mp.mpf(2) * mp.mpf(M) * mp.mpf(self.mu) / 3
        k = 4 * mp.mpf(M) * mp.mpf(self.U) * mp.mpf(abs(gamma))
        if k < 5000:
            Z = mp.hyp1f1(b, 2 * b, k)
            Z2 = mp.hyp1f1(b + 1, 2 * b + 2, k)
            return float((b / (2 * b + 1)) * Z2 / Z)
        S1 = _asym_S(b, k); S2 = _asym_S(b + 1, k)
        return float(2 * (b / k) * S2 / S1)

    def build_grid(self, Nc, g, lam, p=1.0, Nseg=80):
        M = 0.2 * Nc
        a = 2.0 * self.U * g * p
        c = self.mu / (3.0 * p)
        if g > 0:
            roots = np.sort(np.roots([-a, a - 2.0 * c, c]))
            r1, r2 = map(float, roots)
            vlo = 1.0 - r2; vhi = r2
        else:
            vlo, vhi = 0.0, 1.0
        Fp = abs(a * (r2 - r1)) if g > 0 else abs(2.0 * c)
        delta = math.sqrt(max(vlo * (1.0 - vlo), 1e-12) /
                          (M * p * max(Fp, 1e-30))) if Fp > 0 else 0.01
        def seg(x0, x1, N, target_end):
            L = x1 - x0
            target = max(delta / 20.0, 1e-10)
            if target >= L / N:
                return np.linspace(x0, x1, N + 1)
            lo, hi = 1e-12, 2.0
            for _ in range(90):
                mid = 0.5 * (lo + hi)
                if mid * N > 500:
                    val = float("inf")
                else:
                    val = target * math.expm1(mid * N) / math.expm1(mid)
                if val < L:
                    lo = mid
                else:
                    hi = mid
            aa = 0.5 * (lo + hi)
            h = target * np.exp(aa * np.arange(N, dtype=float))
            h *= L / h.sum()
            if target_end == "left":
                return x0 + np.concatenate([[0.0], np.cumsum(h)])
            h = h[::-1]
            return x0 + np.concatenate([[0.0], np.cumsum(h)])
        e1 = seg(0.0, vlo, Nseg, "right") if vlo > 0 else np.array([0.0])
        e2 = seg(vlo, 0.5, Nseg, "left")
        e3 = seg(0.5, vhi, Nseg, "right")
        e4 = seg(vhi, 1.0, Nseg, "left") if vhi < 1 else np.array([1.0])
        edges = np.unique(np.concatenate([e1, e2, e3, e4]))
        return edges, vlo, vhi, delta

    def _assemble_fixed_p(self, Nc, g, lam, p, edges, M_override=None, raw=False):
        """Vectorized row-scaled stationary telegraph FV matrix."""
        M = 0.2 * Nc if M_override is None else float(M_override)
        Nv = len(edges) - 1
        cent = 0.5 * (edges[:-1] + edges[1:])
        hcell = edges[1:] - edges[:-1]
        xf = edges[1:-1]; xL = cent[:-1]; xR = cent[1:]
        hf = xR - xL
        D = xf * (1.0 - xf) / (2.0 * M * p)
        Dp = (1.0 - 2.0 * xf) / (2.0 * M * p)
        vv = xf * (1.0 - xf)
        CLs = []; CRs = []
        for sgn in (1.0, -1.0):
            b = 2.0 * self.U * g * p * sgn * vv + self.mu / (3.0 * p) * (1.0 - 2.0 * xf)
            cx = b - Dp
            ca = np.zeros_like(cx); cb = np.zeros_like(cx)
            m0 = D <= 0
            ca[m0] = np.where(cx[m0] >= 0, cx[m0], 0.0)
            cb[m0] = np.where(cx[m0] >= 0, 0.0, cx[m0])
            mD = ~m0
            lm = np.zeros_like(cx)
            np.divide(cx * hf, D, out=lm, where=mD)
            ms = mD & (np.abs(lm) < 1e-14)
            ca[ms] = D[ms] / hf[ms] + cx[ms] / 2.0
            cb[ms] = -D[ms] / hf[ms] + cx[ms] / 2.0
            mp_ = mD & (lm >= 1e-14)
            e = np.zeros_like(cx)
            idx = mp_ & (lm < 700.0)
            e[idx] = np.exp(-lm[idx])
            den = 1.0 - e
            ca[mp_] = cx[mp_] / den[mp_]
            cb[mp_] = -cx[mp_] * e[mp_] / den[mp_]
            mn = mD & (lm <= -1e-14)
            e2 = np.zeros_like(cx)
            idx2 = mn & (lm > -700.0)
            e2[idx2] = np.exp(lm[idx2])
            den2 = e2 - 1.0
            ca[mn] = cx[mn] * e2[mn] / den2[mn]
            cb[mn] = -cx[mn] / den2[mn]
            CLs.append(ca); CRs.append(cb)
        rows = []; cols = []; data = []
        fidx = np.arange(Nv - 1)
        for si in (0, 1):
            left = si * Nv + fidx
            right = left + 1
            cl = CLs[si]; cr = CRs[si]
            rows += [left, left, right, right]
            cols += [left, right, left, right]
            data += [-cl, -cr, cl, cr]
        jidx = np.arange(Nv)
        row0 = jidx; row1 = Nv + jidx
        for row, col, val in [
            (row0, row0, -lam * hcell), (row0, row1, lam * hcell),
            (row1, row1, -lam * hcell), (row1, row0, lam * hcell),
        ]:
            rows.append(row); cols.append(col); data.append(val)
        rows = np.concatenate(rows); cols = np.concatenate(cols); data = np.concatenate(data)
        A = sparse.csr_matrix((data, (rows, cols)), shape=(2 * Nv, 2 * Nv))
        mx = np.zeros(2 * Nv)
        np.maximum.at(mx, A.indices, np.abs(A.data))
        mx[(~np.isfinite(mx)) | (mx == 0)] = 1.0
        if raw:
            return A, mx, Nv, cent
        A = sparse.diags(1.0 / mx) @ A
        return A, Nv, cent

    def solve_fixed_p(self, Nc, g, lam, p=1.0, Nseg=160, return_derivative=False):
        edges, vlo, vhi, delta = self.build_grid(Nc, g, lam, p=p, Nseg=Nseg)
        A, Nv, cent = self._assemble_fixed_p(Nc, g, lam, p, edges)
        h = edges[1:] - edges[:-1]
        def finish(mat):
            mat = mat.tolil()
            row = 2 * Nv - 1; mat[row, :] = 0
            for j in range(Nv):
                mat[row, j] = 1.0; mat[row, Nv + j] = 1.0
            rhs = np.zeros(2 * Nv); rhs[row] = 1.0
            sol = spsolve(mat.tocsr(), rhs)
            q = sol.reshape(2, Nv)
            Z = float(np.sum(q.sum(axis=0) * h))
            Q = float(2.0 * np.sum(q.sum(axis=0) * cent * (1.0 - cent) * h) / Z)
            return Q, Z, float(q.min()), q
        Q, Z, qmin, q = finish(A)
        out = dict(Q=Q, Z=Z, qmin=qmin, Nv=Nv, delta=delta)
        if return_derivative:
            M0 = 0.2 * float(Nc); eps = 1e-5
            Araw, mx, _, _ = self._assemble_fixed_p(Nc, g, lam, p, edges, M_override=M0, raw=True)
            Ap_raw, mxp, _, _ = self._assemble_fixed_p(Nc, g, lam, p, edges,
                                                        M_override=M0 * math.exp(eps), raw=True)
            Am_raw, mxm, _, _ = self._assemble_fixed_p(Nc, g, lam, p, edges,
                                                        M_override=M0 * math.exp(-eps), raw=True)
            Sp = sparse.diags(1.0 / mxp); Sm = sparse.diags(1.0 / mxm)
            Ad = (Sp @ Ap_raw - Sm @ Am_raw) / (2.0 * eps)
            Ad = Ad.tolil(); Ad[2 * Nv - 1, :] = 0
            rhs_d = -Ad.tocsr() @ q.reshape(-1)
            B = A.tolil(); B[2 * Nv - 1, :] = 0
            for j in range(Nv):
                B[2 * Nv - 1, j] = 1.0; B[2 * Nv - 1, Nv + j] = 1.0
            rhs_d[2 * Nv - 1] = 0.0
            qd = spsolve(B.tocsr(), rhs_d).reshape(2, Nv)
            Zdot = float(np.sum(qd.sum(axis=0) * h))
            Qdot_num = float(2.0 * np.sum(qd.sum(axis=0) * cent * (1.0 - cent) * h))
            out["dQ_dlogNc"] = float(Qdot_num / Z - Q * Zdot / Z)
            out["dQ_dlogNc_masscheck"] = Zdot
        return out

    def fixed_p_Q_high(self, Nc, g, lam, Nseg=16384, error_floor=1.0e-6):
        """High-census fixed-p Q from a 16,384-segment FV solve.

        The previous power-law fit over Nseg 512..8192 was not in its
        asymptotic regime and returned finest-grid-biased values up to ~5e-7
        above the converged Q.  A single 16,384-segment solve removes most of
        that bias; an explicit conservative floor accounts for residual
        convergence and the independent Jacobi moment-recurrence check.
        """
        r = self.solve_fixed_p(Nc, g, lam, p=1.0, Nseg=int(Nseg))
        return dict(Q=float(r["Q"]), Q_16384=float(r["Q"]),
                    trunc=float(max(error_floor, 2.0e-8)),
                    qexp=0.0, resid=0.0, qmin=float(r["qmin"]),
                    Ns=[int(Nseg)])


    def fit_fixed_p_cheb(self, Nc, g, lam, sorted_levels=(512, 1024, 2048, 4096, 8192)):
        Ns = np.array(sorted_levels, float); ys = []; qmins = []
        for n in sorted_levels:
            r = self.solve_fixed_p(Nc, g, lam, p=1.0, Nseg=n)
            ys.append(r["Q"]); qmins.append(r["qmin"])
        ys = np.asarray(ys, float)
        def f(N, c, a, q):
            base = N / 1e3
            return c + a * base ** (-q)
        popt, _ = curve_fit(f, Ns, ys, p0=[ys[-1], ys[0] - ys[-1], 1.4],
                            bounds=([-np.inf, -np.inf, 0.2], [np.inf, np.inf, 5.0]),
                            maxfev=200000)
        c, a, q = map(float, popt)
        resid = float(np.max(np.abs(f(Ns, *popt) - ys)))
        alts = [c]
        for k in (1, 2):
            if len(Ns) - k >= 3:
                try:
                    pk, _ = curve_fit(f, Ns[k:], ys[k:],
                                      p0=[ys[-1], ys[0] - ys[-1], 1.4],
                                      bounds=([-np.inf, -np.inf, 0.2], [np.inf, np.inf, 5.0]),
                                      maxfev=200000)
                    alts.append(float(pk[0]))
                except Exception:
                    pass
        trunc = max(resid, max(abs(x - c) for x in alts), 2e-8)
        return dict(Q=c, Q_last=float(ys[-1]), trunc=trunc, qexp=q,
                    resid=resid, fit_spread=max(abs(x - c) for x in alts),
                    qmin=float(min(qmins)), Ns=list(sorted_levels))

    def reduced_p1_switching_Q_fixed(self, Nc, g, lam, N=None):
        Nc = float(Nc); g = float(g); lam = float(lam)
        if N is None:
            N = 160
        N = int(N)
        M = 0.2 * Nc; beta = 2.0 * M * self.mu / 3.0; a = beta - 1.0
        A = 2.0 * self.U * g
        Nq = max(2 * N + 10, 50)
        xx, w = roots_jacobi(Nq, a, a)
        P = np.empty((N + 2, Nq)); P[0] = 1.0
        for n in range(1, N + 2):
            P[n] = eval_jacobi(n, a, a, xx)
        dPdx = np.zeros((N + 2, Nq))
        for n in range(1, N + 2):
            dPdx[n] = (n + 2.0 * a + 1.0) / 2.0 * eval_jacobi(n - 1, a + 1.0, a + 1.0, xx)
        norms = np.array([np.sum(w * P[n] * P[n]) for n in range(N + 2)])
        L1 = A * (1.0 - xx * xx) / 2.0 * dPdx[:N + 1]
        C1 = (P * w) @ L1.T / norms[:, None]
        C0 = np.zeros((N + 2, N + 1))
        for n in range(N + 1):
            C0[n, n] = -n * (n - 1.0 + 2.0 * beta) / (2.0 * M)
        K = N + 1
        L = np.zeros((2 * K, 2 * K)); rhs = np.zeros(2 * K)
        L[0, 0] = 1.0; rhs[0] = 1.0
        for n in range(1, N + 1):
            L[n, :K] = C0[:K, n]; L[n, K:] = C1[:K, n]
        for n in range(K):
            row = K + n
            L[row, :K] = C1[:K, n]; L[row, K:] = C0[:K, n]
            L[row, K + n] -= 2.0 * lam
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = dense_solve(L, rhs, assume_a="gen")
        xm = sol[:K]; f = (1.0 - xx * xx) / 4.0
        cf = (P[:3] * w) @ f / norms[:3]
        return float(2.0 * (cf @ xm[:3]))

    def conditional_slice(self, Nc, g, lam, n_quad=None):
        Nc = float(Nc)
        pm = self.p_moments(Nc)
        if g == 0.0:
            T = float(pm["H"] + pm["qid"] * (1.0 - pm["H"]))
            return dict(T=T, H=pm["H"], QW=pm["QW"], QS=T - pm["H"] - pm["QW"],
                        trunc=8e-7, qmin=0.0, qexp=0.0, p_nodes=1,
                        p_quad="exact_ws")
        if n_quad is not None:
            _nl, _nh = n_quad, max(4, n_quad // 2)
        else:
            _nl, _nh = 4, 4
        pq = self.p_quadrature(Nc, n_low=_nl, n_high=_nh)
        pvals = pq["p"]; wts = pq["w"]
        if lam == 0.0:
            QS = 0.0
            for pp, ww in zip(pvals, wts):
                Q = float(self.q_s_exact_1d(0.2 * Nc, g * pp * pp))
                QS += ww * pp * pp * Q
            return dict(T=pm["H"] + pm["QW"] + QS, H=pm["H"], QW=pm["QW"], QS=QS,
                        trunc=0.0, qmin=0.0, qexp=1.0, p_nodes=len(pvals),
                        p_quad="exact_static")
        QS = 0.0; trunc_sum = 0.0; qmin_min = 0.0; qexp_max = 0.0
        for pp, ww in zip(pvals, wts):
            if Nc <= 10.0 ** 9.5:
                Q = float(self.reduced_p1_switching_Q_fixed(Nc, g * pp * pp, lam * pp))
                tr = 0.0; qmin = 0.0; qe = 0.0
            else:
                r = self.fit_fixed_p_cheb(Nc, g * pp * pp, lam * pp)
                Q = r["Q"]; tr = r["trunc"]; qmin = r["qmin"]; qe = r["qexp"]
            QS += ww * pp * pp * Q
            trunc_sum += ww * pp * pp * tr
            qmin_min = min(qmin_min, qmin)
            qexp_max = max(qexp_max, qe)
        T = pm["H"] + pm["QW"] + QS
        return dict(T=T, H=pm["H"], QW=pm["QW"], QS=QS, trunc=float(trunc_sum),
                    qmin=float(qmin_min), qexp=float(qexp_max),
                    p_nodes=len(pvals), p_quad=pq["method"])

    def lambda_roots(self, g, nlist=(128, 256, 512, 2048)):
        vals = {int(n): float(self.lambda_max(g, n=int(n))) for n in nlist}
        finite = [v for v in vals.values() if np.isfinite(v)]
        if not finite:
            return dict(**{f"n{n}": vals[int(n)] for n in nlist},
                        central=float('nan'), halfrange=float('nan'),
                        rel_halfrange=float('nan'))
        lo = min(finite); hi = max(finite)
        central = 0.5 * (lo + hi); half = 0.5 * (hi - lo)
        return dict(**{f"n{n}": vals[int(n)] for n in nlist},
                    central=float(central), halfrange=float(half),
                    rel_halfrange=float(half / central) if central > 0 else float('nan'))

    def mutation_asymmetry_eta_for_p(self, p):
        """Class mutation asymmetry parameter eta matching class drift balance.

        Mutation class drift = (2 mu/3)[1 + eta - 2p] around symmetric JC;
        copying class drift = 2 U delta p(1-p).  Returns required eta.
        """
        return float(2*p - 1 - (3.0*self.U*self.delta/self.mu)*p*(1-p))

    def mutation_only_high_M_total(self, p):
        """High-census total with no within-class copying bias, at class freq p."""
        H=2*p*(1-p); QW=0.5*(1-p)**2; QS=0.5*p*p
        return H+QW+QS


# ----------------------------------------------------------------------
# Coherent conditional-slice coupling-envelope propagation
# ----------------------------------------------------------------------
E_COUPLING = 3.0e-6
E_COUPLING_SLOPE_DEX = 1.0e-6


def coherent_bounds(T, beta, eT_base, e_beta_base, scale,
                    coupling=E_COUPLING, coupling_slope_dex=E_COUPLING_SLOPE_DEX):
    """Conservative T and beta bounds under a coherent coupling perturbation.

    The conditional-slice transfer allows both a value perturbation
        |Delta T(x)| <= scale * coupling
    and a log10-census slope perturbation
        |d Delta T / d log10 Nc| <= scale * coupling_slope_dex.
    Non-coupling value and beta half-widths are ``eT_base`` and
    ``e_beta_base``.  Beta is bounded by propagating T in the denominator
    as an interval, not by evaluating its uncertainty at nominal T.  All
    non-coupling numerator corners are combined conservatively, then the
    coupling derivative allowance is added in natural-log units
    (coupling_slope_dex / ln 10).  This is a conservative interval
    propagation, not a calibrated confidence bound.
    """
    T = np.asarray(T, float); beta = np.asarray(beta, float)
    eT = np.asarray(eT_base, float); eB = np.asarray(e_beta_base, float)
    A = float(scale) * float(coupling)
    D = float(scale) * float(coupling_slope_dex) / math.log(10.0)
    T0_lo = T - eT; T0_hi = T + eT
    B0_lo = beta - eB; B0_hi = beta + eB
    prod_lo = np.minimum.reduce([T0_lo * B0_lo, T0_lo * B0_hi,
                                 T0_hi * B0_lo, T0_hi * B0_hi])
    prod_hi = np.maximum.reduce([T0_lo * B0_lo, T0_lo * B0_hi,
                                 T0_hi * B0_lo, T0_hi * B0_hi])
    Nlo = prod_lo - D; Nhi = prod_hi + D
    Tlo = T0_lo - A; Thi = T0_hi + A
    rlo = np.full_like(T, -np.inf, dtype=float)
    rhi = np.full_like(T, np.inf, dtype=float)
    pos = Tlo > 0.0
    if np.any(pos):
        vals = np.vstack([Nlo[pos] / Tlo[pos], Nlo[pos] / Thi[pos],
                          Nhi[pos] / Tlo[pos], Nhi[pos] / Thi[pos]])
        rlo[pos] = np.min(vals, axis=0)
        rhi[pos] = np.max(vals, axis=0)
    neg = ~pos
    if np.any(neg):
        nlo = Nlo[neg]; nhi = Nhi[neg]; thi = Thi[neg]
        # On T -> 0+, N/T is unbounded unless N is exactly zero on one side.
        pos_n = nlo > 0.0
        neg_n = nhi < 0.0
        zero_n = ~(pos_n | neg_n)
        lo = np.full_like(nlo, -np.inf); hi = np.full_like(nlo, np.inf)
        if np.any(pos_n):
            lo[pos_n] = nlo[pos_n] / thi[pos_n]
            hi[pos_n] = np.inf
        if np.any(neg_n):
            lo[neg_n] = -np.inf
            hi[neg_n] = nhi[neg_n] / thi[neg_n]
        if np.any(zero_n):
            lo[zero_n] = -np.inf; hi[zero_n] = np.inf
        rlo[neg] = lo; rhi[neg] = hi
    return dict(Tlo=Tlo, Thi=Thi, beta_lo=rlo, beta_hi=rhi,
                A=A, D=D)
