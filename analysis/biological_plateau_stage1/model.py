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
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.integrate import quad, IntegrationWarning
import warnings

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
