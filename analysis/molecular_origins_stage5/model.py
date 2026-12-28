#!/usr/bin/env python3
"""Stage 5 focal four-nucleotide within-class discrimination model.

Four focal bases: A=0, T=1, G=2, C=3; W={A,T}, S={G,C}.  Ordered donor/recipient
copying probability q(a,r)=1/2+b_ar with antisymmetric b_ra=-b_ar and
|b_ar|<=1/2.  The calibrated S-over-W preference is b[S,W]=+DELTA=0.178
(b[W,S]=-DELTA).  Within-class preferences are b[A,T]=b_AT=alpha and
b[G,C]=b_GC=gamma (antisymmetric partners fixed).

For a focal-only copy event, the expected post-event map is exact:
    M_i(x) = x_i * (1 + 2 * sum_j b_ij x_j).
The one-generation deterministic map is g=(1-U)x+U M(x), followed by
symmetric JC mutation (mu/3 to each other base) and multinomial WF sampling.
The first-order drift is 2U x_i (B x)_i + (mu/3)(1-4x_i).

Key exact separation (derived in report):
  * Class frequency p=x_G+x_C obeys an autonomous Stage 2/4 class diffusion
    independent of alpha,gamma; hence pi_ch = 2E[p(1-p)] is identical to the
    Stage 4 focal W/S-only control for every alpha,gamma.
  * For q_W=x_A x_T and q_S=x_G x_C, Q=2(q_W+q_S), the exact diffusion
    generator gives
      LQ = 2mu/3 - (1/M + 8mu/3)Q
           + 4U[ alpha q_W(x_T-x_A) + gamma q_S(x_C-x_G)
                  + 2 delta ((1-p)q_S - p q_W) ].
    Therefore at stationarity
      (1/M+8mu/3)E[Q] = 2mu/3 + 4U[alpha E(q_W(x_T-x_A))
                         + gamma E(q_S(x_C-x_G))
                         + 2delta E((1-p)q_S - p q_W)].
  * A<->T swaps alpha sign and leaves Q unchanged; G<->C swaps gamma sign and
    leaves Q unchanged.  Event-wise reverse-complement orientation averaging
    gives b_AT_eff=b_GC_eff=0 (W/S-only limit), whereas persistent opposite-sign
    site preferences preserve Q evaluated at |alpha|,|gamma| and must average
    within-site diversity, not pool allele frequencies.

Calibrated constants are retained from Stage 2-4:
MU=4.608702686559481e-9, U=7.87e-6, DELTA=0.178, Ne=0.1Nc, M=0.2Nc.
"""
from __future__ import annotations
import math, importlib.util
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

STAGE4 = Path(__file__).resolve().parents[1] / "molecular_origins_stage4"
_spec = importlib.util.spec_from_file_location("stage4_model_for_s5", STAGE4 / "model.py")
s4 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(s4)

MU = s4.MU; U = s4.U; DELTA = s4.DELTA; S0 = s4.S0
NE_OVER_NC = s4.NE_OVER_NC
TARGET_LEVEL = s4.TARGET_LEVEL; TARGET_BETA = s4.TARGET_BETA
BMAX = 0.5


def bias_matrix(alpha=0.0, gamma=0.0, delta=DELTA):
    """Antisymmetric pairwise bias matrix b[a,r] (donor a favoured over r).

    B[0,1]=alpha (A over T); B[2,3]=gamma (G over C); B[S,W]=+delta.
    Raises if any entry violates physical probability bound |b|<=1/2.
    """
    al = float(alpha); ga = float(gamma); de = float(delta)
    B = np.zeros((4, 4), float)
    B[0, 1] = al; B[1, 0] = -al
    B[2, 3] = ga; B[3, 2] = -ga
    for w in (0, 1):
        for s in (2, 3):
            B[s, w] = de; B[w, s] = -de
    if np.max(np.abs(B)) > BMAX + 1e-15:
        raise ValueError("bias outside physically admissible |b|<=1/2")
    if not np.allclose(B, -B.T, atol=0.0):
        raise AssertionError("bias matrix must be antisymmetric")
    return B


def copy_event_map(freqs, B):
    """Exact expected allele distribution after one focal copy event."""
    x = np.asarray(freqs, float).reshape(-1)
    if x.shape != (4,):
        raise ValueError("freqs must have length 4")
    if np.any(x < -1e-14):
        raise ValueError("negative frequency")
    x = x / x.sum()
    M = x * (1.0 + 2.0 * (B @ x))
    if np.min(M) < -1e-13:
        raise RuntimeError(f"negative copy-event map {np.min(M)}")
    M = np.maximum(M, 0.0)
    return M / M.sum()


def map_step(freqs, B, mu=MU, u=U):
    """Deterministic one-generation map: copy event, JC mutation, normalize."""
    x = np.asarray(freqs, float).reshape(-1)
    ev = copy_event_map(x, B)
    g = (1.0 - u) * x + u * ev
    g2 = (1.0 - 4.0 * mu / 3.0) * g + mu / 3.0
    if np.min(g2) < -1e-14:
        raise RuntimeError("negative map output")
    g2 = np.maximum(g2, 0.0)
    return g2 / g2.sum()


def generator_drift(freqs, B, mu=MU, u=U):
    """First-order deterministic drift dx_i/dt (mutation + copying)."""
    x = np.asarray(freqs, float).reshape(-1)
    ev = copy_event_map(x, B)
    out = u * (ev - x)
    # mutation JC: mu(1/4 - x_i) = (mu/3)(1-4x_i)
    out = out + (mu / 3.0) * (1.0 - 4.0 * x)
    return out


def deterministic_fixed_point(alpha=0.0, gamma=0.0, delta=DELTA, mu=MU, u=U):
    """Solve exact first-order deterministic equilibrium via p and within-class v.

    p is independent of alpha,gamma:
      0 = (2mu/3)(1-2p) + 2u delta p(1-p).
    Within S (p>0) v=x_G/p obeys
      0 = 2u gamma p v(1-v) + (mu/3)(1-2v)/p.
    Within W uW=x_A/(1-p) obeys
      0 = 2u alpha (1-p) uW(1-uW) + (mu/3)(1-2uW)/(1-p).
    """
    al = float(alpha); ga = float(gamma); de = float(delta)
    a = 2.0 * mu / 3.0
    s = 2.0 * u * de
    if s == 0.0:
        p = 0.5
    else:
        p = brentq(lambda pp: a * (1.0 - 2.0 * pp) + s * pp * (1.0 - pp), 0.0, 1.0,
                   xtol=1e-15, rtol=1e-14)
    def solve_within(bias, class_freq):
        if bias == 0.0:
            return 0.5
        if class_freq <= 0.0:
            return 0.5
        def f(z):
            return 2.0 * u * bias * class_freq * z * (1.0 - z) + (mu / 3.0) * (1.0 - 2.0 * z) / class_freq
        # f(0)>0, f(1)<0 for any nonzero bias; unique interior root
        return brentq(f, 1e-15, 1.0 - 1e-15, xtol=1e-15, rtol=1e-14)
    v = solve_within(ga, p)
    uw = solve_within(al, 1.0 - p)
    x = np.array([(1.0 - p) * uw, (1.0 - p) * (1.0 - uw),
                  p * v, p * (1.0 - v)], float)
    # cross-check deterministic fixed point residual
    res = float(np.max(np.abs(generator_drift(x, bias_matrix(al, ga, de), mu, u))))
    H = 2.0 * p * (1.0 - p)
    QW = 2.0 * (1.0 - p) ** 2 * uw * (1.0 - uw)
    QS = 2.0 * p ** 2 * v * (1.0 - v)
    return dict(alpha=al, gamma=ga, delta=de, p=float(p), v=float(v), u_W=float(uw),
                freqs=x, H=float(H), QW=float(QW), QS=float(QS),
                Q=float(QW + QS), total=float(H + QW + QS),
                residual=res, converged=bool(res < 1e-15))


def stage2_class_baseline(Nc):
    """Exact Stage 2/4 class baseline H and neutral/W-S Q references (diffusion)."""
    direct, _ = s4.stage2_baseline("direct", float(Nc))
    neutral, _ = s4.stage2_baseline("neutral", float(Nc))
    return dict(Nc=float(Nc), M=0.2 * float(Nc), H_direct=float(direct["pi_ch"]),
                Q_ws=float(direct["pi_co"]), T_ws=float(direct["pi_total"]),
                H_neutral=float(neutral["pi_ch"]), Q_neutral=float(neutral["pi_co"]),
                T_neutral=float(neutral["pi_total"]))


def orientation_averaged_bias(alpha, gamma):
    """Reverse-complement event-wise orientation average: within-class cancels."""
    return 0.0, 0.0


def orientation_average_diversity(alpha, gamma, Q_persistent):
    """Event-wise orientation averaging vs persistent heterogeneous sites.

    Event-wise averaging maps b_AT,b_GC to 0 (only W/S bias remains), so the
    diversity is the W/S-only Q at the same M.  Persistent site-specific
    preferences of opposite signs (+alpha and -alpha at equal frequencies)
    preserve each site's diversity Q(|alpha|), because A<->T/G<->C permutations
    leave Q unchanged.  Average within-site diversity is therefore Q(|alpha|);
    pooled allele frequencies can instead overestimate diversity.
    """
    return dict(Q_event_averaged=float(Q_persistent["Q_ws"]),
                Q_persistent_average=float(Q_persistent["Q_signed_avg"]),
                Q_plus=float(Q_persistent["Q_plus"]),
                Q_minus=float(Q_persistent["Q_minus"]),
                within_site_avg_minus_pooled=float(Q_persistent["Q_signed_avg"]
                                                     - Q_persistent["Q_pooled"]))


def class_H_exact(Nc):
    """Exact autonomous W/S class heterozygosity H (independent of alpha,gamma)."""
    direct, _ = s4.stage2_baseline("direct", float(Nc))
    return float(direct["pi_ch"])


def class_Q_ws_exact(Nc):
    """Exact Stage 4 focal W/S-only Q_co (alpha=gamma=0)."""
    direct, _ = s4.stage2_baseline("direct", float(Nc))
    return float(direct["pi_co"])


def _asym_S(a, k, nmax=5000):
    """Asymptotic series for I(a,k)*k^a/Gamma(a) with c=1-v near 0."""
    import mpmath as mp
    s = mp.mpf(1); term = mp.mpf(1)
    for n in range(1, nmax):
        term *= -((a - n) / n) * ((a + n - 1) / k)
        s += term
        if abs(term) < mp.mpf('1e-65') * abs(s):
            break
    return s


def q_s_exact_1d(M, gamma):
    """Exact stationary Q_S-like within-S diversity for fixed p=1 two-allele WF.

    At p=1 and within-S bias gamma, v (G fraction among S) has stationary
    density proportional to [v(1-v)]^(beta-1) exp(k v), beta=2*M*mu/3,
    k=4*M*U*gamma.  Then Q_S=2 E[v(1-v)] =
        beta/(2*beta+1) * M(beta+1, 2*beta+2, k)/M(beta, 2*beta, k).
    For large k this is computed by an asymptotic expansion of the Laplace
    integral near v=1; for k<5000 by direct mpmath 1F1.  This is the
    large-S-class reduction (p=1), not the full four-state cusp correction.
    """
    import mpmath as mp
    M = float(M); gamma = float(gamma)
    b0 = 2.0 * M * MU / 3.0
    if gamma == 0.0:
        return float(b0 / (2.0 * b0 + 1.0))
    # Large-k asymptotic series has terms ~ exp(b0^2/k); choose enough dps
    # to absorb cancellation before returning double precision.
    a2k = (b0 * b0) / max(4.0 * M * U * abs(gamma), 1e-300)
    mp.mp.dps = max(120, int(3.0 * a2k / math.log(10.0)) + 120)
    b = mp.mpf(2) * mp.mpf(M) * mp.mpf(MU) / 3
    k = 4 * mp.mpf(M) * mp.mpf(U) * mp.mpf(abs(gamma))
    if k < 5000:
        Z = mp.hyp1f1(b, 2 * b, k)
        Z2 = mp.hyp1f1(b + 1, 2 * b + 2, k)
        return float((b / (2 * b + 1)) * Z2 / Z)
    S1 = _asym_S(b, k); S2 = _asym_S(b + 1, k)
    return float(2 * (b / k) * S2 / S1)


def reduced_s_class_total(Nc, gamma):
    """Diagnostic large-S-class reduced total: exact class H + fixed-p=1 Q_S."""
    Nc = float(Nc); M = 0.2 * Nc
    H = class_H_exact(Nc)
    Q = q_s_exact_1d(M, gamma)
    return H + Q


def orientation_mixture_metrics(alpha, gamma, Nc, Q_signed_site, p_mean):
    """Compare event-wise orientation cancellation vs persistent opposite signs.

    For equal numbers of sites with persistent biases (+alpha,+gamma) and
    (-alpha,-gamma), A<->T and G<->C symmetries give identical within-site
    diversity Q_signed_site.  Event-wise orientation averaging instead maps
    both within-class biases to zero and yields the W/S-only Q.  Pooling
    allele frequencies across the heterogeneous site mixture instead of
    averaging within-site diversity gives (with P=p_mean and symmetry):
      H_pool = 2 P(1-P),
      Q_pool = ((1-P)^2 + P^2)/2, total_pool = H_pool + Q_pool.
    """
    H = class_H_exact(Nc)
    T_site = H + float(Q_signed_site)
    T_event = H + class_Q_ws_exact(Nc)
    P = float(p_mean)
    T_pool = 2.0 * P * (1.0 - P) + ((1.0 - P) ** 2 + P ** 2) / 2.0
    return dict(Q_signed_site=float(Q_signed_site), T_site=float(T_site),
                T_eventwise_ws_only=float(T_event),
                T_pooled_freqs=float(T_pool),
                H_within_site=H,
                within_site_advantage_over_pooled=float(T_site - T_pool))
