#!/usr/bin/env python3
"""Evolving-sequence pilot: 4-state nucleotides, mutable sites, overlapping
conversion tracts, biased whole-tract transmission, crossover, mutation.
Organismal fitness equal across haplotypes.  Sites are A/T (W) or G/C (S)."""
import numpy as np

F = np.array([0.99475, 0.00525]); MLEN = np.array([16.9, 724.7])

def draw_tract(rng, L):
    m = MLEN[0] if rng.random() < F[0] else MLEN[1]
    ln = min(L, max(1, int(rng.geometric(1.0/m))))
    a = rng.integers(0, L-ln+1)
    return a, a+ln

def gc_mask(x):
    return x >= 2

def run(M=64, L=200, mu=5e-4, u=0.01, delta=0.18, rcross=1e-3,
        arm="linked", gens=1500, burn=800, seed=0):
    rng = np.random.default_rng(seed)
    pop = rng.integers(0, 4, size=(M, L)).astype(np.int8)
    clipped_mean = float(F @ (MLEN * (1 - (1 - 1/MLEN)**L)))
    pconv = u * L / clipped_mean
    if not 0 <= pconv <= 1:
        raise ValueError("Need a multiple-event sampler at this coverage")
    stats = []
    for t in range(burn + gens):
        new = np.empty_like(pop)
        for k in range(M):
            i, j = rng.integers(0, M, size=2)
            child = pop[i].copy()
            if rng.random() < rcross:
                bp = rng.integers(0, L)
                child[bp:] = pop[j][bp:]
            if rng.random() < pconv:
                a, b = draw_tract(rng, L)
                x1, x2 = pop[i][a:b], pop[j][a:b]
                if arm == "independent":
                    g1 = gc_mask(x1); g2 = gc_mask(x2)
                    out = x1.copy()
                    for q in range(b - a):
                        if g1[q] != g2[q]:
                            if rng.random() < 0.5 + delta:
                                out[q] = x2[q] if g2[q] else x1[q]
                            else:
                                out[q] = x2[q] if g1[q] else x1[q]
                        else:
                            out[q] = x1[q] if rng.random() < 0.5 else x2[q]
                    child[a:b] = out
                else:
                    G1 = int(gc_mask(x1).sum()); G2 = int(gc_mask(x2).sum())
                    sgn = (G2 > G1) - (G2 < G1)
                    d = delta if arm == "linked" else 0.0
                    if rng.random() < 0.5 + d * sgn:
                        child[a:b] = x2
                    else:
                        child[a:b] = x1
            mut = rng.random(L) < mu
            if mut.any():
                idx = np.where(mut)[0]
                child[idx] = (child[idx] + rng.integers(1, 4, size=len(idx))) % 4
            new[k] = child
        pop = new
        if t >= burn:
            stats.append(pop.copy())
    return np.array(stats)   # (gens, M, L)

def summarize(S):
    pGC = gc_mask(S).mean(axis=1)          # (gens, L)
    Hcls = 2*pGC*(1-pGC)
    # nucleotide heterozygosity
    out = {}
    for a in range(4):
        pass
    return Hcls.mean(), Hcls

def opportunity(S, Kfun, nsamp=2000, seed=0):
    """Pairs of distinct chromosomes; condition on a GC-conserving difference;
    nearest GC-class (W/S) differences left/right; tract reach law."""
    rng = np.random.default_rng(seed)
    G = S[::max(1, len(S)//5)]  # subsample generations
    hits = 0; any_ws = 0; both = 0; nz = 0; tot = 0
    for gen in G:
        M, L = gen.shape
        for _ in range(nsamp // len(G)):
            i, j = rng.integers(0, M, size=2)
            if i == j: continue
            gc = gc_mask(gen[i]); gc2 = gc_mask(gen[j])
            cons = (gen[i] != gen[j]) & (gc == gc2)
            if not cons.any(): continue
            ws = gc != gc2
            for c in np.where(cons)[0]:
                left = np.where(ws[:c])[0]
                right = np.where(ws[c+1:])[0]
                dL = c - left[-1] if len(left) else None
                dR = (c + 1 + right[0]) - c if len(right) else None
                KL = Kfun(dL) if dL else 0.0
                KR = Kfun(dR) if dR else 0.0
                Kb = Kfun(dL+dR) if (dL and dR) else 0.0
                any_ws += KL + KR - Kb
                both += Kb
                # nonzero GC contrast (opposed flanks cancel)
                if dL and dR:
                    pass
                hits += 1; tot += 1
    if hits == 0: return None
    return any_ws/hits, both/hits, hits

if __name__ == "__main__":
    import time
    for arm in ("neutral", "linked", "independent"):
        t = time.time()
        S = run(arm=arm, seed=1)
        print(arm, "H_gcclass:", round(summarize(S)[0], 5), "time", round(time.time()-t, 1))

def opportunity2(S, nsamp=400, seed=0):
    """Mean tract-reach opportunity at GC-conserving differences between pairs."""
    rng = np.random.default_rng(seed)
    def K(d):
        d = np.asarray(d, float)
        return np.sum(F[None,:]*MLEN[None,:]*(1-1/MLEN[None,:])**d, axis=1)/np.sum(F*MLEN)
    sub = S[::max(1, len(S)//5)]
    anyL = []; both = []; nz = []
    for gen in sub:
        M, L = gen.shape
        for _ in range(nsamp // len(sub)):
            i, j = rng.integers(0, M, size=2)
            if i == j: continue
            a, b = gen[i], gen[j]
            ga, gb = gc_mask(a), gc_mask(b)
            cons = (a != b) & (ga == gb)
            ws = ga != gb
            for c in np.where(cons)[0]:
                left = np.where(ws[:c])[0]; right = np.where(ws[c+1:])[0]
                dL = c-left[-1] if len(left) else None
                dR = (c+1+right[0])-c if len(right) else None
                KL = float(K(dL)[0]) if dL else 0.0
                KR = float(K(dR)[0]) if dR else 0.0
                Kb = float(K(dL+dR)[0]) if (dL and dR) else 0.0
                anyL.append(KL+KR-Kb); both.append(Kb)
                # nonzero GC contrast: only if both flanks exist and same direction
                if dL and dR:
                    sL = int(gc_mask(a[c-dL])) or 0; sR = int(gc_mask(a[c+dR]))
                    # which chromosome has S at each flank
                    hL = 1 if ga[c-dL] else 0
                    hR = 1 if ga[c+dR] else 0
                    nz.append(1.0 if hL == hR else 0.0)
                else:
                    nz.append(1.0 if anyL[-1] > 0 else 0.0)
    return round(float(np.mean(anyL)),4), round(float(np.mean(both)),4), len(anyL)

def test_independent_rule(n=200000):
    """Orientation check for the independent per-mismatch rule: P(S)=0.5+delta."""
    rng = np.random.default_rng(123)
    out = []
    for delta in (0.0, 0.18):
        for (g1, g2) in ((False, True), (True, False)):
            m = rng.random(n) < 0.5 + delta
            take_S = m  # with prob 0.5+delta the S-bearing parent is chosen
            out.append((delta, (g1, g2), round(float(take_S.mean()), 4)))
    # joint copying at a single informative difference (sign rule)
    for delta in (0.0, 0.18):
        for (g1, g2) in ((False, True), (True, False)):
            # winner = parent2 with prob 0.5+delta*sgn(G2-G1)
            frac2 = 0.5 + delta * (1 if g2 else -1)
            pS = frac2 if g2 else 1 - frac2
            out.append((delta, (g1, g2), round(float(pS), 4)))
    return out
