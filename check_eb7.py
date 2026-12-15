import numpy as np, subprocess, types, sys, os, time
from concurrent.futures import ProcessPoolExecutor
ref = "eb7d42fe9ac393b0136b10e1e5713973f28a957e"

def src(name):
    return subprocess.check_output(['git', 'show', ref + ':analysis/passenger/' + name + '.py'], text=True)

z = types.ModuleType("sequence_sim")
exec(src('sequence_sim'), z.__dict__)
sys.modules["sequence_sim"] = z
s = src("sequence_scaling")
s = s.replace("    stats = []", "    stats = []\n    parents = np.empty((gens+burn,M,L), dtype=np.uint8)")
s = s.replace("        child = pop[i].copy()", "        child = pop[i].copy()\n        p = parents[t]; p[:] = i[:,None]")
s = s.replace("child[k,bp:] = pop[j[k],bp:]", "child[k,bp:] = pop[j[k],bp:]; p[k,bp:] = j[k]")
s = s.replace("child[k, a:b] = x2 if rng.random() < 0.5 + d*sgn else x1",
              "take2 = rng.random() < 0.5 + d*sgn\n                    child[k, a:b] = x2 if take2 else x1\n                    p[k,a:b] = j[k] if take2 else i[k]")
s = s.replace("    return np.array(stats)", "    return np.array(stats),parents")
m = types.ModuleType("sweep")
exec(s, m.__dict__)

def gene(P, ts):
    M, L = P.shape[1:]
    col = np.arange(L); offs = col * M
    times = []; cens = []
    for t in ts:
        A = np.broadcast_to(np.arange(M, dtype=np.uint8)[:, None], (M, L))
        k = 0.; sv = 1.
        for g in range(t-1, max(-1, t-641), -1):
            k += sv
            A = P[g, A, col]
            counts = np.bincount((A+offs).ravel(), minlength=M*L)
            sv = (L*M*M - np.dot(counts, counts)) / (L*M*(M-1))
            if sv <= 0: break
        times.append(k); cens.append(sv)
    return np.mean(times), np.mean(cens)

def job(args):
    Q, arm, seed = args
    assert arm in ("neutral", "linked")
    S, P = m.run(Q=Q, arm=arm, burn=0, gens=1800, seed=seed)
    out = []
    for lo, hi in [(300, 600), (600, 1200), (1200, 1800)]:
        y = m.metrics(S[lo:hi])
        ts = np.arange(lo+30, hi+1, 60)
        t, c = gene(P, ts)
        diff = (P[lo:hi, :, :-20] != P[lo:hi, :, 20:]).mean()
        out.append([Q, arm, seed, lo, *y, t, c, diff])
    return out

if __name__ == '__main__':
    import csv
    with open('check-eb7.csv', 'w') as f, ProcessPoolExecutor(max_workers=7) as p:
        w = csv.writer(f)
        w.writerow(['Q', 'arm', 'seed', 'lo', 'GC', 'WS', 'cons', 'total', 'T', 'censor', 'switch20'])
        for a in p.map(job, [(Q, arm, seed) for seed in (1, 2, 3) for Q in (5.6, 10) for arm in ('linked', 'neutral')]):
            w.writerows(a); f.flush(); print(a[0][:3], flush=True)
