#!/usr/bin/env python3
"""Second-reader check of radial-cone-four-point-bound.md, written from the definitions.

Twelve rays in three cosets of four, one hidden vertex with three arms (x_a, 1, z_a) in the radial
cone, three positive terminal edges fitted to the pair tables P(same ray) = 23/200 and
P(same coset, other ray) = 9/40.  Random arms with lambda_a lambda_b <= 1/25 for every pair are
drawn, the fit is computed by a damped Newton iteration on all 1728 terminal triples, and q - q_tri
is compared with the two lower bounds of the note.  Uses none of the certificate's code.
Needs NumPy.  Ends with RESULT: as stated (exit 0) or RESULT: FAILED (exit 1).

    python3 radial-cone-four-point-second-reader-check.py [number of samples, default 3000]
"""
import itertools, math, sys
import numpy as np
rng = np.random.default_rng(20261224)
rays = [(c, j) for c in range(3) for j in range(4)]
def rel(u, v): return 0 if u == v else (2 if u[0] == v[0] else 1)
R = np.array([[rel(u, v) for v in rays] for u in rays])
trip = list(itertools.product(range(12), repeat=3))
rAB = np.array([R[a, b] for a, b, c in trip]); rAC = np.array([R[a, c] for a, b, c in trip]); rBC = np.array([R[b, c] for a, b, c in trip])
feat = np.stack([rAB == 0, rAB == 2, rAC == 0, rAC == 2, rBC == 0, rBC == 2], axis=1).astype(float)
target = np.array([23 / 200, 9 / 40] * 3)
is222 = (rAB == 2) & (rAC == 2) & (rBC == 2)
def star(arms):
    E = [np.array(a)[R] for a in arms]                    # E[a][h, t]
    return np.einsum('ha,hb,hc->abc', E[0], E[1], E[2]).reshape(-1)
def fit(s):
    th = np.zeros(6)
    for it in range(200):
        w = s * np.exp(feat @ th); p = w / w.sum()
        m = feat.T @ p; g = m - target
        if np.abs(g).max() < 1e-15: break
        H = (feat * p[:, None]).T @ feat - np.outer(m, m)
        step = np.linalg.solve(H, g)
        t = 1.0
        while True:                                        # damped Newton on the convex dual
            th2 = th - t * step; w2 = s * np.exp(feat @ th2); p2 = w2 / w2.sum()
            if np.abs(feat.T @ p2 - target).max() < np.abs(g).max() or t < 1e-6: break
            t /= 2
        th = th2
    return p, np.abs(g).max()
p0, r0 = fit(np.ones(1728)); qtri = p0[is222].sum()
print("triangle value q_tri = %.15f (fit residual %.1e)" % (qtri, r0))
def lam_mu(a):
    x, _, z = a; d = x + 3 * z + 8
    return (x - z) / d, (x + 3 * z - 4) / d
def sample_arm():
    mode = rng.integers(4)
    if mode == 0:   z = rng.uniform(0, 1); x = max(2 - z, 1) + rng.exponential(0.5)
    elif mode == 1: z = rng.uniform(0, 1); x = max(2 - z, 1) + rng.exponential(5.0)
    elif mode == 2: z = 1 - rng.exponential(0.02); z = min(max(z, 0), 1); x = max(2 - z, 1) + rng.exponential(0.05)
    else:           z = rng.uniform(0, 1); x = max(2 - z, 1) + 10 ** rng.uniform(-3, 3)
    return (x, 1.0, z)
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3000; cnt = [0, 0]; worst = [math.inf, math.inf]; bad = 0; maxres = 0
while cnt[0] + cnt[1] < n:
    arms = [sample_arm() for _ in range(3)]
    lm = [lam_mu(a) for a in arms]; lam = sorted(l for l, _ in lm)
    if lam[1] * lam[2] > 1 / 25: continue
    p, res = fit(star(arms)); maxres = max(maxres, res)
    if res > 1e-12: continue
    gap = p[is222].sum() - qtri
    if lam[2] <= 0.2: k = 0; bound = lam[0] * lam[1] * lam[2] / 100
    else:             k = 1; bound = (1 - lam[2]) * lam[0] * lam[1] / 400
    cnt[k] += 1
    if bound > 1e-13:
        worst[k] = min(worst[k], gap / bound)
        if gap < bound: bad += 1; print("VIOLATION", arms, gap, bound)
print("samples: %d with all lambda <= 1/5, %d with one lambda >= 1/5; largest fit residual %.1e" % (cnt[0], cnt[1], maxres))
print("smallest ratio gap/bound: %.3f (first region, bound lambda^3/100), %.3f (second region, bound (1-lambda_A) lambda_B lambda_C/400)" % tuple(worst))
good = bad == 0 and min(worst) >= 1
print("RESULT:", "as stated" if good else "FAILED")
sys.exit(0 if good else 1)
