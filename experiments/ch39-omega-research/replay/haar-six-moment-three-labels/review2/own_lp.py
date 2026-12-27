"""Third reader: looking for a counterexample to 'no non-negative law' in the family S*T.

 For each label set that has a law: maximise t subject to the 84 equations and mu(a) >= t (floating point, HiGHS).
 A counterexample would have t >= 0.  Independently an exact certificate is built and checked:
 a sextic form F with rational coefficients, F >= 0 on every address ray, Haar average < 0.
 F is found by rounding the dual of a second linear programme (no use of the proof); the check
 of F uses only its integer values on the rays and the moment table.
 A positive control (labels 1+i, ...: s_x = 0, a non-negative law exists) must give t >= 0 and no certificate.
 Usage: own_lp.py [number of random sets]
 --break=control mixes in label sets with s_x = 0 for which a non-negative law exists: must fail.
"""
import random
import sys
import time
from itertools import permutations
from math import factorial

import numpy as np
from scipy.optimize import linprog

from own_base import *

BREAK = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--break=")]
ARG = [a for a in sys.argv[1:] if not a.startswith("--")]
NSETS = int(ARG[0]) if ARG else 200
WT = np.array([(720 / np.prod([float(factorial(t)) for t in e])) ** .5 for e in EXPS])
HV = np.array(HAAR, float) / 192 * WT


def fmat(rays):
    M = np.empty((84, len(rays)))
    for j, a in enumerate(rays):
        n = float(norm(a)) ** 3
        M[:, j] = [float(v) / n for v in monos(a)]
    return M * WT[:, None]


def max_min_weight(M):
    """max t with M mu = h, mu >= t"""
    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    r = int((S > 1e-9 * S[0]).sum())
    A = Vt[:r]
    b = (U[:, :r].T @ HV) / S[:r]
    res0 = np.abs(M @ (A.T @ b) - HV).max()
    n = M.shape[1]
    # variables: w = mu - t >= 0, t free
    Aeq = np.hstack([A, A.sum(1)[:, None]])
    c = np.zeros(n + 1)
    c[-1] = -1
    r1 = linprog(c, A_eq=Aeq, b_eq=b, bounds=[(0, None)] * n + [(None, None)], method="highs")
    return (r1.x[-1] if r1.status == 0 else None), r, res0


def certificate(rays, M):
    """exact: integer coefficients z with F = sum z_i m_i >= 0 on the rays, 192*mean < 0.  None if not found."""
    n = M.shape[1]
    # minimise mean(F) subject to F(a) >= margin, |coeff| <= 1 (coefficients w.r.t. weighted monomials)
    for margin in (1e-2, 1e-3, 1e-4):
        res = linprog(HV, A_ub=-M.T, b_ub=-margin * np.ones(n), bounds=[(-1, 1)] * 84, method="highs")
        if res.status != 0 or res.fun >= 0:
            continue
        for den in (10 ** 6, 10 ** 9, 10 ** 12):
            z = [int(round(v * w * den)) for v, w in zip(res.x, WT)]
            mean = sum(a * b for a, b in zip(z, HAAR))
            if mean < 0 and all(sum(a * b for a, b in zip(z, monos(ry))) >= 0 for ry in rays):
                return z, Fr(mean, 192 * den)
    return None


def certificate2(ys, rays):
    """exact: a rational sextic form equal to 1 on one of the six groups and 0 on all other rays, mean < 0.
    Solved from the ray values alone; only its values and its mean are used afterwards."""
    sp = [split_label(y) for y in ys]
    for e, g, _ in sp:
        for m in range(3):
            if m == e:
                continue
            L = [ray(mul(label(g, m), k)) for k in K4]
            S = set(L[2:]) if m == 0 else set(L) | {ray(conj(a)) for a in L}
            rows = [monos(a) + [-(norm(a) ** 3) if a in S else 0] for a in rays]
            X, nul = flint.fmpz_mat(rows).nullspace()
            for j in range(nul):
                last = int(X[84, j])
                if last:
                    z = [Fr(int(X[i, j]), last) for i in range(84)]
                    # re-check from scratch
                    if any(sum(a * b for a, b in zip(z, monos(a_))) != (norm(a_) ** 3 if a_ in S else 0) for a_ in rays):
                        return None
                    mean = sum(a * b for a, b in zip(z, HAAR)) / 192
                    if mean < 0:
                        return z, mean
                    break
    return None


def closed_min(ys):
    """most negative claimed total divided by the number of rays of the group: upper bound for t"""
    sp = [split_label(y) for y in ys]
    C = [cs(g) for _, g, _ in sp]
    es = [e for e, _, _ in sp]
    v = []
    for i in range(3):
        for m in range(3):
            if m != es[i]:
                w = next(j for j in range(3) if es[j] not in (es[i], m))
                b = 1 / (12 * C[i][0] * C[i][1] * (C[i][1] / C[i][0] - C[w][1] / C[w][0]))
                v.append(b / 2 if m == 0 else 2 * b / 8)
    return float(min(v))


rnd = random.Random(314)
good = True
t0 = time.time()
# positive control
ys = [(1, 1, 0, 0), label((4, 3), 1), label((4, -3), 2)]
rays = sorted(addresses(ys))
M = fmat(rays)
t, r, _ = max_min_weight(M)
cert = certificate(rays, M)
print("control with s_1 = 0: rays %d rank %d  max min weight %.3e  certificate %s" % (len(rays), r, t, cert))
good &= t > -1e-9 and cert is None
# another positive control: the book's four labels g, gh, g^-1, g^-1 h
ys = [label((4, 3), 0), label((4, 3), 1), label((4, -3), 0), label((4, -3), 1)]
rays = sorted(addresses(ys))
M = fmat(rays)
t, r, _ = max_min_weight(M)
print("control, four labels g, gh, g^-1, g^-1 h: rays %d rank %d  max min weight %.3e" % (len(rays), r, t))
good &= t > -1e-9

PYT = []
for m in range(2, 26):
    for n in range(1, m):
        if gcd(m, n) == 1 and (m - n) % 2:
            for a, b in ((m * m - n * n, 2 * m * n), (2 * m * n, m * m - n * n)):
                PYT += [(a, b), (a, -b)]
near45 = [(21, 20), (20, 21), (119, 120), (120, 119), (697, 696), (696, 697), (21, -20), (119, -120), (55, 48), (4060, 4059)]
INT = [(a, b) for a in range(1, 14) for b in range(-13, 14) if b and gcd(a, b) == 1 and abs(a) != abs(b)]
kinds = {"rational unit": PYT, "near 45 degrees": near45, "integer a,b": INT}
stat = {}
worst = (-1.0, None)
tried = 0
while tried < NSETS:
    kind = ("rational unit", "near 45 degrees", "integer a,b")[tried % 3]
    pool = kinds[kind]
    gs = [rnd.choice(pool) for _ in range(3)]
    if kind == "near 45 degrees" and rnd.random() < .5:
        gs[0] = rnd.choice(PYT)
    if "control" in BREAK and tried % 5 == 0:
        gs[0] = (1, 1)
    if any(same_mod_pi(gs[i], gs[j]) for i in range(3) for j in range(i)):
        continue
    es = rnd.choice(list(permutations(range(3))))
    ys = [label(g, e, rnd.choice(K4)) for g, e in zip(gs, es)]
    if "control" in BREAK and tried % 5 == 0:
        rays = sorted(addresses(ys))
        M = fmat(rays)
        t, r, res0 = max_min_weight(M)
        if t is not None and t > -1e-9:                 # opposite signs of the other two: a non-negative law
            tried += 1
            st = stat.setdefault("control s_x = 0", dict(n=0, lp_fail=0, nonneg=0, cert=0, cert2=0, above_bound=0, tmax=-9.0))
            st["n"] += 1
            st["nonneg"] += 1
            st["tmax"] = max(st["tmax"], t)
            st["cert"] += certificate(rays, M) is not None
        continue
    assert predicted(ys)
    tried += 1
    rays = sorted(addresses(ys))
    M = fmat(rays)
    t, r, res0 = max_min_weight(M)
    st = stat.setdefault(kind, dict(n=0, lp_fail=0, nonneg=0, cert=0, cert2=0, above_bound=0, tmax=-9.0))
    st["n"] += 1
    if t is None:
        st["lp_fail"] += 1
    else:
        st["nonneg"] += t >= -1e-12
        bd = closed_min(ys)
        st["above_bound"] += t > bd + 1e-7
        st["tmax"] = max(st["tmax"], t)
        if t > worst[0]:
            worst = (t, [split_label(y) for y in ys])
    c = certificate(rays, M)
    st["cert"] += c is not None
    if c is None or tried % 4 == 0:
        c2 = certificate2(ys, rays)
        if c is None:
            st["cert2"] += c2 is not None
        good &= c2 is not None
for k, st in stat.items():
    print("%-16s sets %4d | LP without answer %d | t >= 0: %d | t above the bound from (b): %d | largest t %.3e | exact certificates: rounded LP %d, solved exactly %d"
          % (k, st["n"], st["lp_fail"], st["nonneg"], st["above_bound"], st["tmax"], st["cert"], st["cert2"]))
    good &= st["nonneg"] == 0 and st["above_bound"] == 0 and st["lp_fail"] == 0
print("closest to a non-negative law:", worst, "|", round(time.time() - t0), "s")
allcert = all(st["cert"] + st["cert2"] == st["n"] for st in stat.values())
print("every set has an exact certificate:", allcert)
good &= allcert
print("RESULT: as stated" if good else "RESULT: FAILED")
sys.exit(0 if good else 1)
