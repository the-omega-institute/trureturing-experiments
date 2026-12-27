"""Floating point distance to the cone of address columns, controls, orbits of
triples of circles (used by exact_certs.py).

d(labels) = distance from the Haar vector to the convex cone spanned by the
address columns (NNLS residual).  d is continuous in the labels, so special
positions (coinciding addresses, equal angles, |cos| equal, ...) are limits
of generic ones and a zero at a special position is visible as a small value
nearby.  d = 0 iff there is a nonnegative symmetric law.
"""
import sys, time
import numpy as np
from itertools import combinations_with_replacement, product, permutations
from scipy.optimize import nnls, minimize
import tk

MON = np.array(tk.MON50)
B = np.array([float(t) for t in tk.HAAR50])
# multinomial weights make the 50 functions comparable
from math import factorial
W = np.array([np.sqrt(factorial(6) / np.prod([factorial(int(i)) for i in m]))
              for m in MON])
BW = B * W


def qm(a, b):
    return np.array(tk.qmul(a, b), dtype=float)


CJ = np.array([1, -1, -1, -1.0])
U = np.array(tk.U8, dtype=float) / 2
T = np.array(tk.T12, dtype=float)
T = T / np.linalg.norm(T, axis=1)[:, None]


def feats(Q):
    """Q: k x 4 unit quaternions -> 50 x k feature matrix"""
    P = np.ones((7,) + Q.shape)
    for i in range(1, 7):
        P[i] = P[i - 1] * Q
    F = (P[MON[:, 0], :, 0] * P[MON[:, 1], :, 1] * P[MON[:, 2], :, 2]
         * P[MON[:, 3], :, 3])
    return F * W[:, None]


FT = feats(T)
# left-multiplication matrices are not needed; do q*conj(u) by a matrix
RU = []
for u in U:
    c = u * CJ
    M = np.array([tk.qmul(e, c) for e in np.eye(4)]).T
    RU.append(M)
RU = np.array(RU)                     # 8 x 4 x 4
CO = np.array(tk.O24, dtype=float)
CO = CO / np.linalg.norm(CO, axis=1)[:, None]
OTf = np.array(tk.OT, dtype=float) / np.sqrt(2)


def columns(Y):
    A = [(RU @ y) for y in Y]
    cr = []
    for a in range(len(Y)):
        for b in range(a + 1, len(Y)):
            cr.append(qm(Y[a], Y[b] * CJ))
    Q = np.vstack(A + ([np.array(cr)] if cr else []))
    return np.hstack([FT, feats(Q)])


def dist(Y):
    x, r = nnls(columns(Y), BW)
    return r


def dist_OT(y):
    """1 - max |<y,o>|^2 over O\\T"""
    return 1 - np.max(np.abs(OTf @ y)) ** 2


HQ = np.array([1, 1, 1, 1.0]) / 2
HP = [np.array([1, 0, 0, 0.0]), HQ, qm(HQ, HQ)]
KQ = np.array(tk.K4, dtype=float)


def lab(n, m, k, phi):
    v = np.zeros(4)
    v[0] = np.cos(phi / 2)
    v[n + 1] = np.sin(phi / 2)
    return qm(qm(v, HP[(n - m) % 3]), KQ[k])


def circle_types():
    """the 18 circles as (n,m,k), k modulo e_m; triples of circles up to
    conjugation by O and simultaneous right multiplication by K"""
    circ = []
    reps = {}
    for n in range(3):
        for m in range(3):
            for k in (0, 1 + (m + 1) % 3):
                circ.append((n, m, k))
    keyof = {}
    # a circle is identified by the projector on its plane
    def proj(vs):
        a, b = vs
        a = a / np.linalg.norm(a)
        b = b - a * (a @ b)
        b = b / np.linalg.norm(b)
        return tuple(np.round(np.outer(a, a) + np.outer(b, b), 6).ravel() + 0.0)
    pts = []
    for c in circ:
        vs = (lab(*c, 0.0), lab(*c, 1.0))
        pts.append(vs)
        keyof[proj(vs)] = len(pts) - 1
    assert len(keyof) == 18
    acts = []
    for o in CO:
        for k in KQ:
            img = []
            for vs in pts:
                w = tuple(qm(qm(qm(o, v), o * CJ), k) for v in vs)
                img.append(keyof[proj(w)])
            acts.append(tuple(img))
    seen = set()
    out = []
    for tr in combinations_with_replacement(range(18), 3):
        if tr in seen:
            continue
        orb = {tuple(sorted(a[i] for i in tr)) for a in acts}
        seen |= orb
        out.append((tuple(circ[i] for i in tr), len(orb)))
    return out


if __name__ == "__main__":
    rng = np.random.default_rng(1)
    # controls
    g = np.array([4, 3, 0, 0.0]) / 5
    o = np.array([1, 1, 0, 0.0]) / np.sqrt(2)
    gi = g * CJ
    print("control 1+i, gh, g^-1h : d =", dist([o, qm(g, HQ), qm(gi, HQ)]))
    print("control book four      : d =",
          dist([g, qm(g, HQ), gi, qm(gi, HQ)]))
    print("control two octahedral : d =", dist([o, np.array([1, 0, 1, 0.0]) / np.sqrt(2)]))
    print("control g, gh, g^-1h   : d =", dist([g, qm(g, HQ), qm(gi, HQ)]))
    ty = circle_types()
    print("orbits of triples of circles:", len(ty), "total",
          sum(t[1] for t in ty))
