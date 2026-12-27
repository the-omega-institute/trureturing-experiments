#!/usr/bin/env python3
"""Main-line check of a 52-slot counterexample to "rho_11 > G(R) implies slot 1 wins" for a general retention matrix C.
Everything is exact (fractions); the 7-parameter recursion is compared with the full 52 x 52 matrix for the first beats."""
from fractions import Fraction as F
import sys

M = 50                                   # size of the clique (slots 3..52)
N = M + 2
C12, C1k, C2k, Ckl = F(1, 20), F(1, 40), F(49, 100), F(7, 31)
lead = F(1, int(sys.argv[1])) if len(sys.argv) > 1 else F(1, 5000)
rho0 = dict(a=1 + lead, b=F(1), x=F(4, 5), y=F(4, 25), z=F(0), d=F(1, 2), e=F(31, 98))


def full(p, isC=False):
    A = [[None] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            ii, jj = min(i, j), max(i, j)
            if i == j:
                A[i][j] = F(1) if isC else (p['a'] if i == 0 else p['b'] if i == 1 else p['d'])
            elif ii == 0 and jj == 1:
                A[i][j] = C12 if isC else p['x']
            elif ii == 0:
                A[i][j] = C1k if isC else p['y']
            elif ii == 1:
                A[i][j] = C2k if isC else p['z']
            else:
                A[i][j] = Ckl if isC else p['e']
    return A


def pivots(A):
    """pivots of Gaussian elimination without row exchanges (all > 0 iff positive definite)"""
    A = [r[:] for r in A]
    out = []
    for k in range(len(A)):
        pk = A[k][k]
        out.append(pk)
        if pk <= 0:
            return out
        for i in range(k + 1, len(A)):
            f = A[i][k] / pk
            if f:
                for j in range(k, len(A)):
                    A[i][j] -= f * A[k][j]
    return out


def beat_reduced(p):
    s11, s22, s12, s1k, s2k, skk, skl = p['a'], p['b'], C12 * p['x'], C1k * p['y'], C2k * p['z'], p['d'], Ckl * p['e']
    return dict(a=s11**2 + s12**2 + M * s1k**2,
                b=s12**2 + s22**2 + M * s2k**2,
                x=s11 * s12 + s12 * s22 + M * s1k * s2k,
                y=s11 * s1k + s12 * s2k + s1k * skk + (M - 1) * s1k * skl,
                z=s12 * s1k + s22 * s2k + s2k * skk + (M - 1) * s2k * skl,
                d=s1k**2 + s2k**2 + skk**2 + (M - 1) * skl**2,
                e=s1k**2 + s2k**2 + 2 * skk * skl + (M - 2) * skl**2)


def beat_full(R, Cm):
    S = [[Cm[i][j] * R[i][j] for j in range(N)] for i in range(N)]
    return [[sum(S[i][k] * S[k][j] for k in range(N)) for j in range(N)] for i in range(N)]


ok = True
Cm = full(None, True)
pc, pr = pivots(Cm), pivots(full(rho0))
print("C: symmetric, unit diagonal, entries in (0,1); positive definite:", all(v > 0 for v in pc) and len(pc) == N, " smallest pivot %.6f" % min(pc))
print("rho: positive definite:", all(v > 0 for v in pr) and len(pr) == N, " smallest pivot %.6f" % min(pr))
ok &= all(v > 0 for v in pc) and len(pc) == N and all(v > 0 for v in pr) and len(pr) == N
# R = block of rho on slots 2..52 is fixed by Q(R) = (C o R)^2, so Tr Q^n(R) = 26 for all n and G(R) = lim 26^(1/2^n) = 1
r = dict(a=F(0), b=F(1), x=F(0), y=F(0), z=F(0), d=F(1, 2), e=F(31, 98))
r1 = beat_reduced(r)
print("Q(R) = R exactly:", r1 == r, "  Tr R =", r['b'] + M * r['d'], "  rho_11 - G(R) =", rho0['a'] - 1)
ok &= r1 == r and rho0['a'] > 1
# the reduced recursion equals the full matrix map (first three beats, exact)
p, R = dict(rho0), full(rho0)
same = True
for n in range(3):
    p, R = beat_reduced(p), beat_full(R, Cm)
    same &= R == full(p)
print("7-parameter recursion equals the full 52 x 52 map for three beats:", same)
ok &= same
# the orbit
p = dict(rho0)
first = None
for n in range(0, 41):
    tr = p['a'] + p['b'] + M * p['d']
    w1, w2 = p['a'] / tr, p['b'] / tr
    if n <= 16 or first is None:
        print("beat %2d  weight of slot 1 %.9f  slot 2 %.9f  clique diagonal %.3e" % (n, w1, w2, p['d'] / tr))
    if first is None and (w1 > F(1, 2) or w2 > F(1, 2)):
        first = (n, 1 if w1 > F(1, 2) else 2, w1, w2)
        break
    p = beat_reduced(p)
    g = max(v.denominator for v in p.values())          # keep the numbers small: divide by a common positive factor
    s = F(1, 1) / max(abs(v) for v in p.values())
    p = {k: v * s for k, v in p.items()}
print("first slot above one half:", None if first is None else "slot %d at beat %d (weights %.9f, %.9f)" % (first[1], first[0], first[2], first[3]))
if len(sys.argv) > 1:
    print("RESULT: lead %s -> slot %s" % (lead, None if first is None else first[1]))
else:
    ok &= first is not None and first[1] == 2
    print("RESULT: " + ("as stated" if ok else "FAILED"))
