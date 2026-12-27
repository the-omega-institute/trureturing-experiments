#!/usr/bin/env python3
"""Second reader, own program: the 8-slot and 4-slot counterexamples.

Only the Python standard library.  Nothing here is taken from the author's code.

Static facts (exact rationals): C symmetric, unit diagonal, entries in (0,1), positive
definite; rho positive definite; Q(R) = R exactly, hence G(R) = lim (Tr R)^(1/2^n) = 1;
a > 1 = G(R).

Orbit: every entry is non-negative and one beat rho -> (C o rho)^2 is non-decreasing in every
entry, so entrywise lower and upper integer bounds are propagated:
        lo <= true/scale <= hi,   lo' = floor((C o lo)^2 >> s),  hi' = ceil((C o hi)^2 >> s)
with the same shift s for both.  C = Cnum/D with integers, so the only rounding is the shift.
The weight of slot j is bounded below by lo_jj/(lo_jj + sum_{k!=j} hi_kk).
"""
import sys
from fractions import Fraction as F


def pivots(M):
    """pivots of symmetric Gaussian elimination without interchange, exact"""
    A = [row[:] for row in M]
    n = len(A)
    out = []
    for k in range(n):
        p = A[k][k]
        out.append(p)
        if p == 0:
            return out
        for i in range(k + 1, n):
            f = A[i][k] / p
            for j in range(k, n):
                A[i][j] -= f * A[k][j]
    return out


def had(A, B):
    return [[A[i][j] * B[i][j] for j in range(len(A))] for i in range(len(A))]


def sq(A):
    n = len(A)
    return [[sum(A[i][k] * A[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def Q(C, X):
    return sq(had(C, X))


def lcm(a, b):
    from math import gcd
    return a * b // gcd(a, b)


def common(M):
    D = 1
    for r in M:
        for x in r:
            D = lcm(D, x.denominator)
    return D, [[int(x * D) for x in r] for r in M]


def orbit(C, rho, bits, beats, watch=None):
    """directed rounding; returns list of (n, [(wlo,whi) per slot] as Fractions)"""
    n = len(C)
    D, Ci = common(C)
    Dr, Ri = common(rho)
    lo = [[(x << bits) // Dr for x in r] for r in Ri]
    hi = [[-((-x << bits) // Dr) for x in r] for r in Ri]
    hist = []
    for t in range(beats + 1):
        L = [lo[i][i] for i in range(n)]
        U = [hi[i][i] for i in range(n)]
        w = []
        for j in range(n):
            w.append((F(L[j], L[j] + sum(U) - U[j]), F(U[j], U[j] + sum(L) - L[j])))
        hist.append(w)
        if watch and watch(t, w):
            return hist
        if t == beats:
            break
        sl = [[Ci[i][j] * lo[i][j] for j in range(n)] for i in range(n)]
        su = [[Ci[i][j] * hi[i][j] for j in range(n)] for i in range(n)]
        l2 = sq(sl)
        u2 = sq(su)
        top = max(u2[i][i] for i in range(n))
        s = max(top.bit_length() - bits, 0)
        lo = [[x >> s for x in r] for r in l2]
        hi = [[-((-x) >> s) for x in r] for r in u2]
    return hist


def build(m, c, g, p, d, e, a, v2, vB, q=None):
    """slot 0 = slot 1 of the note, slot 1 = slot 2 of the note, slots 2.. = the clump"""
    n = m + 2
    if q is None:
        q = p * g
    C = [[F(0)] * n for _ in range(n)]
    R = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        C[i][i] = F(1)
    C[0][1] = C[1][0] = p
    R[0][0] = a
    R[1][1] = F(1)
    R[0][1] = R[1][0] = v2
    for k in range(2, n):
        C[0][k] = C[k][0] = q
        C[1][k] = C[k][1] = g
        R[0][k] = R[k][0] = vB
        R[k][k] = d
        for l in range(2, n):
            if l != k:
                C[k][l] = c
                R[k][l] = e
    return C, R


def static(name, C, rho):
    n = len(C)
    assert all(C[i][j] == C[j][i] and rho[i][j] == rho[j][i] for i in range(n) for j in range(n))
    assert all(C[i][i] == 1 for i in range(n))
    off = [C[i][j] for i in range(n) for j in range(i)]
    assert all(0 < x < 1 for x in off)
    pc = pivots(C)
    assert all(x > 0 for x in pc)
    pr = pivots(rho)
    assert all(x > 0 for x in pr)
    assert all(x >= 0 for r in rho for x in r)
    CR = [r[1:] for r in C[1:]]
    R = [r[1:] for r in rho[1:]]
    assert Q(CR, R) == R
    a = rho[0][0]
    assert a > 1
    print(f"[{name}] slots {n}: C symmetric, unit diagonal, off-diagonal in ({float(min(off)):.6f},{float(max(off)):.6f}),"
          f" positive definite (smallest pivot {float(min(pc)):.6g}); rho positive definite (smallest pivot {float(min(pr)):.6g});"
          f" Q(R)=R exactly, Tr R = {sum(R[i][i] for i in range(n-1))}; rho_11 - 1 = {float(a-1):.6g} > 0")


def show(x, k=12):
    s = (x * 10 ** k).__floor__()
    return f"{s // 10**k}.{s % 10**k:0{k}d}"


def main():
    # ---- eight slots
    C, rho = build(6, F(1, 2), F(7637, 10000), F(1, 50), F(5, 9), F(4, 9),
                   1 + F(3, 10 ** 12), F(1, 500), F(1, 3500))
    static("8 slots", C, rho)
    # first beat exactly, as a cross-check of the bounds
    for bits in (60, 80, 100, 128, 256, 512):
        first = {}

        def watch(t, w):
            if w[1][0] > F(1, 2):
                first['t'] = t
                return True
            return False
        h = orbit(C, rho, bits, 60, watch)
        t = first.get('t')
        w = h[-1]
        print(f"   {bits:4d} bits: first beat with slot 2 certified > 1/2: {t};"
              f" weight of slot 2 in [{show(w[1][0])}, {show(w[1][1])}], slot 1 in [{show(w[0][0])}, {show(w[0][1])}]")
    h = orbit(C, rho, 256, 45)
    print("   beat : weight of slot 1, slot 2, one clump slot (lower bounds, 256 bits; width < 1e-30:",
          all(x[1] - x[0] < F(1, 10 ** 30) for w in h[:40] for x in w), ")")
    for t in (0, 1, 2, 5, 10, 20, 25, 30, 32, 34, 35, 36, 37, 38, 40, 45):
        w = h[t]
        print(f"   {t:3d} : {show(w[0][0])} {show(w[1][0])} {show(w[2][0])}")
    # exact rational check of the first beats: bounds bracket the exact value
    X = [r[:] for r in rho]
    ok = True
    hh = orbit(C, rho, 128, 6)
    for t in range(7):
        tr = sum(X[i][i] for i in range(8))
        for j in range(8):
            ok &= hh[t][j][0] <= X[j][j] / tr <= hh[t][j][1]
        X = Q(C, X)
    print("   exact rational orbit (beats 0..6) lies inside the 128-bit bounds:", ok)
    # control: same rho without slot 1's coherence -> slot 1 wins
    rho0 = [r[:] for r in rho]
    for k in range(1, 8):
        rho0[0][k] = rho0[k][0] = F(0)
    h0 = orbit(C, rho0, 256, 50)
    first = next((t for t, w in enumerate(h0) if w[0][0] > F(1, 2)), None)
    print(f"   control (slot 1's coherence erased): slot 1 certified > 1/2 at beat {first}")

    # ---- four slots
    C, rho = build(2, F(41, 50), F(9539, 10000), F(1, 50), F(25, 41), F(1000, 1681),
                   1 + F(1, 2 ** 236), F(1, 2 ** 105), F(1, 2 ** 108))
    static("4 slots", C, rho)
    for bits in (200, 236, 240, 244, 248, 252, 256, 280, 320, 512, 1024):
        first = {}

        def watch(t, w):
            if w[1][0] > F(1, 2):
                first['t'] = t
                return True
            return False
        h = orbit(C, rho, bits, 300, watch)
        t = first.get('t')
        w = h[-1] if t is not None else h[233]
        print(f"   {bits:4d} bits: first beat with slot 2 certified > 1/2: {t};"
              f" weight of slot 2 in [{show(w[1][0])}, {show(w[1][1])}]" + ("" if t is not None else "  (beat 233)"))
    h = orbit(C, rho, 1024, 240)
    for t in (0, 1, 50, 100, 150, 200, 220, 228, 230, 231, 232, 233, 234, 236, 240):
        w = h[t]
        print(f"   {t:3d} : {show(w[0][0])} {show(w[1][0])} {show(w[2][0])}")
    rho0 = [r[:] for r in rho]
    for k in range(1, 4):
        rho0[0][k] = rho0[k][0] = F(0)
    h0 = orbit(C, rho0, 1024, 300)
    first = next((t for t, w in enumerate(h0) if w[0][0] > F(1, 2)), None)
    print(f"   control (slot 1's coherence erased): slot 1 certified > 1/2 at beat {first}")


if __name__ == '__main__':
    main()
