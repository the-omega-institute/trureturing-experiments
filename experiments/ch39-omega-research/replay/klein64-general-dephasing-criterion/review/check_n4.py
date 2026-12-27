#!/usr/bin/env python3
"""Main-line exact check: one state that loses although rho_11 > N_4(R) and rho_11 > S_5(R).
Slots: 1, 2 and a clique of m slots.  C: C_12 = p, C_1k = c1, C_2k = c2, clique c.  Unnormalised state:
rho_11 = a, rho_22 = 1, rho_12 = v2, rho_1k = vk, rho_2k = 0, clique block all entries b.
N_0(X) = max_j sum_k C_jk^2 X_kk, S_0 = lambda_max, N_n(R) = N_0(Q^n(R))^(1/2^n), S_n likewise, Q(X) = (C o X)^2.
All arithmetic uses fractions; the two square roots are rounded down to 20 decimals."""
from fractions import Fraction as F
from math import isqrt
import random

def rsqrt_down(x, digits=20):
    s = 10**digits
    return F(isqrt((x.numerator * s * s) // x.denominator), s)

def beat(p, K):
    m, p12, c1, c2, c = K
    s11, s22, s12, s1k, s2k, skk, skl = p['a'], p['b'], p12 * p['x'], c1 * p['y'], c2 * p['z'], p['d'], c * p['e']
    return dict(a=s11**2 + s12**2 + m * s1k**2,
                b=s12**2 + s22**2 + m * s2k**2,
                x=s11 * s12 + s12 * s22 + m * s1k * s2k,
                y=s11 * s1k + s12 * s2k + s1k * skk + (m - 1) * s1k * skl,
                z=s12 * s1k + s22 * s2k + s2k * skk + (m - 1) * s2k * skl,
                d=s1k**2 + s2k**2 + skk**2 + (m - 1) * skl**2,
                e=s1k**2 + s2k**2 + 2 * skk * skl + (m - 2) * skl**2)

def full_beat(p, K):
    m, p12, c1, c2, c = K
    n = m + 2
    def ent(i, j, isC):
        if i == j:
            return F(1) if isC else (p['a'] if i == 0 else p['b'] if i == 1 else p['d'])
        i, j = min(i, j), max(i, j)
        if (i, j) == (0, 1): return p12 if isC else p['x']
        if i == 0: return c1 if isC else p['y']
        if i == 1: return c2 if isC else p['z']
        return c if isC else p['e']
    S = [[ent(i, j, True) * ent(i, j, False) for j in range(n)] for i in range(n)]
    T = [[sum(S[i][k] * S[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return dict(a=T[0][0], b=T[1][1], x=T[0][1], y=T[0][2], z=T[1][2], d=T[2][2], e=T[2][3]), T

ok = True
# 0. the reduced recursion against the full matrix, random rational data, m = 3..6
rnd = random.Random(5)
same = 0
for trial in range(40):
    m = rnd.randint(3, 6)
    K = (m,) + tuple(F(rnd.randint(1, 99), 100) for _ in range(4))
    p = {k: F(rnd.randint(1, 50), rnd.randint(1, 50)) for k in 'abxyzde'}
    red = beat(p, K)
    ful, T = full_beat(p, K)
    sym = all(T[i][j] == (T[2][3] if i != j else T[2][2]) for i in range(2, m + 2) for j in range(2, m + 2)) and all(T[0][j] == T[0][2] and T[1][j] == T[1][2] for j in range(2, m + 2))
    same += (red == ful) and sym
print("reduced recursion equals the full matrix beat on 40 random rational cases:", same == 40)
ok &= same == 40

# 1. the example
m = 10**25
c = F(1, 10**12)
p12, c1, c2 = F(34, 100), F(25, 10) * c, F(94, 100) * F(1, 10**6)
K = (m, p12, c1, c2, c)
t, f, a = F(1, 4), F(85, 100), F(13, 10)
ct2 = c * c + (1 - c * c) / m
b = t / (m * ct2)
v2 = rsqrt_down(f * a)
vk = rsqrt_down((1 - f) * a * b, 40)
print("C_2k^2 = theta^2 c exactly:", c2 * c2 == F(94, 100)**2 * c, "  all off-diagonal C in (0,1):", all(0 < z < 1 for z in (p12, c1, c2, c)))
# C positive semidefinite: eigenvalue 1-c on the clique vectors of sum zero, and the 3x3 compression to e1, e2, ones/sqrt(m)
g = 1 + (m - 1) * c
detC = (g - m * c2**2) - p12 * (p12 * g - m * c1 * c2) + m * c1 * (p12 * c2 - c1)
print("C: 1 - c > 0, 1 - p^2 > 0, determinant of the compression > 0:", 1 - c > 0, 1 - p12**2 > 0, detC > 0, " (det/g = %.4e)" % float(detC / g))
ok &= detC > 0
# rho positive semidefinite: clique block b J (rank one), Schur complement a - v2^2 - vk^2/b >= 0
schur = a - v2 * v2 - vk * vk / b
print("rho: Schur complement a - v2^2 - vk^2/b >= 0:", schur >= 0, " (%.3e)" % float(schur))
ok &= schur >= 0
# R alone: slot 2 and the clique are not coupled (rho_2k = 0 stays 0)
r = dict(a=F(0), b=F(1), x=F(0), y=F(0), z=F(0), d=b, e=b)
N0 = lambda q: max(q['b'] + m * c2**2 * q['d'], c2**2 * q['b'] + (1 + (m - 1) * c**2) * q['d'])
S0 = lambda q: max(q['b'], q['d'] + (m - 1) * q['e'], q['d'] - q['e'])
print("N_0(clique block) = t < 1, so G(R) = 1:", (1 + (m - 1) * c * c) * b == t)
ok &= (1 + (m - 1) * c * c) * b == t
q = dict(r)
vals = []
for n in range(6):
    vals.append((N0(q), S0(q)))
    q = beat(q, K)
    assert q['z'] == 0 and q['a'] == 0 and q['b'] == 1
N4, S5 = vals[4][0], vals[5][1]
print("N_4(R)^16 = %.6f < a^16 = %.6f: %s     N_4(R) = %.8f" % (float(N4), float(a**16), N4 < a**16, float(N4) ** (1 / 16)))
print("S_5(R)^32 = %.6f < a^32 = %.6f: %s     S_5(R) = %.8f" % (float(S5), float(a**32), S5 < a**32, float(S5) ** (1 / 32)))
print("for comparison N_3(R)^8 = %.4f, a^8 = %.4f;  S_4(R)^16 = %.4f, a^16 = %.4f" % (float(vals[3][0]), float(a**8), float(vals[4][1]), float(a**16)))
ok &= N4 < a**16 and S5 < a**32 and vals[3][0] > a**8 and vals[4][1] > a**16
# the orbit
p = dict(a=a, b=F(1), x=v2, y=vk, z=F(0), d=b, e=b)
first = None
for n in range(0, 12):
    tr = p['a'] + p['b'] + m * p['d']
    w1, w2 = p['a'] / tr, p['b'] / tr
    print("beat %2d  slot 1 %.6f  slot 2 %.6f  clique %.6f" % (n, w1, w2, m * p['d'] / tr))
    if w1 > F(1, 2) and n > 0 or w2 > F(1, 2):
        first = (n, 1 if w1 > F(1, 2) else 2)
        break
    p = beat(p, K)
    s = 1 / max(p.values())
    p = {k: v * s for k, v in p.items()}
print("first slot above one half:", first)
ok &= first is not None and first[1] == 2
print("RESULT: " + ("as stated" if ok else "FAILED"))
