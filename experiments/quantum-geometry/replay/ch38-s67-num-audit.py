#!/usr/bin/env python3
"""Independent numeric audit of section 38.67 (symplectic F2^6 phase space, Lagrangian
fibres, rational Malus and Zeno ratios, double slit, EPR, CHSH, GHZ, Bose-Fermi split
and HOM bunching).

Everything is exact: integers, fractions, Gaussian integers, and numbers a + b sqrt(2)
with rational a, b.  Irrational decimals are checked with rigorous rational bounds.
Usage:
    python3 ch38-s67-num-audit.py              # normal run
    python3 ch38-s67-num-audit.py --mutate ID  # control: claim ID must turn DIFFERENT
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from fractions import Fraction  # noqa: E402
from itertools import product  # noqa: E402
from math import comb, factorial, isqrt  # noqa: E402

from ch38_s65_s68_num_audit_common import (Audit, arctan_bounds, interval_rounding, percent,  # noqa: E402
                               pi_bounds, round_decimal, sqrt_bounds)

A = Audit("38.67")

# ---------------------------------------------------------------- F2^6 = (q, p)
# u = q_x + 2 q_y + 4 q_z + 8 p_x + 16 p_y + 32 p_z


def qp(u):
    return u & 7, u >> 3


def mk(q, p):
    return q | (p << 3)


def omega(u, v):
    qu, pu = qp(u)
    qv, pv = qp(v)
    return bin((qu & pv) ^ (pu & qv)).count("1") & 1


counts = {(sum(1 for v in range(64) if omega(u, v) == 0), sum(1 for v in range(64) if omega(u, v) == 1))
          for u in range(1, 64)}
nondeg = all(any(omega(u, v) for v in range(64)) for u in range(1, 64))
A.check("s67-01", "omega non-degenerate; (#commuting, #anticommuting) over all 63 u != 0; share",
        (True, frozenset({(32, 32)}), Fraction(1, 2)), (nondeg, frozenset(counts), Fraction(32, 64)))


def span(vecs):
    s = {0}
    for v in vecs:
        s |= {x ^ v for x in s}
    return s


best = 0
stack = [((), frozenset({0}))]
while stack:
    basis, sp = stack.pop()
    best = max(best, len(basis))
    start = basis[-1] + 1 if basis else 1
    for v in range(start, 64):
        if v in sp or any(omega(v, b) for b in basis) or omega(v, v):
            continue
        stack.append((basis + (v,), frozenset(span(basis + (v,)))))
A.check("s67-02", "maximal dimension of an isotropic subspace of (F2^6, omega); fibre volume 2^3", (3, 8),
        (best, 2 ** best))
F_Z000 = frozenset(mk(0, p) for p in range(8))
F_Z100 = frozenset(mk(1, p) for p in range(8))
F_XZZ = frozenset(u for u in range(64) if (qp(u)[1] & 1) == 0 and (qp(u)[0] & 6) == 0)
F_XXZ = frozenset(u for u in range(64) if (qp(u)[1] & 3) == 0 and (qp(u)[0] & 4) == 0)
F_X000 = frozenset(mk(q, 0) for q in range(8))
fibres = (F_Z000, F_Z100, F_XZZ, F_XXZ, F_X000)


def lagrangian_coset(F):
    base = min(F)
    lin = frozenset(u ^ base for u in F)
    closed = all((a ^ b) in lin for a in lin for b in lin)
    iso = all(omega(a, b) == 0 for a in lin for b in lin)
    return len(F) == 8 and closed and iso


ladder = [Fraction(len(F_Z000 & F), 8) for F in fibres]
A.check("s67-03", "all five fibres are cosets of Lagrangian subspaces; |F_Z000 n F| / 8 ladder; percents of the last three",
        (True, (1, 0, Fraction(1, 2), Fraction(1, 4), Fraction(1, 8)), ("50", "25", "12.5")),
        (all(lagrangian_coset(F) for F in fibres), tuple(ladder),
         (percent(ladder[2], 0), percent(ladder[3], 0), percent(ladder[4], 1))))
qx_split = (sum(1 for u in F_XZZ if qp(u)[0] & 1 == 0), sum(1 for u in F_XZZ if qp(u)[0] & 1))
A.check("s67-04", "reset: F_XxZyZz000 = {(q_x,0,0; 0,p_y,p_z)}; re-measured Z_x split",
        (True, (4, 4)),
        (F_XZZ == frozenset(mk(qx, (py << 1) | (pz << 2)) for qx in (0, 1) for py in (0, 1) for pz in (0, 1)), qx_split))
A.check("s67-05", "free bits of the successive intersections", (2, 1, 0),
        tuple(len(F_Z000 & F).bit_length() - 1 for F in fibres[2:]))

# ---------------------------------------------------------------- rational Malus


def P(u, v):
    return Fraction(v * v, u * u + v * v)


A.check("s67-06", "P(u,v) = v^2/(u^2+v^2) at (0,1),(1,3),(1,2),(1,1),(1,0); percents; P(1,1) in 64ths",
        ((1, Fraction(9, 10), Fraction(4, 5), Fraction(1, 2), 0), ("100", "90", "80", "50", "0"), 32),
        (tuple(P(*uv) for uv in ((0, 1), (1, 3), (1, 2), (1, 1), (1, 0))),
         tuple(percent(P(*uv), 0) for uv in ((0, 1), (1, 3), (1, 2), (1, 1), (1, 0))), P(1, 1) * 64))
ident = all((v * v - u * u) ** 2 + (2 * u * v) ** 2 == (u * u + v * v) ** 2
            and (1 + Fraction(v * v - u * u, u * u + v * v)) / 2 == P(u, v)
            for u in range(-20, 21) for v in range(-20, 21) if (u, v) != (0, 0))
A.check("s67-07", "(v^2-u^2)^2 + (2uv)^2 = (u^2+v^2)^2 and (1+cos)/2 = P on |u|,|v| <= 20; "
        "(1,2) gives the 3-4-5 triple (cos, sin)", (True, (Fraction(3, 5), Fraction(4, 5))),
        (ident, (Fraction(4 - 1, 5), Fraction(2 * 1 * 2, 5))))


class Q2:
    """a + b sqrt(2), a, b rational."""

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __truediv__(self, k):
        return Q2(self.a / k, self.b / k)

    def __eq__(self, o):
        return (self.a, self.b) == (o.a, o.b)

    def bounds(self):
        lo, hi = sqrt_bounds(2)
        x, y = self.a + self.b * lo, self.a + self.b * hi
        return min(x, y), max(x, y)


cos45 = Q2(0, Fraction(1, 2))
p45 = (Q2(1) + cos45) / 2
A.check("s67-08", "(1 + cos 45 deg)/2 = (2 + sqrt 2)/4 in Q(sqrt 2); its sqrt(2)-coefficient is nonzero",
        (True, True), (p45 == Q2(Fraction(1, 2), Fraction(1, 4)), p45.b != 0))
A.check("s67-09", "(1 + cos)/2 at cos = +1/2 and -1/2; in 64ths; percents",
        ((Fraction(3, 4), Fraction(1, 4)), (48, 16), ("75", "25")),
        (((1 + Fraction(1, 2)) / 2, (1 - Fraction(1, 2)) / 2),
         ((1 + Fraction(1, 2)) / 2 * 64, (1 - Fraction(1, 2)) / 2 * 64),
         (percent(Fraction(3, 4), 0), percent(Fraction(1, 4), 0))))
A.skip("s67-10", "Niven: tan 30 deg = 1/sqrt 3 is irrational (rational-degree trigonometry)",
       "literature result; elementary for this case since 3 is not a square")

# ---------------------------------------------------------------- Zeno
zeno = {N: P(1, N) ** N for N in (1, 2, 4, 10)}
A.check("s67-11", "P_Zeno(N) = (N^2/(N^2+1))^N at N = 1, 2, 4, 10; percents to 2 places",
        ((Fraction(1, 2), Fraction(16, 25), Fraction(65536, 83521), Fraction(100, 101) ** 10),
         ("50.00", "64.00", "78.47", "90.53")),
        (tuple(zeno[N] for N in (1, 2, 4, 10)), tuple(percent(zeno[N], 2) for N in (1, 2, 4, 10))))
seq = [P(1, N) ** N for N in range(1, 201)]
A.check("s67-12", "strictly increasing on N = 1, 2, 4, 10; Bernoulli bound >= 1 - N/(N^2+1) for N <= 200; "
        "loss 1 - N^2/(N^2+1) = 1/(N^2+1) for N <= 200",
        (True, True, True),
        (zeno[1] < zeno[2] < zeno[4] < zeno[10],
         all(seq[N - 1] >= 1 - Fraction(N, N * N + 1) for N in range(1, 201)),
         all(1 - Fraction(N * N, N * N + 1) == Fraction(1, N * N + 1) for N in range(1, 201))))
A.info("s67-12a", "P_Zeno(N) strictly increasing for all N = 1..200", all(a < b for a, b in zip(seq, seq[1:])))
plo, phi = pi_bounds()
t_lo, t_hi = arctan_bounds(Fraction(1, 2))
deg2 = interval_rounding(4 * t_lo * 180 / phi, 4 * t_hi * 180 / plo, 2)
deg_inf = interval_rounding(360 / phi, 360 / plo, 2)
u_lo, u_hi = arctan_bounds(Fraction(1, 3))
deg1 = interval_rounding(2 * (t_lo + u_lo) * 180 / phi, 2 * (t_hi + u_hi) * 180 / plo, 6)  # arctan 1 = arctan 1/2 + arctan 1/3
A.check("s67-13", "Theta_1 = 2 arctan 1 in degrees (6 places); Theta_2 = 4 arctan(1/2) in degrees; 2 rad in degrees",
        ("90.000000", "106.26", "114.59"), (deg1, deg2, deg_inf))
c4 = p45 * p45
A.check("s67-14", "cos^4(pi/8) = ((2+sqrt2)/4)^2 = (3 + 2 sqrt2)/8; percent to 2 places",
        (True, "72.86"), (c4 == Q2(Fraction(3, 8), Fraction(2, 8)), interval_rounding(c4.bounds()[0] * 100, c4.bounds()[1] * 100, 2)))
A.info("s67-14a", "Theta_N = 2N arctan(1/N) increasing in N (2 arctan(x)/x decreasing): derivation", "not enumerated")

# ---------------------------------------------------------------- double slit (a00, a01, a10, a11), first index X


def HX(a):
    a00, a01, a10, a11 = a
    return (a00 + a10, a01 + a11, a00 - a10, a01 - a11)


def HY(a):
    a00, a01, a10, a11 = a
    return (a00 + a01, a00 - a01, a10 + a11, a10 - a11)


def CNOT(a):
    a00, a01, a10, a11 = a
    return (a00, a01, a11, a10)


def IX(a):
    return (a[0] ** 2 + a[1] ** 2, a[2] ** 2 + a[3] ** 2)


a0 = (1, 0, 0, 0)
coh = HX(HX(a0))
tag = HX(CNOT(HX(a0)))
era = HY(tag)
A.check("s67-15", "H_X(1,0,0,0); H_X^2 (1,0,0,0); screen intensity; percents",
        ((1, 0, 1, 0), (2, 0, 0, 0), (4, 0), ("100", "0")),
        (HX(a0), coh, IX(coh), tuple(percent(Fraction(i, sum(IX(coh))), 0) for i in IX(coh))))
A.check("s67-16", "after CNOT; H_X CNOT H_X (1,0,0,0); screen intensity; percents",
        ((1, 0, 0, 1), (1, 1, 1, -1), (2, 2), ("50", "50")),
        (CNOT(HX(a0)), tag, IX(tag), tuple(percent(Fraction(i, sum(IX(tag))), 0) for i in IX(tag))))
raw_plus, raw_minus = (era[0] ** 2, era[2] ** 2), (era[1] ** 2, era[3] ** 2)
scale = Fraction(sum(IX(tag)), sum(raw_plus) + sum(raw_minus))  # the integer H_Y doubles the norm
A.check("s67-17", "H_Y(1,1,1,-1); post-selected and total intensities rescaled by H_Y's factor 2",
        ((2, 0, 0, 2), (2, 0), (0, 2), (2, 2)),
        (era, tuple(x * scale for x in raw_plus), tuple(x * scale for x in raw_minus),
         tuple((x + y) * scale for x, y in zip(raw_plus, raw_minus))))
A.info("s67-17a", "unrescaled squared amplitudes: Y=+ , Y=- , total", (raw_plus, raw_minus,
                                                                      tuple(x + y for x, y in zip(raw_plus, raw_minus))))

# ---------------------------------------------------------------- EPR fibre
F_EPR = frozenset(u for u in range(64)
                  if (qp(u)[0] & 1) == ((qp(u)[0] >> 1) & 1) and (qp(u)[1] & 1) == ((qp(u)[1] >> 1) & 1)
                  and (qp(u)[0] & 4) == 0)
g1, g2 = mk(0b011, 0), mk(0, 0b011)


def frac_in(F, pred):
    return Fraction(sum(1 for u in F if pred(u)), len(F))


qx = lambda u: qp(u)[0] & 1  # noqa: E731
qy = lambda u: (qp(u)[0] >> 1) & 1  # noqa: E731
px = lambda u: qp(u)[1] & 1  # noqa: E731
py = lambda u: (qp(u)[1] >> 1) & 1  # noqa: E731
A.check("s67-18", "|F_EPR|; Lagrangian; omega(g1, g2); P(q_x=0); P(p_x=0); P(q_x=q_y); P(p_x=p_y); "
        "F_Z000 parity p_x=p_y",
        (8, True, 0, Fraction(1, 2), Fraction(1, 2), 1, 1, Fraction(1, 2)),
        (len(F_EPR), lagrangian_coset(F_EPR), omega(g1, g2), frac_in(F_EPR, lambda u: qx(u) == 0),
         frac_in(F_EPR, lambda u: px(u) == 0), frac_in(F_EPR, lambda u: qx(u) == qy(u)),
         frac_in(F_EPR, lambda u: px(u) == py(u)), frac_in(F_Z000, lambda u: px(u) == py(u))))
# product fibres on axes x and y: per axis an affine line c + span{d} in (q, p) coordinates,
# d = (0,1) for a Z eigenline (q fixed), (1,0) for an X eigenline (p fixed), (1,1) for a Y eigenline
lines = sorted({frozenset({c, (c[0] ^ d[0], c[1] ^ d[1])})
                for d in ((0, 1), (1, 0), (1, 1)) for c in ((0, 0), (1, 0), (0, 1), (1, 1))}, key=sorted)
both = 0
for Lx in lines:
    for Ly in lines:
        pts = [(ax, ay) for ax in Lx for ay in Ly]
        zz = {ax[0] ^ ay[0] for ax, ay in pts}      # q_x xor q_y
        xx = {ax[1] ^ ay[1] for ax, ay in pts}      # p_x xor p_y
        if len(zz) == 1 and len(xx) == 1:
            both += 1
A.check("s67-19", "product fibres on (x, y) (6 x 6 eigenlines) with both Z x Z and X x X parities constant",
        (36, 0), (len(lines) ** 2, both))

# ---------------------------------------------------------------- CHSH
wins_all, best_cl = 0, Fraction(0)
for a0b, a1b, b0b, b1b in product((0, 1), repeat=4):
    a, b = (a0b, a1b), (b0b, b1b)
    w = sum(1 for s in (0, 1) for t in (0, 1) if a[s] ^ b[t] == s * t)
    wins_all += (w == 4)
    best_cl = max(best_cl, Fraction(w, 4))


def chsh(avec, bvec):
    c = {(s, t): (-1) ** (s * t) * (avec[s][0] * bvec[t][0] + avec[s][1] * bvec[t][1])
         for s in (0, 1) for t in (0, 1)}
    wins = tuple((1 + c[(s, t)]) / 2 for s in (0, 1) for t in (0, 1))
    return sum(c.values()), wins, sum(wins) / 4


avec = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
S1, w1, p1 = chsh(avec, ((Fraction(4, 5), Fraction(3, 5)), (Fraction(4, 5), Fraction(-3, 5))))
S2, w2, p2 = chsh(avec, ((Fraction(21, 29), Fraction(20, 29)), (Fraction(20, 29), Fraction(-21, 29))))
A.check("s67-20", "16 local strategies: #winning all four; best average; in 64ths; S_cl bound 4 * (2 p - 1)",
        (16, 0, Fraction(3, 4), 48, 2), (2 ** 4, wins_all, best_cl, best_cl * 64, 4 * (2 * best_cl - 1)))
A.check("s67-21", "3-4-5: per-question wins (sorted); S; average; percent",
        ((Fraction(8, 10), Fraction(8, 10), Fraction(9, 10), Fraction(9, 10)), Fraction(14, 5), Fraction(17, 20), "85"),
        (tuple(sorted(w1)), S1, p1, percent(p1, 0)))
A.check("s67-22", "20-21-29: 20^2+21^2 = 29^2; S; S^2 = 8 - 4/29^2; average = 1/2 + S/8; percent (3 places)",
        (True, Fraction(82, 29), True, Fraction(99, 116), Fraction(99, 116), "85.345"),
        (20 ** 2 + 21 ** 2 == 29 ** 2, S2, S2 * S2 == 8 - Fraction(4, 29 ** 2), p2, Fraction(1, 2) + S2 / 8,
         percent(p2, 3)))
tsi = Q2(Fraction(1, 2), Fraction(1, 4))
A.check("s67-23", "Tsirelson (2 + sqrt2)/4 in percent (3 places); 99/116 below it; (82/29)^2 < 8",
        ("85.355", True, True),
        (interval_rounding(tsi.bounds()[0] * 100, tsi.bounds()[1] * 100, 3), Fraction(99, 116) < tsi.bounds()[0],
         S2 * S2 < 8))
pell = []
m = 3
for _ in range(3):
    n_ = m + 1
    c = (m * m + n_ * n_)
    r = isqrt(c)
    pell.append((m, n_, r, r * r == c))
    m = 3 * m + 2 * r + 1   # next near-isosceles Pythagorean triple: (m, m+1, c) -> (3m + 2c + 1, ...)
S_k = [Fraction(2 * (a + b), c) for a, b, c, _ in pell]
A.check("s67-24", "near-isosceles triples (hypotenuses); S_k = 2(m+n)/c; S_k^2 = 8 - 4/c^2; wins 1/2 + S_k/8",
        ((5, 29, 169), (Fraction(14, 5), Fraction(82, 29), Fraction(478, 169)), True,
         (Fraction(17, 20), Fraction(99, 116), Fraction(1, 2) + Fraction(478, 169) / 8)),
        (tuple(c for _, _, c, ok in pell if ok), tuple(S_k),
         all(s * s == 8 - Fraction(4, c * c) for s, (_, _, c, _) in zip(S_k, pell)),
         tuple(Fraction(1, 2) + s / 8 for s in S_k)))

# ---------------------------------------------------------------- GHZ
cl_best, cl_all = 0, 0
for xs in product((1, -1), repeat=3):
    for ys in product((1, -1), repeat=3):
        (x1, x2, x3), (y1, y2, y3) = xs, ys
        sat = [x1 * y2 * y3 == 1, y1 * x2 * y3 == 1, y1 * y2 * x3 == 1, -x1 * x2 * x3 == 1]
        cl_best = max(cl_best, sum(sat))
        cl_all += all(sat)
A.check("s67-25", "64 local assignments: #passing all four clauses; best share", (64, 0, Fraction(3, 4)),
        (2 ** 6, cl_all, Fraction(cl_best, 4)))

# exact Pauli algebra over Q[i]: complex = (re, im) of Fractions


def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def ca(a, b):
    return (a[0] + b[0], a[1] + b[1])


Z0 = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))
I2 = [[ONE, Z0], [Z0, ONE]]
X2 = [[Z0, ONE], [ONE, Z0]]
Y2 = [[Z0, (Fraction(0), Fraction(-1))], [(Fraction(0), Fraction(1)), Z0]]


def kron(A_, B_):
    n, m_ = len(A_), len(B_)
    return [[cm(A_[i // m_][j // m_], B_[i % m_][j % m_]) for j in range(n * m_)] for i in range(n * m_)]


def mat_mul(A_, B_):
    n = len(A_)
    out = []
    for i in range(n):
        row = []
        for j in range(n):
            s = Z0
            for k in range(n):
                if A_[i][k] != Z0 and B_[k][j] != Z0:
                    s = ca(s, cm(A_[i][k], B_[k][j]))
            row.append(s)
        out.append(row)
    return out


def scal(c, A_):
    return [[cm(c, x) for x in row] for row in A_]


def madd(A_, B_):
    return [[ca(x, y) for x, y in zip(r, s)] for r, s in zip(A_, B_)]


def k3(a, b, c):
    return kron(kron(a, b), c)


XYY, YXY, YYX, XXX = k3(X2, Y2, Y2), k3(Y2, X2, Y2), k3(Y2, Y2, X2), k3(X2, X2, X2)
MINUS = (Fraction(-1), Fraction(0))
mXXX = scal(MINUS, XXX)
prod3 = mat_mul(mat_mul(XYY, YXY), YYX)
ops = (XYY, YXY, YYX, mXXX)
commute = all(mat_mul(P_, Q_) == mat_mul(Q_, P_) for P_ in ops for Q_ in ops)
I8 = k3(I2, I2, I2)
half = (Fraction(1, 2), Fraction(0))
proj = I8
for g in (XYY, YXY, YYX):
    proj = mat_mul(proj, scal(half, madd(I8, g)))
trace = Z0
for i in range(8):
    trace = ca(trace, proj[i][i])
A.check("s67-26", "(+XYY)(+YXY)(+YYX) = -XXX; the four signed operators commute; rank of the joint +1 eigenspace "
        "of the first three; -XXX acts as +1 on it; Y X Y = -X",
        (True, True, 1, True, True),
        (prod3 == mXXX, commute, trace[0] if trace[1] == 0 else None, mat_mul(mXXX, proj) == proj,
         mat_mul(mat_mul(Y2, X2), Y2) == scal(MINUS, X2)))

# ---------------------------------------------------------------- Bose / Fermi split of 64 x 64
orbits = {}
for u in range(64):
    for v in range(64):
        orbits.setdefault(frozenset((u, v)), []).append((u, v))
sym = len(orbits)                                     # one symmetric vector per swap orbit
anti = sum(1 for o in orbits.values() if len(o) == 2)  # antisymmetric vectors need two distinct slots
diag_b = sum(1 for o in orbits.values() if len(o) == 1)
# an antisymmetric vector |u,v> - |v,u> on a diagonal slot u = v is the zero vector
diag_f = sum(1 for o in orbits.values() if len(o) == 1 and o[0] != (o[0][1], o[0][0]))
A.check("s67-27", "64 x 64; dim symmetric; dim antisymmetric; C(65,2); C(64,2); diagonal in Bose; diagonal in Fermi; "
        "difference; C(9,2) + C(8,2) for C^8 x C^8",
        (4096, 2080, 2016, 2080, 2016, 64, 0, 64, (36, 28, 64)),
        (64 * 64, sym, anti, comb(65, 2), comb(64, 2), diag_b, diag_f, sym - anti, (comb(9, 2), comb(8, 2), comb(9, 2) + comb(8, 2))))

# ---------------------------------------------------------------- HOM: a+ -> c+ + d+, b+ -> c+ - d+


def two_photon(sign):
    """Expand (c + d)(c - d) with c d = sign * d c; returns {(n_c, n_d): coefficient}
    and drops terms with a squared operator when sign = -1 (fermions)."""
    terms = {}
    for f1, w1 in (("c", 1), ("d", 1)):
        for f2, w2 in (("c", 1), ("d", -1)):
            coef = w1 * w2
            if f1 == f2:
                if sign == -1:
                    continue
                key = (2, 0) if f1 == "c" else (0, 2)
            else:
                key = (1, 1)
                if f1 == "d":           # bring to normal order c d
                    coef *= sign
            terms[key] = terms.get(key, 0) + coef
    return {k: v for k, v in terms.items() if v != 0}


def same_port(terms, boson=True):
    w = {k: Fraction(v * v * (factorial(k[0]) * factorial(k[1]) if boson else 1)) for k, v in terms.items()}
    tot = sum(w.values())
    return sum(x for k, x in w.items() if k != (1, 1)) / tot


bose, fermi = two_photon(+1), two_photon(-1)
classical = Fraction(sum(1 for p1 in "cd" for p2 in "cd" if p1 == p2), 4)
static = Fraction(2, 3)
A.check("s67-28", "same-port share: classical; boson; fermion; static Bose-Einstein (2 of 3 states) and percent; "
        "boson amplitudes; fermion amplitudes",
        (Fraction(1, 2), 1, 0, Fraction(2, 3), "66.67", {(2, 0): 1, (0, 2): -1}, {(1, 1): -2}),
        (classical, same_port(bose), same_port(fermi, boson=False), static, percent(static, 2), bose, fermi))
A.check("s67-29", "cross-section: 1854 / 343 to 2 places; (7/8)^3", ("5.41", Fraction(343, 512)),
        (round_decimal(Fraction(1854, 343), 2), Fraction(7, 8) ** 3))

A.finish()
