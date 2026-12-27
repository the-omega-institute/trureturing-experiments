"""Height sieve on the fifteen leaf circles of Appendix J.3.2 (python-flint 0.9.0).

For each circle (coordinates from leaf_circles.py) the program

1. builds the primitive quartic f of z^2 det(DQ), the degree-twelve polynomial J
   of the discriminant of the characteristic polynomial of DQ, and an integer N
   divisible by every prime at which Lemma 5 of leaf-circle-residues.md might
   not apply to a root of f;
2. checks that at every rational parameter, including infinity, any three of
   the four anchors are independent and the three mixed Gram minors are
   nonzero, so that a table with rational readings has rational lines;
3. runs the sieve over all reduced t = a/b with max(|a|, b) <= B (default
   B = 2000): after all primes of N are removed from |b^4 f(a/b)|, the rest
   must be a square;
4. checks the local obstructions at t = infinity on all fifteen circles and at
   t = 1/106 on the original circle (2,3).

Run from the repository root (about one minute):

    python3 experiments/quantum-geometry/appendix-j-tight-frames/leaf-height-sieve.py
"""
import sys
from fractions import Fraction as F
from itertools import compress
from math import gcd, isqrt, lcm, prod

from flint import fmpq_poly, nmod_poly

from leaf_circles import circles, det3, inv3, primitive, coeffs, fq
from seven_slot import Checker, hilbert, anchor, NORM

B = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
ck = Checker()


def nd(x):
    """|numerator * denominator| of a nonzero rational (or fmpq)."""
    x = F(int(x.p), int(x.q)) if hasattr(x, "q") else F(x)
    return abs(x.numerator * x.denominator)


def qcontent(p):
    cs = [F(int(x.p), int(x.q)) for x in p.coeffs()]
    den = 1
    for x in cs:
        den = lcm(den, x.denominator)
    g = 0
    for x in cs:
        g = gcd(g, int(x * den))
    return F(g, den)


def rad_divides(n, N):
    """Every prime factor of the integer n divides N (no factorization needed)."""
    n = abs(n)
    g = gcd(n, N)
    while g != 1:
        while n % g == 0:
            n //= g
        g = gcd(n, N)
    return n == 1


def no_rational_zero(p):
    """p is a nonzero polynomial over Q without rational roots."""
    if p == 0:
        return False
    return all(fac.degree() != 1 for fac, _ in primitive(p).factor()[1])


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def diag3(m):
    """Diagonal entries of a congruent diagonalization of a nonsingular 3x3 symmetric matrix."""
    a = [[F(x) for x in row] for row in m]
    out = []
    for c in range(3):
        if a[c][c] == 0:
            j = next(j for j in range(c + 1, 3) if a[c][j] != 0)
            for r in range(3):          # x_c -> x_c + x_j keeps the form nonsingular
                a[r][c] += a[r][j]
            for r in range(3):
                a[c][r] += a[j][r]
            if a[c][c] == 0:
                for r in range(3):
                    a[r][c] -= 2 * a[r][j]
                for r in range(3):
                    a[c][r] -= 2 * a[j][r]
        piv = a[c][c]
        out.append(piv)
        for r in range(c + 1, 3):
            f = a[r][c] / piv
            for s in range(c, 3):
                a[r][s] -= f * a[c][s]
        for s in range(c + 1, 3):
            a[c][s] = F(0)
            a[s][c] = F(0)
    return out


def cone_split(K, p):
    """The conic x^T K x = 0 has a point over Q_p (p = -1: over R)."""
    k1, k2, k3 = diag3(K)
    return hilbert(-k1 * k3, -k2 * k3, p) == 1


# ---------------------------------------------------------------- 1. forms
rows = []
CIRC = circles()
for c in CIRC:
    lab = c.label()
    MQ = c.MQ
    z2 = c.z * c.z
    tr = MQ[0][0] + MQ[1][1] + MQ[2][2]
    e2 = (MQ[0][0] * MQ[1][1] - MQ[0][1] * MQ[1][0] + MQ[0][0] * MQ[2][2] - MQ[0][2] * MQ[2][0]
          + MQ[1][1] * MQ[2][2] - MQ[1][2] * MQ[2][1])
    d3 = det3(MQ)
    b1, b2, b3 = -tr, e2, -d3          # characteristic polynomial x^3 + b1 x^2 + b2 x + b3 of z^2 DQ
    disc = b1 * b1 * b2 * b2 - 4 * b2 ** 3 - 4 * b1 ** 3 * b3 - 27 * b3 * b3 + 18 * b1 * b2 * b3
    delta, r = divmod(disc, z2 ** 3)   # disc(charpoly(DQ)) z^6
    G = c.fz
    f = primitive(G)
    J = primitive(delta)
    ck(lab + ": deg f = 4, f irreducible, disc f != 0, deg J = 12",
       r == 0 and f.degree() == 4 and len(f.factor()[1]) == 1 and f.factor()[1][0][1] == 1
       and f.discriminant() != 0 and J.degree() == 12)
    lead = int(f.leading_coefficient())
    resz = fmpq_poly(f).resultant(c.z)
    resJ = int(f.resultant(J))
    nums = [nd(qcontent(G)), nd(qcontent(delta)), abs(lead), abs(int(f.discriminant())), nd(resz), abs(resJ)]
    denzv = 1
    for p in c.N:
        for x in p.coeffs():
            denzv = lcm(denzv, int(x.q))
    if c.sign == 1:
        N = 2 * 3 * 7 * 73 * 7884 * 219
    else:
        denQ = 1
        for row in c.Q:
            for x in row:
                denQ = lcm(denQ, F(x).denominator)
        N = 2 * nd(det3(c.Q)) * nd(c.k) * denQ
    for x in nums:
        N *= x
    N *= denzv
    denD0 = 1
    for row in c.D0:
        for x in row:
            denD0 = lcm(denD0, F(x).denominator)
    denQ = 1
    for row in c.Q:
        for x in row:
            denQ = lcm(denQ, F(x).denominator)
    ck(lab + ": resultants nonzero; 2, det Q, denominators of Q, D0, z v divide N",
       resz != 0 and resJ != 0 and N % 2 == 0 and rad_divides(nd(det3(c.Q)), N)
       and rad_divides(denQ, N) and rad_divides(denD0, N) and rad_divides(denzv, N)
       and rad_divides(nd(c.k), N))
    rows.append((c, lab, coeffs(f)[::-1], N))

# ---------------------------------------------------------------- 2. rational readings give rational lines
for c, lab, cs, N in rows:
    if c.sign == 1:
        fixed = [[fq(F(x)) for x in anchor(i)] for i in range(1, 5) if i != c.leaf]
        idx = [i for i in range(1, 5) if i != c.leaf]
    else:
        rest = sorted(set(range(1, 5)) - {c.leaf, c.centre})
        idx = [c.centre] + rest
        fixed = [[fq(F(int(a == b))) for a in range(3)] for b in range(3)]
    Qm = c.Q
    # Gram entries times z where the leaf occurs (anchors of the original circles have q-norm 1)
    def ip(x, y):
        return sum(x[a] * fq(Qm[a][b]) * y[b] for a in range(3) for b in range(3))
    vec = {i: fixed[k] for k, i in enumerate(idx)}
    zN = c.N                                     # z v(t)
    def g(i, j):
        """(Gram entry, number of factors 1/z)"""
        if i == c.leaf and j == c.leaf:
            return fq(F(1)), 0
        if i == c.leaf:
            return ip(zN, vec[j]), 1
        if j == c.leaf:
            return ip(vec[i], zN), 1
        return ip(vec[i], vec[j]), 0
    ok = True
    allI = [1, 2, 3, 4]
    for (a, b, cc, dd) in [(1, 2, 3, 4), (1, 3, 2, 4), (1, 4, 2, 3)]:
        (x1, e1), (x2, e2_) = g(a, cc), g(b, dd)
        (x3, e3), (x4, e4) = g(a, dd), g(b, cc)
        P = x1 * x2 - x3 * x4                    # z * minor, degree <= 2
        ok = ok and e1 + e2_ == 1 and e3 + e4 == 1 and P.degree() == 2 and no_rational_zero(P)
    for omit in allI:
        tri = [i for i in allI if i != omit]
        M = [[g(i, j) for j in tri] for i in tri]
        if c.leaf in tri:
            # scale the row and the column of the leaf by z; the leaf diagonal entry 1 becomes z^2
            Mz = [[c.z * c.z if tri[r] == c.leaf and tri[s] == c.leaf else M[r][s][0] for s in range(3)]
                  for r in range(3)]
            P = det3(Mz)                         # z^2 * det, degree <= 4
            ok = ok and P.degree() == 4 and no_rational_zero(P)
        else:
            ok = ok and det3([[x[0] for x in r] for r in M]) != 0
    ck(lab + ": anchors pairwise and triply independent, mixed minors nonzero at every rational t and at infinity", ok)

# ---------------------------------------------------------------- 3. the sieve
SP = primes_upto(10 ** 5)
LS = 4000                                       # primes of the auxiliary sieve
W = 2 * B + 1
ONES, ZEROS = b"\x01" * W, b"\x00" * W
FLIP = bytes.maketrans(b"\x00\x01", b"\x01\x00")
M2 = 63 * 65 * 11
SQM = bytearray(M2)
for i in range(M2):
    SQM[i * i % M2] = 1
SQ64 = bytearray(64)
for i in range(64):
    SQ64[i * i % 64] = 1

COPRIME = sum(1 for b0 in range(1, B + 1) for a in range(-B, B + 1) if gcd(a, b0) == 1)
total = 0
found = {}
for c, lab, cs, N in rows:
    c4, c3, c2, c1, c0 = cs
    small, C = [], N
    for p in SP:
        if C % p == 0:
            small.append(p)
            while C % p == 0:
                C //= p
    Ns = prod(small)                             # N = (primes below 10^5) * C, C not factored
    # auxiliary primes l not dividing N: l || f(a,b) is excluded by Lemma 5
    aux = []
    for l in SP:
        if l > LS:
            break
        if N % l == 0:
            continue
        P = nmod_poly(cs[::-1], l)
        assert P.degree() == 4
        for r, m in P.roots():
            r = int(r)
            assert m == 1
            l2 = l * l
            fr = (((c4 * r + c3) * r + c2) * r + c1) * r + c0
            dfr = ((4 * c4 * r + 3 * c3) * r + 2 * c2) * r + c1
            aux.append((l, r, l2, (r - fr * pow(dfr, -1, l2)) % l2))
    count, out = 1 + COPRIME, []            # 1 for the parameter at infinity, treated in Section 4
    for b in range(1, B + 1):
        S = bytearray(W)                         # S[a + B] = 1: some aux prime divides f(a,b) exactly once
        for l, r, l2, r2 in aux:
            if b % l == 0:
                continue
            s1 = (r * b + B) % l
            S[s1::l] = ONES[:(W - 1 - s1) // l + 1]
            s2 = (r2 * b + B) % l2
            if s2 < W:
                S[s2::l2] = ZEROS[:(W - 1 - s2) // l2 + 1]
        n3, n2, n1, n0 = c3 * b, c2 * b * b, c1 * b ** 3, c0 * b ** 4
        acc, m, res, rest = 1, 0, 1, []
        for i in compress(range(W), S.translate(FLIP)):
            a = i - B
            if gcd(a, b) != 1:
                continue
            v = (((c4 * a + n3) * a + n2) * a + n1) * a + n0
            if v < 0:
                v = -v
            gg = gcd(v, Ns)
            while gg != 1:
                v //= gg
                gg = gcd(v, gg)
            if SQ64[v & 63] and SQM[v % M2] and isqrt(v) ** 2 == v:
                out.append((a, b))               # C-part removal cannot spoil a square
                continue
            acc *= v
            m += 1
            if m == 8:
                res, acc, m = res * acc % C, 1, 0
            rest.append(a)
        if gcd(res * acc % C, C) != 1:           # a prime of C divides some value: redo this row exactly
            for a in rest:
                v = abs((((c4 * a + n3) * a + n2) * a + n1) * a + n0)
                gg = gcd(v, N)
                while gg != 1:
                    v //= gg
                    gg = gcd(v, gg)
                if isqrt(v) ** 2 == v:
                    out.append((a, b))
    total += count
    found[lab] = sorted(F(a, b) for a, b in out)

EXPECT = {"original (2,3)": [F(0), F(1, 106)], "original (4,2)": [F(-14, 25), F(0)],
          "original (4,3)": [F(0), F(57, 1762)]}
for c, lab, cs, N in rows:
    exp = EXPECT.get(lab, [F(0)] if c.sign == 1 else [])
    if B < 1762 and lab == "original (4,3)":
        exp = [F(0)]
    ck.eq(lab + ": finite parameters passing the sieve, H(t) <= %d" % B, [str(x) for x in found[lab]],
          [str(x) for x in exp])
if B == 2000:
    ck.eq("labelled parameters with H(t) <= 2000, infinity included", total, 72995280)
print("labelled parameters:", total)

# ---------------------------------------------------------------- 4. local obstructions
INF = {"original (1,2)": 22567, "original (1,3)": "real", "original (1,4)": 13, "original (2,1)": 19,
       "original (2,3)": "real", "original (2,4)": 227, "original (3,1)": 59, "original (3,2)": 105449,
       "original (3,4)": 23, "original (4,1)": 13, "original (4,2)": 443, "original (4,3)": 1123,
       "reversed (1,2)": 55987, "reversed (3,4)": 88219455097, "reversed (4,3)": 241}


def fibre(c, t):
    """(det D, K) at the rational parameter t (t = None: infinity, v = d u - e)."""
    if t is None:
        v = [c.d * c.u[i] - c.e[i] for i in range(3)]
        D = [[c.D0[a][b] - v[a] * v[b] for b in range(3)] for a in range(3)]
    else:
        D = c.D_at(t)
    dD = det3(D)
    if dD == 0:
        return dD, None
    Hm = inv3(D)
    return dD, [[F(c.Q[a][b]) - Hm[a][b] for b in range(3)] for a in range(3)]


for c, lab, cs, N in rows:
    dD, K = fibre(c, None)
    want = INF[lab]
    if want == "real":
        ck(lab + ": at t = infinity det D < 0, so D is not a sum of real squares", dD < 0)
    else:
        ck(lab + ": at t = infinity the first cone has no point over Q_%d" % want,
           K is not None and dD > 0 and not cone_split(K, want))
c23 = next(c for c in CIRC if c.label() == "original (2,3)")
dD, K = fibre(c23, F(1, 106))
ck("original (2,3), t = 1/106: the first cone has no point over Q_13", K is not None and not cone_split(K, 13))
ck.finish()
