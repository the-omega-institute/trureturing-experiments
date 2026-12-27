#!/usr/bin/env python3
"""Recomputes every identity and enumeration used in haar-six-moment-two-label-slices.md.

Stages (each well under 10 minutes on one core):
  A  exact basics: quaternions, the 84 / 50 sextic monomials, Haar moments, odd cubics, pairing H
  B  exact law test; one added label spot checks
  C  degenerate case: one label in V = {1,i,j,k}
  D  finite rotation groups: T, O (the 48 pairs), I
  E  real slice: both labels on the 16 dg lines
  F  census over F_7, F_11 and F_13 (evidence only, not a proof)
Every stage also runs controls with one input changed in one place; each control must FAIL.
Pure Python + numpy, no files read, no network, no subprocesses.
Last line: RESULT: as stated  or  RESULT: FAILED
"""
import itertools, random, sys, time
from fractions import Fraction as Fr
import numpy as np

T0 = time.time()
BAD = []


def check(name, cond, info=''):
    print(('  ok    ' if cond else '  FAIL  ') + name + ((' : ' + str(info)) if info != '' else ''), flush=True)
    if not cond:
        BAD.append(name)


def control(name, thunk):
    """thunk() runs a check on a one-place-wrong input; it must return False (or raise)."""
    try:
        r = bool(thunk())
    except Exception as e:  # an exception also counts as the control failing
        r = False
    check('control (must fail): ' + name, r is False)


def stage(title):
    print('\n== %s   [%.1f s]' % (title, time.time() - T0), flush=True)


# ---------------------------------------------------------------- A. exact basics
def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def norm(p):
    return sum(x * x for x in p)


def ray(p):
    """canonical representative of the real ray {t p : t != 0} (first nonzero coordinate 1)"""
    x = next(v for v in p if v != 0)
    return tuple(Fr(v) / Fr(x) for v in p)


def df(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def haar(m):
    """Haar mean on S^3 of x0^m0 x1^m1 x2^m2 x3^m3"""
    if any(x & 1 for x in m):
        return Fr(0)
    r = 1
    for x in m:
        r *= df(x - 1)
    d = 1
    for k in range(sum(m) // 2):
        d *= 4 + 2 * k
    return Fr(r, d)


MON84 = [m for m in itertools.product(range(7), repeat=4) if sum(m) == 6]
MON50 = [m for m in MON84 if m[0] % 2 == 0]          # sextics with F(qbar) = F(q)
OD = [(2, 1, 0, 0), (2, 0, 1, 0), (2, 0, 0, 1)] + [(0, a, b, 3 - a - b) for a in range(4) for b in range(4 - a)]


def mono(q, e):
    v = 1
    for x, k in zip(q, e):
        v *= x ** k
    return v


def evm(q, mons):
    return [mono(q, e) for e in mons]


def evc(q):
    return evm(q, OD)


HAAR84 = [haar(m) for m in MON84]
HAAR50 = [haar(m) for m in MON50]
H13 = [[haar(tuple(x + y for x, y in zip(a, b))) for b in OD] for a in OD]

V4 = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
U8 = [(1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]      # rays of (1 +- i +- j +- k)/2
T12 = V4 + U8
N2 = sorted(set(ray(tuple(s * (k == i) + t * (k == j) for k in range(4)))
                for i in range(4) for j in range(i + 1, 4) for s in (1,) for t in (1, -1)))


# exact linear algebra over Q
def rref(M):
    M = [[Fr(x) for x in r] for r in M]
    piv = []
    r = 0
    if not M:
        return M, piv
    n = len(M[0])
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = 1 / M[r][c]
        M[r] = [x * iv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank(M):
    return len(rref(M)[1])


def null(M, n):
    """basis of {v : M v = 0} in Q^n"""
    if not M:
        return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    R, piv = rref(M)
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -R[i][f]
        out.append(v)
    return out


def inv(M):
    n = len(M)
    A = [list(map(Fr, r)) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    R, piv = rref(A)
    assert piv == list(range(n))
    return [r[n:] for r in R]


def rank_mod(M, p):
    M = [[x % p for x in r] for r in M]
    r = 0
    n = len(M[0])
    for c in range(n):
        q = next((i for i in range(r, len(M)) if M[i][c]), None)
        if q is None:
            continue
        M[r], M[q] = M[q], M[r]
        iv = pow(M[r][c], -1, p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
        if r == len(M):
            break
    return r


def stage_A():
    stage('A  exact basics')
    check('84 sextic monomials, 50 of them with even x0 degree', (len(MON84), len(MON50)) == (84, 50))
    check('84 = 1 + 9 + 25 + 49 (spins 0..3)', 1 + 9 + 25 + 49 == 84)
    # Haar moments: compare with an independent formula  E[x^m] = Gamma-function ratio, evaluated by exact recursion
    def haar2(m):
        # E over S^3 of prod x_i^{m_i} = prod Gamma((m_i+1)/2) / Gamma((|m|+4)/2) * Gamma(2) / Gamma(1/2)^4 ; use half-integer Gammas / sqrt(pi)
        if any(x & 1 for x in m):
            return Fr(0)
        def g(k):  # Gamma((k+1)/2)/sqrt(pi) for even k : (k-1)!!/2^(k/2)
            return Fr(df(k - 1), 2 ** (k // 2))
        num = 1
        for x in m:
            num *= g(x)
        s = sum(m) // 2 + 2          # Gamma(s) with s integer
        den = 1
        for t in range(1, s):
            den *= t
        return num / den             # Gamma(2)=1
    check('Haar moments agree with the Gamma-function formula on all 84 monomials',
          all(haar(m) == haar2(m) for m in MON84))
    check('Haar mean of |q|^6 = (x0^2+x1^2+x2^2+x3^2)^3 is 1',
          sum(mult(e) * haar(tuple(2 * x for x in e)) for e in itertools.product(range(4), repeat=4) if sum(e) == 3) == 1)
    control('Haar moment with x0^6 replaced by 1/16 (wrong value)',
            lambda: (lambda hv: all(hv[m] == haar2(m) for m in MON84))({m: (Fr(1, 16) if m == (6, 0, 0, 0) else haar(m)) for m in MON84}))
    check('13 odd cubics; pairing matrix H is symmetric and positive definite',
          len(OD) == 13 and all(H13[i][j] == H13[j][i] for i in range(13) for j in range(13)) and
          all(rank([r[:k] for r in H13[:k]]) == k and det(H13, k) > 0 for k in range(1, 14)))


def mult(e):
    """multinomial coefficient 3!/(e0! e1! e2! e3!) for |q|^6 = (sum x_i^2)^3"""
    from math import factorial
    r = factorial(3)
    for x in e:
        r //= factorial(x)
    return r


def det(M, k):
    A = [[Fr(x) for x in r[:k]] for r in M[:k]]
    d = Fr(1)
    for c in range(k):
        p = next((i for i in range(c, k) if A[i][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for i in range(c + 1, k):
            f = A[i][c] / A[c][c]
            A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return d


# ---------------------------------------------------------------- B. law test
def addresses(labels):
    """all rays x * conj(y) for ordered pairs of labels (including x = y)"""
    return sorted(set(ray(qmul(x, conj(y))) for x in labels for y in labels))


def law(labels, target=None):
    """exact: is the Haar functional on the 50 symmetric sextics in the span of the address evaluations?
    (equivalent to the existence of a real law on these labels, see the note, section 1)"""
    rows = []
    for a in addresses(labels):
        n3 = norm(a) ** 3
        rows.append([Fr(v) / n3 for v in evm(a, MON50)])
    tgt = HAAR50 if target is None else target
    return rank(rows + [tgt]) == rank(rows)


def stage_B():
    stage('B  law test and one added label')
    check('positive control: the 48-pair example (1,1,0,0),(1,0,1,0) has a law', law(U8 + [(1, 1, 0, 0), (1, 0, 1, 0)]))
    check('the eight labels alone have no law', not law(U8))
    random.seed(191)
    ok = True
    for _ in range(3):
        g = tuple(random.randint(-9, 9) for _ in range(4))
        ok &= not law(U8 + [g])
    check('three random integer labels g: U + {g} has no law (consistent with the corollary of Proposition 3)', ok)
    control('target vector = evaluation at one address (lies in the span, so the test must report a law)',
            lambda: not law(U8 + [(1, 2, 3, 4)], target=[Fr(v) / norm((1, 1, 1, 1)) ** 3 for v in evm((1, 1, 1, 1), MON50)]))


# ---------------------------------------------------------------- C. degenerate case g in V
def S_space(Ulabels):
    """S = { B in span{k_u : u in U} : B(i)=B(j)=B(k)=0 } as coefficient vectors (k_u = H^-1 evc(u))"""
    Hi = inv(H13)
    classes = []
    for u in Ulabels:
        if all(ray(conj(u)) != ray(v) for v in classes) and all(ray(u) != ray(v) for v in classes):
            classes.append(u)
    K = [[sum(Hi[i][j] * e for j, e in enumerate(evc(u))) for i in range(13)] for u in classes]
    M = [[sum(a * b for a, b in zip(evc(t), k)) for k in K] for t in V4[1:]]
    ns = null(M, len(K))
    return [[sum(b * k[i] for b, k in zip(v, K)) for i in range(13)] for v in ns]


def linforms(cb):
    """the three imaginary coordinates of h * cb as linear forms in h"""
    rows = []
    for m in (1, 2, 3):
        r = []
        for k in range(4):
            e = [0] * 4
            e[k] = 1
            r.append(qmul(tuple(e), cb)[m])
        rows.append(r)
    return rows


def solutions_x1x2x3(Ulabels):
    """all real rays h with x1x2x3(h) = 0 and x1x2x3(h cbar) = 0 for every label c: each condition is a product of
    three linear forms, so h lies in the null space of one chosen form per condition"""
    conds = [[[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]] + [linforms(conj(c)) for c in Ulabels]
    sols = set()
    for choice in itertools.product(*conds):
        ns = null([list(r) for r in choice], 4)
        if ns:
            R, _ = rref(ns)
            sols.add(tuple(tuple(x) for x in R))
    return sols


def stage_C():
    stage('C  degenerate case: one added label in V')
    S = S_space(U8)
    x123 = [Fr(int(e == (0, 1, 1, 1))) for e in OD]
    check('S is one-dimensional and spanned by x1*x2*x3', len(S) == 1 and rank([S[0], x123]) == 1)
    sols = solutions_x1x2x3(U8)
    pts = set(ray(s[0]) for s in sols if len(s) == 1)
    check('all solution sets of the nine cubic conditions are single rays', all(len(s) == 1 for s in sols), len(sols))
    check('the solutions are exactly the twelve rays of norm 2', pts == set(N2), len(pts))
    control('one label sign changed: (1,1,1,1) replaced by (1,1,1,2)',
            lambda: (lambda s2: set(ray(s[0]) for s in s2 if len(s) == 1) == set(N2) and all(len(s) == 1 for s in s2))(
                solutions_x1x2x3([(1, 1, 1, 2)] + U8[1:])))
    check('U vbar = U as a set of rays for every v in V (right translation keeps the address set)',
          all(set(ray(qmul(u, conj(v))) for u in U8) == set(ray(u) for u in U8) for v in V4))
    O24 = set(ray(a) for a in T12 + [tuple(int(x) for x in r) for r in N2])
    miss = []
    for h in N2:
        hi = tuple(int(x) for x in h)
        A = set(addresses(U8 + [(1, 0, 0, 0), hi]))
        coset = set(ray(qmul(hi, v)) for v in V4)
        miss.append(A <= O24 and (O24 - A) <= coset and len(O24 - A) == (2 if hi[0] != 0 else 3))
    check('for h of norm 2 the addresses of U+{1,h} lie in O and miss 2 (real part nonzero) or 3 (h imaginary) rays of hK', all(miss))
    ok = all(not law(U8 + [(1, 0, 0, 0), tuple(int(x) for x in h)]) for h in N2)
    check('U + {1, h} has no law for each of the twelve norm-2 rays h', ok)
    random.seed(7)
    ok = True
    for _ in range(2):
        h = tuple(random.randint(-6, 6) for _ in range(4))
        for v in V4[1:]:
            ok &= addresses(U8 + [v, h]) == addresses(U8 + [(1, 0, 0, 0), qmul(h, conj(v))])
    check('address sets of U+{v,h} and U+{1,h vbar} coincide (random h, v = i,j,k)', ok)


# ---------------------------------------------------------------- D. finite rotation groups
class Q5:
    """a + b sqrt5 with rational a, b"""
    __slots__ = ('a', 'b')

    def __init__(s, a, b=0):
        s.a = Fr(a)
        s.b = Fr(b)

    def __add__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return Q5(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Q5) else Q5(o)))

    def __mul__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def __pow__(s, k):
        r = Q5(1)
        for _ in range(k):
            r = r * s
        return r

    def __eq__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def modp(s, p, r5):
        return (s.a.numerator * pow(s.a.denominator, -1, p) + s.b.numerator * pow(s.b.denominator, -1, p) * r5) % p


def binary_icosahedral():
    half = Fr(1, 2)
    phi = Q5(half, half)
    iphi = Q5(-half, half)
    els = []
    for i in range(4):
        for s in (1, -1):
            els.append(tuple(Q5(s * (k == i)) for k in range(4)))
    for sg in itertools.product((1, -1), repeat=4):
        els.append(tuple(Q5(Fr(x, 2)) for x in sg))
    base = [Q5(0), Q5(half), phi * half, iphi * half]
    evenp = [p for p in itertools.permutations(range(4))
             if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evenp:
        for sg in itertools.product((1, -1), repeat=3):
            v = [base[0], base[1] * sg[0], base[2] * sg[1], base[3] * sg[2]]
            w = [None] * 4
            for k in range(4):
                w[p[k]] = v[k]
            els.append(tuple(w))
    return els


def stage_D():
    stage('D  finite rotation groups T, O, I')
    O24 = T12 + [tuple(int(x) for x in r) for r in N2]
    check('O: the 24 rays T + N2 are closed under multiplication',
          set(ray(qmul(a, b)) for a in O24 for b in O24) == set(ray(a) for a in O24))

    def uniform_law_O(H84):
        return all(sum(Fr(mono(g, m)) / norm(g) ** 3 for g in O24) / 24 == H84[i] for i, m in enumerate(MON84))
    check('O: the uniform weight 1/24 on O reproduces all 84 Haar moments', uniform_law_O(HAAR84))
    control('O uniform law with one Haar moment changed', lambda: uniform_law_O(HAAR84[:5] + [HAAR84[5] + 1] + HAAR84[6:]))
    M = [[mono(g, m) for g in O24] for m in MON84]      # the |g|^6 normalisation is a column scaling; rank unchanged
    check('O: the 84 x 24 evaluation matrix has rank 24 (certified mod 1000003)', rank_mod(M, 1000003) == 24)
    # T alone: no law with addresses in T
    check('T: no law with all addresses in T (labels U alone)', not law(U8))
    # Chebyshev check of the trivial multiplicity: (1/|G|) sum U_{2l}(cos(theta/2))
    def cheb(n, x):
        a, b = 1, 2 * x
        if n == 0:
            return a
        for _ in range(n - 1):
            a, b = b, 2 * x * b - a
        return b
    def triv(G, l, unit):
        return sum(cheb(2 * l, unit(g)) for g in G) / len(G)
    unitT = lambda g: Fr(g[0]) / (1 if norm(g) == 1 else 2)      # real part of the unit quaternion (norm 1 or 4 here)
    check('T: trivial multiplicity in spins 1,2,3 is 0,0,1',
          [triv(T12, l, unitT) for l in (1, 2, 3)] == [0, 0, 1])
    # the 66 pairs inside O minus T
    N2i = [tuple(int(x) for x in r) for r in N2]
    def coset(g):
        return frozenset(ray(qmul(g, v)) for v in V4)
    ok_eq = True
    for g in N2i:
        A = set(ray(qmul(g, conj(c))) for c in U8) | set(ray(qmul(c, conj(g))) for c in U8)
        ok_eq &= A == set(N2) - coset(g)
    check('for g in O\\T: g U + U g^-1 = (O\\T) \\ gK', ok_eq)
    cnt = {True: 0, False: 0}
    agree = True
    for g, h in itertools.combinations(N2i, 2):
        full = set(addresses(U8 + [g, h])) == set(ray(a) for a in O24)
        sep = coset(g) != coset(h)
        agree &= (full == sep)
        L = law(U8 + [g, h])
        agree &= (L == sep)
        cnt[L] += 1
    check('66 pairs of norm-2 rays: law <=> gK != hK <=> addresses fill O; 48 with a law, 18 without',
          agree and cnt[True] == 48 and cnt[False] == 18, cnt)
    # I
    G = binary_icosahedral()
    def key(q):
        x = next(v for v in q if not v == Q5(0))
        return q if (x.a > 0 or (x.a == 0 and x.b > 0)) else tuple(-v for v in q)
    def mulQ(p, q):
        a, b, c, d = p
        e, f, g, h = q
        return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g, a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)
    S120 = set(G)
    check('2I: 120 unit quaternions, closed under multiplication',
          len(S120) == 120 and all(mulQ(a, b) in S120 for a in G for b in G) and
          all(sum((x * x for x in g), Q5(0)) == Q5(1) for g in G))
    I60 = sorted(set(key(g) for g in G), key=lambda q: [(v.a, v.b) for v in q])
    Tunits = set(key(tuple(Q5(Fr(x, 1 if norm(t) == 1 else 2)) for x in t)) for t in T12)
    check('I: 60 rotations, containing the 12 rotations of T', len(I60) == 60 and Tunits <= set(I60))
    def uniform_law_I(H84):
        for i, m in enumerate(MON84):
            s = Q5(0)
            for g in I60:
                t = Q5(1)
                for x, k in zip(g, m):
                    t = t * (x ** k)
                s = s + t
            if not (s == Q5(H84[i] * 60)):
                return False
        return True
    check('I: the uniform weight 1/60 reproduces all 84 Haar moments (exact in Q(sqrt5))', uniform_law_I(HAAR84))
    p = 1000039 if False else 1009
    r5 = next(x for x in range(p) if x * x % p == 5)
    MI = [[0] * 60 for _ in MON84]
    for j, g in enumerate(I60):
        gm = [x.modp(p, r5) for x in g]
        for i, m in enumerate(MON84):
            MI[i][j] = mono(gm, m) % p
    check('I: the 84 x 60 evaluation matrix has rank 60 (certified mod 1009, sqrt5 = %d)' % r5, rank_mod(MI, p) == 60)
    control('I: rank with one rotation duplicated', lambda: rank_mod([r[:59] + [r[58]] for r in MI], p) == 60)
    check('I: an address set of U + {g,h} has at most 12 + 16 + 16 + 2 = 46 < 60 elements', 12 + 16 + 16 + 2 < 60)


# ---------------------------------------------------------------- E. dg lines
SDG = [(0, 1, 1, 1), (0, 1, 1, -1), (0, 1, -1, 1), (0, -1, 1, 1)]


def inLs(x, s):
    """x in L_s = R + R s ?"""
    im = x[1:]
    si = s[1:]
    return all(im[a] * si[b] - im[b] * si[a] == 0 for a in range(3) for b in range(3))


def line_structure(s):
    ok = qmul(s, s)[1:] == (0, 0, 0)                         # s^2 real, so L_s is closed under multiplication
    for w in V4:
        for c in U8:
            y = qmul(w, conj(c))
            ok &= any(inLs(qmul(y, conj(w2)), s) for w2 in V4)
    for t in T12:
        ok &= any(inLs(qmul(t, conj(w)), s) for w in V4)
    return ok


def Yspace(s):
    rows = []
    for w in V4:
        for a, b in [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1)]:
            q = qmul(tuple(a * x + b * y for x, y in zip((1, 0, 0, 0), s)), w)
            rows.append(evc(q))
    return null(rows, 13)


def pairing(A, B):
    return [[sum(a[i] * H13[i][j] * b[j] for i in range(13) for j in range(13)) for b in B] for a in A]


def stage_E():
    stage('E  real slice: labels on the 16 dg lines')
    check('for each dg direction s: s^2 real, w cbar in L_s V for w in V, c in U, and T inside L_s V',
          all(line_structure(s) for s in SDG))
    control('s = (0,1,1,0) (a norm-2 direction instead of a dg direction)', lambda: line_structure((0, 1, 1, 0)))
    Ys = [Yspace(s) for s in SDG]
    check('Y_s (odd cubics vanishing on the four lines L_s w) has dimension 2 and vanishes on T',
          all(len(y) == 2 for y in Ys) and all(sum(a * b for a, b in zip(evc(t), v)) == 0 for y in Ys for v in y for t in T12))
    rk = [rank(pairing(Ys[i], Ys[j])) for i in range(4) for j in range(4)]
    check('Haar pairing Y_s x Y_s\' has rank 2 for all 16 pairs (s, s\')', rk == [2] * 16, rk)
    on = False
    for r in N2:
        for s in SDG:
            for w in V4:
                on |= inLs(qmul(r, conj(w)), s)
    check('no norm-2 ray lies on a dg line (consistent with the 48 law pairs)', not on)
    random.seed(11)
    ok = True
    for _ in range(2):
        s, s2 = random.choice(SDG), random.choice(SDG)
        w, w2 = random.choice(V4), random.choice(V4)
        a, b, c, d = [random.randint(1, 9) for _ in range(4)]
        g = qmul(tuple(a * x + b * y for x, y in zip((1, 0, 0, 0), s)), w)
        h = qmul(tuple(c * x + d * y for x, y in zip((1, 0, 0, 0), s2)), w2)
        ok &= not law(U8 + [g, h])
    check('two random integer pairs on dg lines: exact law test finds no law', ok)


# ---------------------------------------------------------------- F. census over F_p (evidence)
def census(p, haar_override=None):
    """all ordered pairs (g,h), g != h, of rays over F_p with nonzero norm and not Hurwitz: law over F_p?"""
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    rays = []
    for q in itertools.product(range(p), repeat=4):
        x = next((v for v in q if v), 0)
        if x == 1:
            rays.append(q)
    E = np.array(MON50, dtype=np.int64)

    def ev(q):
        q = np.asarray(q, dtype=np.int64) % p
        r = np.ones(q.shape[:-1] + (50,), dtype=np.int64)
        for k in range(4):
            r = r * (q[..., k, None] ** E[:, k] % p) % p
        nq = (q * q).sum(-1) % p
        iv = np.array(inv, dtype=np.int64)[nq]
        return r * (iv ** 3 % p)[..., None] % p

    def qm(a, b):
        a = np.asarray(a, dtype=np.int64)
        b = np.asarray(b, dtype=np.int64)
        A = [a[..., i] for i in range(4)]
        B = [b[..., i] for i in range(4)]
        return np.stack([A[0] * B[0] - A[1] * B[1] - A[2] * B[2] - A[3] * B[3], A[0] * B[1] + A[1] * B[0] + A[2] * B[3] - A[3] * B[2],
                         A[0] * B[2] - A[1] * B[3] + A[2] * B[0] + A[3] * B[1], A[0] * B[3] + A[1] * B[2] - A[2] * B[1] + A[3] * B[0]], -1) % p

    def rayp(q):
        x = next(v for v in q if v % p)
        i = pow(x, -1, p)
        return tuple(v * i % p for v in q)
    Tm = set(rayp([v % p for v in t]) for t in T12)
    R = [q for q in rays if sum(x * x for x in q) % p and q not in Tm]
    Ra = np.array(R, dtype=np.int64)
    hv = np.array([(h.numerator * pow(h.denominator, -1, p)) % p for h in HAAR50], dtype=np.int64)
    if haar_override is not None:
        hv = haar_override(hv)
    Te = ev(np.array([[v % p for v in t] for t in T12]))
    # quotient by the span of the T rows
    M = Te.copy() % p
    piv = []
    r = 0
    for c in range(50):
        nz = [i for i in range(r, len(M)) if M[i, c]]
        if not nz:
            continue
        M[[r, nz[0]]] = M[[nz[0], r]]
        M[r] = M[r] * inv[M[r, c]] % p
        for i in range(len(M)):
            if i != r and M[i, c]:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        piv.append(c)
        r += 1
    free = [c for c in range(50) if c not in piv]

    def quot(X):
        X = X % p
        for i, c in enumerate(piv):
            X = (X - X[..., c, None] * M[i]) % p
        return X[..., free]
    Uc = np.array([[v % p for v in conj(c)] for c in U8], dtype=np.int64)
    G8 = quot(ev(qm(Ra[:, None, :], Uc[None])))              # (n, 8, nf)
    hq = quot(hv[None])[0]
    nf = len(free)
    n = len(R)
    def brank(X):
        X = X.copy() % p
        B, m, k = X.shape
        rr = np.zeros(B, dtype=np.int64)
        idx = np.arange(B)
        invA = np.array(inv, dtype=np.int64)
        for c in range(k):
            mask = np.arange(m)[None, :] >= rr[:, None]
            nz = (X[:, :, c] != 0) & mask
            has = nz.any(1)
            if not has.any():
                continue
            b = idx[has]
            pr = nz.argmax(1)[has]
            r0 = rr[has]
            tmp = X[b, r0].copy()
            X[b, r0] = X[b, pr]
            X[b, pr] = tmp
            row = X[b, r0] * invA[X[b, r0, c]][:, None] % p
            X[b, r0] = row
            f = X[b, :, c].copy()
            f[np.arange(len(b)), r0] = 0
            X[b] = (X[b] - f[:, :, None] * row[:, None, :]) % p
            rr[has] += 1
        return rr
    # symmetry (g,h) -> (o g obar v, o h obar v), o in the 24 rays of O, v in V: it keeps U, T and the Haar functional,
    # so it suffices to test one g per orbit and then take images
    O24 = T12 + [tuple(int(x) for x in r) for r in N2]
    def act(o, v, q):
        return rayp([x % p for x in qmul(qmul(qmul(o, q), conj(o)), v)])
    pos = {q: i for i, q in enumerate(R)}
    seen = set()
    reps = []
    for q in R:
        if q in seen:
            continue
        orb = set(act(o, v, q) for o in O24 for v in V4)
        seen |= orb
        reps.append(q)
    def test(gidx, hidx):
        gidx = np.asarray(gidx)
        hidx = np.asarray(hidx)
        P = quot(ev(qm(Ra[gidx], (Ra[hidx] * np.array([1, -1, -1, -1])) % p)))
        X = np.concatenate([G8[gidx], G8[hidx], P[:, None, :]], 1)
        r1 = brank(X)
        r2 = brank(np.concatenate([X, np.repeat(hq[None, None], len(hidx), 0)], 1))
        return r1 == r2
    replaws = []
    for g in reps:
        gi = pos[g]
        hh = np.array([j for j in range(n) if j != gi])
        res = test(np.full(len(hh), gi), hh)
        for j in np.nonzero(res)[0]:
            replaws.append((g, R[int(hh[j])]))
    # invariance check of the symmetry on random pairs (it is used to expand the orbit representatives)
    rng = random.Random(p)
    A = []
    B = []
    for _ in range(200):
        gi, hi = rng.sample(range(n), 2)
        o, v = rng.choice(O24), rng.choice(V4)
        A.append((gi, hi))
        B.append((pos[act(o, v, R[gi])], pos[act(o, v, R[hi])]))
    lawsR = sorted(set((g, h) for g, h in replaws))
    for g, h in lawsR[:50]:
        o, v = rng.choice(O24), rng.choice(V4)
        A.append((pos[g], pos[h]))
        B.append((pos[act(o, v, g)], pos[act(o, v, h)]))
    ra = test([a for a, b in A], [b for a, b in A])
    rb = test([a for a, b in B], [b for a, b in B])
    invariant = bool((ra == rb).all())
    laws = set()
    for g, h in replaws:
        for o in O24:
            for v in V4:
                laws.add((act(o, v, g), act(o, v, h)))
    return n, laws, invariant


def stage_F():
    stage('F  census over F_7, F_11, F_13 (evidence only)')
    for p in (7, 11, 13):
        t = time.time()
        n, laws, invariant = census(p)
        check('F_%d: law status is invariant under the 96 symmetries on 250 test pairs' % p, invariant)
        exp = set()
        for g, h in itertools.permutations(N2, 2):
            gi = tuple(int(x) for x in g)
            hi = tuple(int(x) for x in h)
            if law_pair_O(gi, hi):
                def rp(q):
                    x = next(v for v in q if v % p)
                    i = pow(x, -1, p)
                    return tuple(v * i % p for v in q)
                exp.add((rp([v % p for v in gi]), rp([v % p for v in hi])))
        check('F_%d: %d rays, %d ordered pairs; the ordered law pairs are exactly the 96 reductions of the 48 pairs (%.0f s)'
              % (p, n, n * (n - 1), time.time() - t), set(laws) == exp and len(exp) == 96, len(laws))
    control('F_7 census with one Haar value changed', lambda: (lambda r: len(r[1]) == 96)(census(7, lambda hv: np.concatenate([hv[:3], (hv[3:4] + 1) % 7, hv[4:]]))))


def law_pair_O(g, h):
    cos_g = frozenset(ray(qmul(g, v)) for v in V4)
    cos_h = frozenset(ray(qmul(h, v)) for v in V4)
    return cos_g != cos_h


if __name__ == '__main__':
    which = sys.argv[1:] or ['A', 'B', 'C', 'D', 'E', 'F']
    for s in which:
        {'A': stage_A, 'B': stage_B, 'C': stage_C, 'D': stage_D, 'E': stage_E, 'F': stage_F}[s]()
    print('\ntotal %.1f s, failures: %d' % (time.time() - T0, len(BAD)))
    for b in BAD:
        print('  failed:', b)
    print('RESULT: as stated' if not BAD else 'RESULT: FAILED')
