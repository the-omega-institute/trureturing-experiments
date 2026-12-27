"""Second reading: own base library, written from the definitions (no code of the reviewed note is used).
Quaternions are 4-tuples (coefficients of 1, i, j, k).  The product is built from the multiplication table of the
units, not from a typed-in formula.  A ray is a primitive integer vector with first nonzero entry positive.
Moments: the 84 monomials of degree 6 in 4 variables; Haar moment by the Gamma-function formula
   E[x^m] = Gamma(2) prod Gamma((m_i+1)/2) / (pi^2 Gamma(5))   on the unit sphere S^3.
Nothing here reads or writes files."""
from fractions import Fraction as Fr
from math import gcd, factorial
from itertools import combinations_with_replacement
# --- quaternions -------------------------------------------------------------------------------------------------
# unit table: UNIT[a][b] = (sign, index) of e_a e_b with e_0 = 1, e_1 e_2 = e_3 and cyclic
UNIT = [[None] * 4 for _ in range(4)]
for a in range(4):
    UNIT[0][a] = (1, a); UNIT[a][0] = (1, a)
for a in range(1, 4): UNIT[a][a] = (-1, 0)
for a, b, c in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
    UNIT[a][b] = (1, c); UNIT[b][a] = (-1, c)
def qmul(p, q):
    r = [0, 0, 0, 0]
    for a in range(4):
        if p[a] == 0: continue
        for b in range(4):
            if q[b] == 0: continue
            s, c = UNIT[a][b]; r[c] += s * p[a] * q[b]
    return tuple(r)
def qbar(p): return (p[0], -p[1], -p[2], -p[3])
def n2(p): return p[0]*p[0] + p[1]*p[1] + p[2]*p[2] + p[3]*p[3]
def ray(p):
    d = 0
    for x in p: d = gcd(d, x)
    assert d != 0
    p = tuple(x // d for x in p)
    lead = next(x for x in p if x != 0)
    return p if lead > 0 else tuple(-x for x in p)
ONE, I, J, K_ = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
KLEIN = (ONE, I, J, K_)
H = (1, 1, 1, 1)                                   # 2h = 1 + i + j + k
HP = (ONE, H, ray(qmul(H, H)))                       # rays of h^0, h^1, h^2
OLD = tuple((1, a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1))
# --- monomials and Haar moments ----------------------------------------------------------------------------------
MON = []
for comb in combinations_with_replacement(range(4), 6):
    MON.append(tuple(comb.count(i) for i in range(4)))
assert len(MON) == 84 and len(set(MON)) == 84
def halfgamma(n):
    """Gamma((n+1)/2)/sqrt(pi) for even n = n!/(2^n (n/2)!)"""
    return Fr(factorial(n), 2**n * factorial(n // 2))
def haar_moment(m):
    if any(x % 2 for x in m): return Fr(0)
    r = Fr(1, factorial(4))                          # Gamma(2)/Gamma(5) = 1/24
    for x in m: r *= halfgamma(x)
    return r
HAAR = [haar_moment(m) for m in MON]
def moment_vector(q):
    """values of the 84 monomials at q/|q| (rational because the degree is even)"""
    n3 = n2(q) ** 3
    pw = [[1] * 7 for _ in range(4)]
    for i in range(4):
        for e in range(1, 7): pw[i][e] = pw[i][e - 1] * q[i]
    return [Fr(pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]], n3) for m in MON]
def address(x, y): return ray(qmul(x, qbar(y)))
def address_rays(labels):
    return sorted({address(x, y) for x in labels for y in labels})
# --- exact rank tests -------------------------------------------------------------------------------------------
def rank_mod(rows, p):
    """rank over F_p of a list of integer rows (own elimination)"""
    rows = [[x % p for x in r] for r in rows]; rk = 0; ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], -1, p); rows[rk] = [x * inv % p for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c]:
                f = rows[i][c]; rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk
def solve_exact(cols, rhs):
    """exact solution of sum w_j cols[j] = rhs over Q by fraction elimination (Bareiss-free, small systems).
    returns (consistent, rank, one solution with free unknowns 0, list of free columns)"""
    n = len(cols); m = len(rhs)
    A = [[cols[j][i] for j in range(n)] + [rhs[i]] for i in range(m)]
    piv = []; r = 0
    for c in range(n + 1):
        p = next((i for i in range(r, m) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        inv = 1 / A[r][c]; A[r] = [x * inv if x else x for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y if y else x for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    if n in piv: return False, r - 1, None, [c for c in range(n) if c not in piv]
    w = [Fr(0)] * n
    for i, c in enumerate(piv): w[c] = A[i][n]
    return True, r, w, [c for c in range(n) if c not in piv]
if __name__ == '__main__':
    import sys
    ok = True
    def check(name, c):
        global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name)
    # unit table: associativity on all triples of units and i j = k
    check('i j = k, j k = i, k i = j, squares -1', qmul(I, J) == K_ and qmul(J, K_) == I and qmul(K_, I) == J and all(qmul(u, u) == (-1, 0, 0, 0) for u in (I, J, K_)))
    check('associativity on units', all(qmul(qmul(a, b), c) == qmul(a, qmul(b, c)) for a in KLEIN for b in KLEIN for c in KLEIN))
    check('norm multiplicative on samples', all(n2(qmul(p, q)) == n2(p) * n2(q) for p in OLD for q in ((1, 2, 3, 4), (5, -1, 0, 2))))
    # Haar moments: (1) sum of multinomials = 1 for |q|^6; (2) (a.q)^6 has mean 5/64 |a|^6
    from math import prod
    def multinom(m): return factorial(6) // prod(factorial(x) for x in m)
    def bin3(m): return factorial(3) // prod(factorial(x // 2) for x in m)
    check('Haar mean of |q|^6 is 1', sum(bin3(m) * HAAR[t] for t, m in enumerate(MON) if all(x % 2 == 0 for x in m)) == 1)
    good = True
    for a in ((1, 0, 0, 0), (1, 1, 0, 0), (1, 2, 3, 4), (0, 1, -1, 5), (2, -3, 1, 7)):
        good &= sum(multinom(m) * prod(a[i]**m[i] for i in range(4)) * HAAR[t] for t, m in enumerate(MON)) == Fr(5, 64) * n2(a)**3
    check('Haar mean of (a.q)^6 is (5/64)|a|^6 on five vectors a', good)
    # (3) the 600-cell (binary icosahedral group, 120 points) integrates degree 6 exactly: average in Q(sqrt5)
    class Q5:                                           # a + b sqrt5
        __slots__ = ('a', 'b')
        def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
        def __add__(s, o): return Q5(s.a + o.a, s.b + o.b)
        def __mul__(s, o): return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
        def __neg__(s): return Q5(-s.a, -s.b)
        def key(s): return (s.a, s.b)
    tau = Q5(Fr(1, 2), Fr(1, 2)); itau = Q5(Fr(-1, 2), Fr(1, 2))        # golden ratio and its inverse
    half = Q5(Fr(1, 2)); zero = Q5(0); one = Q5(1)
    pts = set()
    from itertools import permutations, product as iprod
    for i in range(4):
        for s in (1, -1):
            v = [zero] * 4; v[i] = one if s == 1 else -one; pts.add(tuple(x.key() for x in v))
    for s in iprod((1, -1), repeat=4): pts.add(tuple(Q5(Fr(t, 2)).key() for t in s))
    def even(perm):
        inv = sum(1 for a in range(4) for b in range(a + 1, 4) if perm[a] > perm[b]); return inv % 2 == 0
    base = [tau * half, half, itau * half, zero]
    for perm in permutations(range(4)):
        if not even(perm): continue
        for s in iprod((1, -1), repeat=3):
            v = [None] * 4
            for t in range(4):
                x = base[t]; x = x if t == 3 or s[t] == 1 else -x
                v[perm[t]] = x
            pts.add(tuple(x.key() for x in v))
    P = [tuple(Q5(*k) for k in v) for v in pts]
    check('600-cell has 120 points of norm 1', len(P) == 120 and all((lambda z: (z.a, z.b) == (1, 0))(v[0]*v[0] + v[1]*v[1] + v[2]*v[2] + v[3]*v[3]) for v in P))
    good = True
    for t, m in enumerate(MON):
        tot = Q5(0)
        for v in P:
            z = Q5(1)
            for i in range(4):
                for _ in range(m[i]): z = z * v[i]
            tot = tot + z
        good &= (tot.a / 120 == HAAR[t] and tot.b == 0)
    check('average of all 84 monomials over the 600-cell = Haar moments (exact in Q(sqrt5))', good)
    check('book formula prod m_j!/(4^3 4! prod (m_j/2)!) agrees', all(HAAR[t] == (Fr(prod(factorial(x) for x in m), 4**3 * factorial(4) * prod(factorial(x // 2) for x in m)) if all(x % 2 == 0 for x in m) else 0) for t, m in enumerate(MON)))
    check('old-old addresses are the 12 Hurwitz rays', len(address_rays(OLD)) == 12)
    print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
