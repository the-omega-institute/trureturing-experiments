"""Second reading, part C: direct exact decision at chosen points, written here (not census.py, not recheck.py).
For labels U + {g, h} let M be the integer matrix whose rows are (q^m) over the 84 monomials m, one row per address ray q.
  no law  <=> some sextic form y has M y = 0 and Haar mean != 0;  law <=> the Haar functional vanishes on the whole kernel of M.
The kernel comes from python-flint (fmpz_mat.nullspace); every decision is then re-verified with Python integers:
  * no law: M y = 0 row by row and sum y_m h_m != 0 (y is an explicit obstruction);
  * law:    an explicit rational weight vector p >=< 0 with sum p_q q^m / |q|^6 = H_m for all 84 m.
Real quadratic points g in Q(sqrt d)^4: weights p0 + p1 sqrt d, the system splits into rational equations (2 x 2 blocks);
a real solution exists iff one exists over the field that contains the coefficients."""
import random, sys, time
from fractions import Fraction
from itertools import product
from math import isqrt
from flint import fmpz_mat, fmpq_mat, fmpq
from q195 import *

ok = True
t0 = time.time()


def check(label, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', label, extra, f'[{int(time.time() - t0)}s]', flush=True)


H192 = [haar192(m) for m in MONO6]


def monos(q):
    P = [[1, x, x*x, x**3, x**4, x**5, x**6] for x in q]
    return [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]


def decide(labels, explicit=False):
    """True = a real law exists.  Verified as described above."""
    rays = sorted({ray(mul(x, conj(y))) for x in labels for y in labels})
    M = [monos(q) for q in rays]
    X, nul = fmpz_mat(M).nullspace()
    nul = int(nul)
    for c in range(nul):
        y = [int(X[r, c]) for r in range(84)]
        mean = sum(a*b for a, b in zip(y, H192))
        if mean:
            assert all(sum(a*b for a, b in zip(row, y)) == 0 for row in M)      # exact re-verification of the obstruction
            return False
    # law: produce weights
    if explicit:
        n = len(rays)
        A = fmpq_mat(84, n + 1, [fmpq(M[c][r], norm(rays[c])**3) if c < n else fmpq(H192[r], 192) for r in range(84) for c in range(n + 1)])
        R, rk = A.rref()
        p = [Fraction(0)]*n
        for r in range(rk):
            c = next(c for c in range(n + 1) if R[r, c] != 0)
            assert c < n
            p[c] = Fraction(int(R[r, n].p), int(R[r, n].q))
        for r in range(84):
            assert sum(p[c]*Fraction(M[c][r], norm(rays[c])**3) for c in range(n)) == Fraction(H192[r], 192)
    # else rank criterion: H in the row space because the whole kernel annihilates it (nullity + rank = 84)
    assert fmpz_mat(M).rank() + nul == 84
    return True


REPS = {'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I), 'id': (ONE, ONE)}


def gam(name, g):
    o, v = REPS[name]
    return mul(mul(mul(o, g), conj(o)), v)


def coset(g):
    return frozenset(ray(mul(g, w)) for w in V)


def predicted(name, g):
    r = ray(g)
    return r in Wset and ray(gam(name, r)) not in coset(r)


# ------------------------------------------------ controls
check('control: the eight labels alone have no law', not decide(U))
check('control: 1+i, 1+j has a law (explicit weights verified)', decide(U + [(1, 1, 0, 0), (1, 0, 1, 0)], True))
check('control: 1+i, 1-i (same coset) has no law', not decide(U + [(1, 1, 0, 0), (1, -1, 0, 0)]))

# ------------------------------------------------ the 24 octahedral rays, explicit laws
for n in REPS:
    got = {g for g in Oset if decide(U + [g, gam(n, g)], True)}
    want = {g for g in Oset if predicted(n, g)}
    check(f'{n}: the 24 octahedral rays: laws at {len(got)} rays, as predicted', got == want, sorted(got) if n != 'C3' else 'all of W')

# ------------------------------------------------ hand-picked rays off the octahedral set
square = [(3, 4, 0, 0), (1, 2, 2, 0), (0, 3, 4, 0), (2, 3, 6, 0), (1, 2, 2, 4), (1, 1, 3, 5), (2, 4, 5, 6), (1, 1, 7, 7), (1, 3, 3, 9), (5, 5, 1, 7), (2, 2, 4, 5),
          (1, 1, 1, 1 + 0) if False else (4, 4, 2, 8), (20, 21, 0, 0), (0, 0, 119, 120), (119, 0, 120, 0), (696, 697, 0, 0), (0, 696, 0, 697), (5, 1, 1, 3), (1, 5, 5, 7), (10, 10, 1, 1 + 0), (14, 14, 1, 14 - 1)]
square = [g for g in square if isqrt(norm(g))**2 == norm(g)]
nonsq = [(1, 1, 1, 0), (1, 1, 0, 1), (0, 1, 1, 1), (1, 2, 0, 0), (1, 0, 2, 0), (1, 0, 0, 2), (0, 1, 2, 0), (0, 0, 1, 2), (1, 2, 3, 0), (1, 2, 3, 4), (1, 1, 2, 0), (1, 1, 1, 2), (3, 1, 1, 1),
         (2, 1, 1, 1), (1, 2, 2, 2), (1, -2, -2, -2), (5, 1, 1, 1), (1, 1, 2, 2), (1, 2, 1, 2), (1, 2, 2, 1), (5, 3, 2, 1), (7, 5, 3, 2), (99, 100, 0, 1), (1000, 1000, 1, 0), (1000, 1001, 0, 0), (1000, 1, 1000, 1), (1000, 1, 1, 1),
         (1000, 1000, 1000, 1001), (1, 1000, 3, 1001), (1, 1, 100, 100)]
nonsq = [g for g in nonsq if isqrt(norm(g))**2 != norm(g)]
print('rays with square norm:', len(square), ' with non-square norm:', len(nonsq))
for n in REPS:
    bad = [g for g in square + nonsq if g not in Oset and decide(U + [g, gam(n, g)])]
    check(f'{n}: no law at the {len(square + nonsq)} chosen rays (each with a verified obstruction)', not bad, bad)

# ------------------------------------------------ random large integer rays
rnd = random.Random(1952026)
for n in REPS:
    bad = []
    for bound in (10, 1000, 10**6):
        for _ in range(25):
            g = tuple(rnd.randint(-bound, bound) for _ in range(4))
            if any(g) and ray(g) not in Oset and decide(U + [g, gam(n, g)]):
                bad.append(g)
    check(f'{n}: no law at 75 random rays with coordinates up to 10, 1000, 10^6', not bad, bad)


# ------------------------------------------------ real quadratic points
class Q2:
    """x + y sqrt d with integer x, y"""
    __slots__ = ('x', 'y', 'd')

    def __init__(s, x, y, d):
        s.x, s.y, s.d = x, y, d

    def __add__(s, o):
        o = o if isinstance(o, Q2) else Q2(o, 0, s.d)
        return Q2(s.x + o.x, s.y + o.y, s.d)
    __radd__ = __add__

    def __neg__(s):
        return Q2(-s.x, -s.y, s.d)

    def __sub__(s, o):
        return s + (-o)

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        o = o if isinstance(o, Q2) else Q2(o, 0, s.d)
        return Q2(s.x*o.x + s.d*s.y*o.y, s.x*o.y + s.y*o.x, s.d)
    __rmul__ = __mul__


def decide_quadratic(labels, d):
    """rows are the 46-type addresses (no merging of equal rays needed); unknown weights p0 + p1 sqrt d"""
    one = Q2(1, 0, d)
    rows = []
    for x in labels:
        for y in labels:
            q = mul(x, conj(y))
            q = [t if isinstance(t, Q2) else Q2(t, 0, d) for t in q]
            P = []
            for t in q:
                r = [one]
                for _ in range(6):
                    r.append(r[-1]*t)
                P.append(r)
            v = [P[0][m[0]]*P[1][m[1]]*P[2][m[2]]*P[3][m[3]] for m in MONO6]
            # weight w and weight sqrt d * w: rows (x | y) and (d y | x)
            rows.append([t.x for t in v] + [t.y for t in v])
            rows.append([d*t.y for t in v] + [t.x for t in v])
    seen = sorted(set(map(tuple, rows)))
    X, nul = fmpz_mat([list(r) for r in seen]).nullspace()
    HH = H192 + [0]*84
    for c in range(int(nul)):
        y = [int(X[r, c]) for r in range(168)]
        if sum(a*b for a, b in zip(y, HH)):
            assert all(sum(a*b for a, b in zip(row, y)) == 0 for row in seen)
            return False
    return True


def lab2(name, g, d):
    o, v = REPS[name]
    return U + [g, mul(mul(mul(o, g), conj(o)), v)]


s = lambda x, y, d: Q2(x, y, d)
quad = []
for d in (2, 3, 5):
    r = s(0, 1, d)
    quad += [(d, (s(1, 0, d), r, s(0, 0, d), s(0, 0, d))), (d, (s(1, 0, d), s(1, 0, d), r, s(0, 0, d))), (d, (r, s(1, 0, d), s(1, 0, d), s(1, 0, d))),
             (d, (s(1, 1, d), s(1, 0, d), s(0, 0, d), s(0, 0, d))), (d, (r, r, s(1, 0, d), s(1, 0, d))), (d, (s(1, 0, d), s(2, 1, d), s(3, -1, d), s(0, 1, d)))]
# the same routine must accept the octahedral rays scaled by an irrational number, and 1+j written with sqrt 2
good = decide_quadratic(lab2('C3', (s(0, 1, 2), s(0, 1, 2), s(0, 0, 2), s(0, 0, 2)), 2), 2) and decide_quadratic(lab2('A1', (s(1, 1, 2), s(0, 0, 2), s(1, 1, 2), s(0, 0, 2)), 2), 2)
check('control: sqrt2 (1+i) for C3 and (1+sqrt2)(1+j) for A1 are accepted by the quadratic routine', good)
check('control: sqrt2 (1+i) for A1 is rejected', not decide_quadratic(lab2('A1', (s(0, 1, 2), s(0, 1, 2), s(0, 0, 2), s(0, 0, 2)), 2), 2))
for n in REPS:
    bad = [(d, [(t.x, t.y) for t in g]) for d, g in quad if decide_quadratic(lab2(n, g, d), d)]
    check(f'{n}: no law at {len(quad)} points of Q(sqrt2)^4, Q(sqrt3)^4, Q(sqrt5)^4', not bad, bad)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
