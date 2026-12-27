"""the model, transcribed from the book (appendix A, "从单位旋子出发的完整六次矩").

 * eight old labels  u_alpha = (1 + a1 i + a2 j + a3 k)/2, a in {+-1}^3; two extra labels g, h (any nonzero real
   quaternion stands for its ray; degree six is even, so the sign of the unit representative does not matter)
 * ordered address (x, y) of labels; end state q = x * conj(y), read as a ray in R^4
 * a law p(x, y) on the 10 x 10 addresses; here real weights, no sign condition, no symmetry condition
 * the 84 moment equations: for every exponent m = (m0..m3), |m| = 6,
       sum_{x,y} p(x,y) prod_j (q_j/|q|)^{m_j} = H_m
   H_m = 0 if some m_j is odd, else prod m_j! / (4^3 4! prod (m_j/2)!)

Everything is exact.  Quaternions are 4-tuples of ring elements (int, fmpz, fmpq, polynomials ...).
"""
from itertools import product
from math import factorial
from flint import fmpq, fmpz, fmpq_mat, fmpz_mat

EXP = [(a, b, c, 6 - a - b - c) for a in range(7) for b in range(7 - a) for c in range(7 - a - b)]
assert len(EXP) == 84

# old labels, doubled so that they are integral: 2 u_alpha
OLD = [(1, s1, s2, s3) for s1, s2, s3 in product((1, -1), repeat=3)]
ONE, QI, QJ, QK = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
UNIT = {'i': QI, 'j': QJ, 'k': QK}


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def n2(p):
    return p[0]*p[0] + p[1]*p[1] + p[2]*p[2] + p[3]*p[3]


def haar(m):
    """Haar moment of the monomial with exponents m, as in the book."""
    if any(e % 2 for e in m):
        return fmpq(0)
    num = 1
    den = 4**3 * factorial(4)
    for e in m:
        num *= factorial(e)
        den *= factorial(e // 2)
    return fmpq(num, den)


HAAR = [haar(m) for m in EXP]
assert sum((HAAR[EXP.index(tuple(2*a + 2*b + 2*c for a, b, c in zip(x, y, z)))]
            for x in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
            for y in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
            for z in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]), fmpq(0)) == 1   # E |q|^6 = 1


def monomials(q, one=1):
    """the 84 sextic monomials of the (unnormalised) quaternion q"""
    pw = []
    for c in q:
        l = [one]
        for _ in range(6):
            l.append(l[-1] * c)
        pw.append(l)
    return [pw[0][m[0]] * pw[1][m[1]] * pw[2][m[2]] * pw[3][m[3]] for m in EXP]


# the nine maps h = v g conj(v) (type I) and h = v g conj(v) w (type II)
MAPS = [(v, None) for v in 'ijk'] + [(v, w) for v in 'ijk' for w in 'ijk' if v != w]


def image(g, m):
    v, w = m
    h = mul(mul(UNIT[v], g), conj(UNIT[v]))
    return h if w is None else mul(h, UNIT[w])


def labels(*new):
    return OLD + list(new)


def primitive(q):
    """primitive integer representative of a rational ray, first nonzero coordinate positive"""
    from math import gcd
    den = 1
    q = [fmpq(x) for x in q]
    for x in q:
        den = den * int(x.q) // gcd(den, int(x.q))
    v = [int(x * den) for x in q]
    g = 0
    for x in v:
        g = gcd(g, x)
    if g == 0:
        raise ValueError('zero quaternion')
    v = [x // g for x in v]
    for x in v:
        if x:
            if x < 0:
                v = [-y for y in v]
            break
    return tuple(v)


def address_rays(lab):
    """set of address rays of the label list (rational labels)"""
    return sorted({primitive(mul(x, conj(y))) for x in lab for y in lab})


def full_system(lab, asymmetric=True):
    """integer matrix (84 x number of addresses) and the Haar column, unnormalised columns.
    column = monomials(x conj y); dividing by |x|^6|y|^6 only rescales an unknown weight by a positive number.
    asymmetric: 100 ordered addresses; otherwise 55 unordered ones (column = sum of the two directions, both have the
    same norm)."""
    cols = []
    n = len(lab)
    if asymmetric:
        for x in lab:
            for y in lab:
                cols.append(monomials(mul(x, conj(y))))
    else:
        for a in range(n):
            for b in range(a, n):
                p = monomials(mul(lab[a], conj(lab[b])))
                q = monomials(mul(lab[b], conj(lab[a])))
                cols.append([s + t for s, t in zip(p, q)])
    return cols


HAAR_INT = [int(x * 960 * 16) for x in HAAR]    # integral multiple of the Haar column
assert all(fmpq(a, 960 * 16) == b for a, b in zip(HAAR_INT, HAAR))


def solvable(lab, asymmetric=True, want_ranks=False):
    """does a real law (any signs, total weight one) on the labels lab have the Haar sixth moments?  exact ranks.
    total weight one is implied: sum over the monomials of |q|^6."""
    cols = full_system(lab, asymmetric)
    A = fmpz_mat(len(cols), 84, [int(x) for c in cols for x in c])
    Ab = fmpz_mat(len(cols) + 1, 84, [int(x) for c in cols for x in c] + HAAR_INT)
    r, rb = A.rank(), Ab.rank()
    return (r == rb, r, rb) if want_ranks else r == rb


if __name__ == '__main__':
    ok = True

    def check(name, cond):
        global ok
        ok &= bool(cond)
        print(('PASS ' if cond else 'FAIL ') + name)

    # the book: the eight old labels alone fail; end states are the 12 Hurwitz rays
    check('eight old labels: addresses are 12 rays', len(address_rays(OLD)) == 12)
    check('eight old labels: no law', not solvable(OLD))
    # the book: four rational labels (4,3,0,0),(1,7,1,7),(4,-3,0,0),(7,1,7,1): solvable, 52 rays carry the law
    four = [(4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)]
    check('four labels of the book: a law exists', solvable(OLD + four))
    # the explicit law of the book for these four labels, checked against the 84 equations
    T = address_rays(OLD)
    lab = [tuple(x) for x in OLD + four]
    g, gh, gi, gih = four
    comp = [([l for l in OLD], [l for l in OLD], fmpq(527, 1152)),
            ([g, gh], OLD, fmpq(625, 4608)), ([gi, gih], OLD, fmpq(625, 4608)),
            (OLD, [g, gh], fmpq(625, 4608)), (OLD, [gi, gih], fmpq(625, 4608))]
    law = {}
    for L, Rr, mass in comp:
        cnt = {}
        for x in L:
            for y in Rr:
                cnt.setdefault(primitive(mul(x, conj(y))), []).append((x, y))
        assert len(cnt) == 12
        for ray, adr in cnt.items():
            for a in adr:
                law[a] = law.get(a, fmpq(0)) + mass / 12 / len(adr)
    tot = [fmpq(0)] * 84
    for (x, y), w in law.items():
        q = mul(x, conj(y))
        nn = fmpq(1, int(n2(q))**3)
        for r, z in enumerate(monomials(q)):
            tot[r] += w * nn * z
    check('four labels of the book: its law satisfies all 84 equations', tot == HAAR)
    check('four labels of the book: symmetric law, total one',
          all(law[(y, x)] == w for (x, y), w in law.items()) and sum(law.values(), fmpq(0)) == 1)
    # the octahedral solution g = 1+i, h = 1+j (all sign choices)
    for s in (1, -1):
        for t in (1, -1):
            check(f'octahedral pair g=1{s:+d}i, h=1{t:+d}j: a law exists', solvable(OLD + [(1, s, 0, 0), (1, 0, t, 0)]))
    # control: the solver must say no after breaking the Haar vector or the pair
    check('control: g=1+i, h=1+i: no law', not solvable(OLD + [(1, 1, 0, 0), (1, 1, 0, 0)]))
    check('control: g=(4+3i), h=(1+7i+j+7k): two of the four labels are not enough', not solvable(OLD + four[:2]))
    # symmetric and asymmetric unknowns give the same answer (averaging with the transpose)
    check('55 symmetric unknowns: same answers', solvable(OLD + four, False) and not solvable(OLD, False)
          and solvable(OLD + [(1, 1, 0, 0), (1, 0, 1, 0)], False))
    raise SystemExit(0 if ok else 1)
