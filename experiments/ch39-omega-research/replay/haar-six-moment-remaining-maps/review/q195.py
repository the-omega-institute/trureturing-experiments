"""Shared definitions for the second reading.  Written from the text of the note only; no code of the author is used.
Pure Python integers and dictionaries."""
from itertools import product
from math import gcd

ONE, I, J, K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
V = [ONE, I, J, K]


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e - b*f - c*g - d*h,
            a*f + b*e + c*h - d*g,
            a*g - b*h + c*e + d*f,
            a*h + b*g - c*f + d*e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def norm(p):
    return sum(x*x for x in p)


def ray(p):
    """primitive integer representative with first non-zero coordinate positive"""
    g = 0
    for x in p:
        g = gcd(g, abs(x))
    assert g
    p = tuple(x // g for x in p)
    for x in p:
        if x:
            return p if x > 0 else tuple(-y for y in p)


U = [(1, s, t, u) for s in (1, -1) for t in (1, -1) for u in (1, -1)]
Uset = {ray(x) for x in U}
Vset = {ray(x) for x in V}
Tset = Uset | Vset
Wset = {ray(p) for p in product((-1, 0, 1), repeat=4) if norm(p) == 2}
Oset = Tset | Wset
assert len(Uset) == 8 and len(Vset) == 4 and len(Wset) == 12 and len(Oset) == 24

MONO6 = [m for m in product(range(7), repeat=4) if sum(m) == 6]
assert len(MONO6) == 84


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def haar192(m):
    """192 times the Haar mean of q^m, |m| = 6, on the unit sphere: 0 with an odd exponent, else prod (m_j - 1)!!"""
    if any(x % 2 for x in m):
        return 0
    r = 1
    for x in m:
        r *= dfact(x - 1)
    return r


# ---------- signed coordinate permutations: L = (img, sgn) means  L e_j = sgn[j] * e_{img[j]}
def lin_of(fun, scale):
    """matrix of the linear map fun, divided by scale, as a signed permutation"""
    img, sgn = [], []
    for j in range(4):
        e = tuple(1 if r == j else 0 for r in range(4))
        w = fun(e)
        nz = [r for r in range(4) if w[r]]
        assert len(nz) == 1 and abs(w[nz[0]]) == scale, (e, w, scale)
        img.append(nz[0])
        sgn.append(1 if w[nz[0]] > 0 else -1)
    assert sorted(img) == [0, 1, 2, 3]
    return tuple(img), tuple(sgn)


def lin_apply(L, x):
    y = [0]*4
    for j in range(4):
        y[L[0][j]] = L[1][j]*x[j]
    return tuple(y)


def lin_mul(L, M):
    """L after M"""
    return tuple(L[0][M[0][j]] for j in range(4)), tuple(M[1][j]*L[1][M[0][j]] for j in range(4))


def lin_ray(L):
    """L up to an overall sign: normalise so that the image of e_0 has sign +"""
    return L if L[1][0] > 0 else (L[0], tuple(-s for s in L[1]))


ID = ((0, 1, 2, 3), (1, 1, 1, 1))


def map_lin(o, v):
    """g -> o g conj(o) v / |o|^2 as a signed permutation, normalised up to sign"""
    return lin_ray(lin_of(lambda x: mul(mul(mul(o, x), conj(o)), v), norm(o)))


def rot_lin(o):
    """q -> o q conj(o) / |o|^2"""
    return lin_of(lambda x: mul(mul(o, x), conj(o)), norm(o))


ALLMAPS = [(o, v) for o in sorted(Oset) for v in V]


def mono_pull(L, m):
    """x^m evaluated at L x, as (sign, exponent)"""
    s = 1
    e = [0]*4
    for j in range(4):
        k = m[L[0][j]]
        e[j] = k
        if k % 2 and L[1][j] < 0:
            s = -s
    return s, tuple(e)


# ---------- sparse integer polynomials as dictionaries exponent -> coefficient
def padd(p, q, c=1):
    r = dict(p)
    for m, x in q.items():
        y = r.get(m, 0) + c*x
        if y:
            r[m] = y
        else:
            r.pop(m, None)
    return r


def pmul(p, q):
    r = {}
    if len(p) > len(q):
        p, q = q, p
    qi = list(q.items())
    for m, x in p.items():
        a, b, c, d = m
        for n, y in qi:
            e = (a + n[0], b + n[1], c + n[2], d + n[3])
            r[e] = r.get(e, 0) + x*y
    return {m: x for m, x in r.items() if x}


def pscale(p, c):
    return {m: c*x for m, x in p.items()} if c else {}


def ppow(p, n):
    r = {(0, 0, 0, 0): 1}
    for _ in range(n):
        r = pmul(r, p)
    return r


def pconst(c):
    return {(0, 0, 0, 0): c} if c else {}


def pvar(j):
    return {tuple(1 if r == j else 0 for r in range(4)): 1}


GVAR = tuple(pvar(j) for j in range(4))


def qmul_poly(p, q):
    """quaternion product with polynomial coordinates"""
    a, b, c, d = p
    e, f, g, h = q

    def comb(ts):
        r = {}
        for s, x, y in ts:
            r = padd(r, pmul(x, y), s)
        return r
    return (comb([(1, a, e), (-1, b, f), (-1, c, g), (-1, d, h)]),
            comb([(1, a, f), (1, b, e), (1, c, h), (-1, d, g)]),
            comb([(1, a, g), (-1, b, h), (1, c, e), (1, d, f)]),
            comb([(1, a, h), (1, b, g), (-1, c, f), (1, d, e)]))


def qconj_poly(p):
    return (p[0], pscale(p[1], -1), pscale(p[2], -1), pscale(p[3], -1))


def qconst(q):
    return tuple(pconst(x) for x in q)


def lin_poly(L):
    """the quaternion L(g) with polynomial coordinates in g = (a, b, c, d)"""
    y = [None]*4
    for j in range(4):
        y[L[0][j]] = pscale(GVAR[j], L[1][j])
    return tuple(y)


NPOLY = {(2, 0, 0, 0): 1, (0, 2, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 2): 1}


def S1S2():
    """S1 and S2 of section 4 of the note, multiplied out here"""
    s1, s2 = {}, {}
    sq = [pmul(GVAR[j], GVAR[j]) for j in range(4)]
    for r in range(4):
        for s in range(r + 1, 4):
            t, u = [x for x in range(4) if x not in (r, s)]
            w = pmul(GVAR[r], GVAR[s])
            f1 = pmul(w, padd(sq[r], sq[s], -1))
            f2 = pmul(w, padd(sq[t], sq[u], -1))
            s1 = padd(s1, pmul(f1, f1))
            s2 = padd(s2, pmul(f2, f2))
    return s1, s2


def rot_forms():
    """the nine quadratic forms |q|^2 R_q: columns are q i conj(q), q j conj(q), q k conj(q)"""
    q = GVAR
    M = [[None]*3 for _ in range(3)]
    for col, e in enumerate((I, J, K)):
        im = qmul_poly(qmul_poly(q, qconst(e)), qconj_poly(q))
        assert im[0] == {}
        for row in range(3):
            M[row][col] = im[row + 1]
    return M


# ---------- certificate files
def read_cert(path):
    C = k = None
    rows = []
    for line in open(path, encoding='utf-8'):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        w = line.split()
        if w[0] == 'C':
            C = int(w[1])
        elif w[0] == 'k':
            k = int(w[1])
        else:
            x = [int(t) for t in w]
            assert len(x) == 9
            rows.append((tuple(x[:4]), tuple(x[4:8]), x[8]))
    return C, k, rows


def gamma_group(gam):
    """Gamma as described in the paragraph on the file format: M commuting with gamma acts by (M, conjugation by o_M);
    M turning gamma into its inverse acts by (gamma^-1 M, conjugation by o_M).  Everything on rays, so M up to sign."""
    G = {}
    for o, v in ALLMAPS:
        G[map_lin(o, v)] = rot_lin(o)
    assert len(G) == 96
    inv = next(M for M in G if lin_ray(lin_mul(M, gam)) == ID)
    out = set()
    for M, r in G.items():
        Mi = next(X for X in G if lin_ray(lin_mul(X, M)) == ID)
        c = lin_ray(lin_mul(lin_mul(M, gam), Mi))
        if c == lin_ray(gam):
            out.add((M, r))
        if c == inv:
            out.add((lin_ray(lin_mul(inv, M)), r))
    return sorted(out)


def expand(rows, Gam, group_sum=False):
    """signed orbit sums -> full polynomial {q-exponent: {g-exponent: coefficient}}.
    Orbit sum = every monomial of the orbit once, with its sign (group_sum=True: sum over all group elements instead)."""
    F = {}
    seen = set()
    for al, be, c in rows:
        orb = {}
        for A, B in Gam:
            s1, a2 = mono_pull(A, al)
            s2, b2 = mono_pull(B, be)
            key = (a2, b2)
            s = s1*s2
            if group_sum:
                orb[key] = orb.get(key, 0) + s
            else:
                if key in orb:
                    assert orb[key] == s, ('orbit sum is zero', al, be)
                orb[key] = s
        for key in orb:
            assert key not in seen, 'two lines in one orbit'
            seen.add(key)
        for (a2, b2), s in orb.items():
            d = F.setdefault(b2, {})
            d[a2] = d.get(a2, 0) + s*c
    return {b: {a: x for a, x in d.items() if x} for b, d in F.items()}
