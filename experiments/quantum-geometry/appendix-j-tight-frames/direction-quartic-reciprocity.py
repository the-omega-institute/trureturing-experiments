"""Checks for direction-quartic-reciprocity.md. Standard library only."""
from fractions import Fraction as F
from math import prod

from seven_slot import Checker, det, hilbert, is_prime, legendre, vp

check = Checker()


# ---------------------------------------------------------------- integer polynomials, highest degree first
def padd(a, b):
    n = max(len(a), len(b))
    a, b = [0] * (n - len(a)) + a, [0] * (n - len(b)) + b
    return [x + y for x, y in zip(a, b)]


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pscale(c, a):
    return [c * x for x in a]


def peval(a, x):
    v = 0
    for c in a:
        v = v * x + c
    return v


def homog(a, X, Z):
    n = len(a) - 1
    return sum(c * X ** (n - i) * Z ** i for i, c in enumerate(a))


def resultant(a, b):
    """Sylvester resultant of two polynomials (lists, highest degree first)."""
    m, n = len(a) - 1, len(b) - 1
    rows = []
    for i in range(n):
        rows.append([0] * i + a + [0] * (n - 1 - i))
    for i in range(m):
        rows.append([0] * i + b + [0] * (m - 1 - i))
    return det([[F(x) for x in r] for r in rows])


# ---------------------------------------------------------------- 1. the direction quartic
K = [[840, 1191, -127], [1191, -1764, 1210], [-127, 1210, 924]]
adjK = [[K[(i + 1) % 3][(j + 1) % 3] * K[(i + 2) % 3][(j + 2) % 3]
         - K[(i + 1) % 3][(j + 2) % 3] * K[(i + 2) % 3][(j + 1) % 3] for i in range(3)] for j in range(3)]
P0 = [442, -140, 525]
form = lambda M, u, v: sum(M[i][j] * u[i] * v[j] for i in range(3) for j in range(3))
check("(442,-140,525) is a null vector of K", form(K, P0, P0) == 0)
check.eq("-P0^T adj(K) P0", -form(adjK, P0, P0), 497238132889)
check("adj(K) is the adjugate: K adj(K) = det(K) I",
      all(sum(K[i][k] * adjK[k][j] for k in range(3)) == det([[F(c) for c in r] for r in K]) * (i == j)
          for i in range(3) for j in range(3)))

# second intersection of the line P0 + s through s = (t, 1, 0): v = K(s,s) P0 - 2 K(P0,s) s,
# written with t = (15x - 28)/35 and multiplied by 35^2 (polynomials in x)
sx = [[15, -28], [0, 35], [0, 0]]                    # 35 * s as linear polynomials in x
Kss = [0]
KPs = [0]
for i in range(3):
    for j in range(3):
        Kss = padd(Kss, pscale(K[i][j], pmul(sx[i], sx[j])))
        KPs = padd(KPs, pscale(K[i][j] * P0[i], sx[j]))
v = [padd(pscale(P0[i], Kss), pscale(-2, pmul(KPs, sx[i]))) for i in range(3)]
Kvv = [0]
g = [0]
for i in range(3):
    for j in range(3):
        Kvv = padd(Kvv, pscale(K[i][j], pmul(v[i], v[j])))
        g = padd(g, pscale(-adjK[i][j], pmul(v[i], v[j])))
f = [13740557229, 194154267384, 2062647021247, -7871244477298, 16168985956489]
check("the parametrization lies on the cone K = 0", all(c == 0 for c in Kvv))
check("-v^T adj(K) v = 1102500^2 f(x) for the parametrization (35^2 s, t = (15x-28)/35)",
      g[-5:] == pscale(1102500 ** 2, f) and all(c == 0 for c in g[:-5]))
check.eq("1102500 = 2^2 3^2 5^4 7^2", 1102500, 2 ** 2 * 3 ** 2 * 5 ** 4 * 7 ** 2)

# ---------------------------------------------------------------- 2. the identity k^2 f - d L^2 = H Q
d = -1949 * 394819
Hq = [1041192819, -610328186, 30827920657]
k = 29674081374877007
L = [883261787104444638, 8044458873152064951]
Qq = [11620578471734845591373688667932159, 171010708200386766675512338455916810,
      2077164469802845648926495177864961456]
check("k^2 f - d L^2 = H Q", padd(pscale(k * k, f), pscale(-d, pmul(L, L))) == pmul(Hq, Qq))
check("H and L are coprime (Res(H, L) != 0)", resultant(Hq, L) != 0)
check("H is positive definite: leading coefficient > 0 and discriminant < 0",
      Hq[0] > 0 and Hq[1] ** 2 - 4 * Hq[0] * Hq[2] < 0)
check("d = 1 mod 8, so d is a 2-adic square", d % 8 == 1)
check("1949 and 394819 are prime", is_prime(1949) and is_prime(394819))

resHf = resultant(Hq, f)
FACT = {"k": (k, {23: 1, 1123: 1, 1493: 1, 1949: 1, 394819: 1}),
        "lc(H)": (Hq[0], {3: 3, 23: 1, 1123: 1, 1493: 1}),
        "Res(H,f)": (resHf, {3: 12, 5: 2, 191: 4, 42737: 2, 617693: 4, 40186907: 2})}
for name, (val, fac) in FACT.items():
    check("%s factors as stated, all factors prime" % name,
          abs(val) == prod(p ** e for p, e in fac.items()) and all(is_prime(p) for p in fac))
special = sorted(set().union(*(fac for _, fac in FACT.values())) - {1949, 394819})
check.eq("primes of k lc(H) Res(H,f) outside d", special, [3, 5, 23, 191, 1123, 1493, 42737, 617693, 40186907])
square_at = [p for p in special if legendre(d, p) == 1]
check.eq("d is a nonzero square modulo all of them except 1123", square_at,
         [3, 5, 23, 191, 1493, 42737, 617693, 40186907])
check("d is a non-square modulo 1123", legendre(d, 1123) == -1)

# ---------------------------------------------------------------- 3. the prime 1123
p = 1123
zeros = [x for x in range(p) if peval(Hq, x) % p == 0]
check.eq("affine zeros of H mod 1123 (and Hq[0] = 0 mod 1123 gives the zero at infinity)", zeros, [674])
check("lc(H) = 0 mod 1123", Hq[0] % p == 0)
check.eq("f(674) mod 1123 and the leading coefficient of f mod 1123", (peval(f, 674) % p, f[0] % p), (742, 889))
check("742 and 889 are non-squares mod 1123", legendre(742, p) == -1 and legendre(889, p) == -1)

# ---------------------------------------------------------------- 4. the ramified primes
TABLE = {1949: (1023, 1343, -1), 394819: (348729, 374395, 1)}
for p, (r, hr, sym) in TABLE.items():
    A = Hq[0] % p
    check("p=%d: H = A (X - r Z)^2 mod p with r = %d" % (p, r),
          all((x - y) % p == 0 for x, y in zip(Hq, pscale(A, [1, -2 * r, r * r]))))
    check.eq("p=%d: H(r)/p mod p" % p, (peval(Hq, r) // p) % p if peval(Hq, r) % p == 0 else None, hr)
    check.eq("p=%d: Legendre symbol (A/p)" % p, legendre(A, p), sym)
    check.eq("p=%d: Legendre symbol (-(d/p)(H(r)/p) / p)" % p, legendre(-(d // p) * hr, p), sym)
    # sample points of W(Q_p) with x a small integer and compare the Hilbert symbol
    seen = set()
    for x in range(0, 40 * p, 7):
        fx = peval(f, x)
        e = vp(fx, p)
        if e % 2 == 0 and legendre(fx // p ** e, p) == 1:
            seen.add(hilbert(d, peval(Hq, x), p))
    check.eq("p=%d: (d, H(x))_p on sampled local points" % p, seen, {sym})

# sampled local points at the unramified exceptional prime and at a few generic primes
for p in (1123, 13, 17, 29):
    seen = set()
    for x in range(0, 30 * p, 5):
        fx = peval(f, x)
        e = vp(fx, p)
        if fx and e % 2 == 0 and legendre(fx // p ** e, p) == 1 and peval(Hq, x):
            seen.add(hilbert(d, peval(Hq, x), p))
    check.eq("p=%d: (d, H(x))_p = 1 on sampled local points" % p, seen, {1})

check.eq("sum of the local invariants (1949 only)", sum(1 for s in [TABLE[1949][2], TABLE[394819][2]] if s == -1), 1)
check.finish()
