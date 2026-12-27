"""Checks for fixed-four-column-completion.md. Standard library only."""
from fractions import Fraction as F
from math import gcd

from seven_slot import Checker, det, factor, is_prime, vp

check = Checker()
QD = (1, 7, 7)


def mat(rows):
    return [[F(a) for a in r] for r in rows]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def slice_data(cols, n):
    """D = T q^{-1}, S and C for four unit columns of squared length n."""
    V = tr(mat(cols))
    D = [[F(7 * n, 3 * QD[i]) * (i == j) - sum(V[i][k] * V[j][k] for k in range(4))
          for j in range(3)] for i in range(3)]
    q = [[F(QD[i], n) * (i == j) for j in range(3)] for i in range(3)]
    T = mul(D, q)
    L = [[T[i][j] - (i == j) for j in range(3)] for i in range(3)]
    S = sum(L[i][j] * L[j][i] for i in range(3) for j in range(3)) / 2
    return D, T, S, det(L) / 2


def minors(D):
    return [D[0][0], D[0][0] * D[1][1] - D[0][1] ** 2, det(D)]


# ---------------------------------------------------------------- 1. local criterion
def two_adic_unit_table():
    """Sum of squares mod 8 for three numbers of minimal valuation 0 and product valuation k."""
    s = lambda e: 1 if e == 0 else (4 if e == 1 else 0)
    out = {}
    for k in range(1, 7):
        out[k] = sorted({(1 + s(a) + s(k - a)) % 8 for a in range(0, k + 1)})
    return out


tab = two_adic_unit_table()
check.eq("2-adic, k=1,2,3: allowed U mod 8", [tab[1], tab[2], tab[3]], [[6], [1, 2], [2, 5]])
check("2-adic, k>=4: allowed U mod 8 is {1,2,5}", all(tab[k] == [1, 2, 5] for k in (4, 5, 6)))


def two_adic_all_units(m=12):
    """Residues mod 2^m of x^2+y^2+(xy)^-2 over odd x, y (product normalized to 1)."""
    M = 1 << m
    sq = sorted({x * x % M for x in range(1, M, 2)})
    seen = set()
    for a in sq:
        for b in sq:
            seen.add((a + b + pow(a * b, -1, M)) % M)
    return seen


seen = two_adic_all_units()
pred = {u for u in range(1, 4096, 2) if (u - 3) % 4096 == 0 or (vp(u - 3, 2) % 2 == 0 and vp(u - 3, 2) >= 6)}
reach_low = {u for u in seen if (u - 3) % 4096 and vp(u - 3, 2) < 10}
check.eq("2-adic, all units: residues mod 2^12 with v(U-3)<10 are exactly v even >= 6",
         reach_low, {u for u in pred if (u - 3) % 4096 and vp(u - 3, 2) < 10})


def three_adic_unit_certificate():
    modulus, ok = 243, True
    for product in (1, 2, 4):
        observed, liftable = set(), set()
        for x in range(1, modulus):
            if x % 3 == 0:
                continue
            for y in range(1, modulus):
                if y % 3 == 0:
                    continue
                z = product * pow(x * y, -1, modulus) % modulus
                total = (x * x + y * y + z * z) % modulus
                observed.add(total)
                if (x * x - z * z) % 27 or (y * y - z * z) % 27:
                    liftable.add(total)
        if product == 1:
            expected = {s for s in range(modulus) if s % 81 in (3, 12, 39, 57, 66)}
        else:
            expected = {s for s in range(modulus) if s % 9 == (2 + product ** 2) % 9}
        ok &= observed == liftable == expected
    return ok


check("3-adic all-unit case: reachable classes mod 243 = liftable classes = stated classes",
      three_adic_unit_certificate())
check("3-adic: unit cubes are exactly +-1 mod 9", sorted({x ** 3 % 9 for x in range(1, 9) if x % 3}) == [1, 8])


def small_odd_prime_certificate():
    out = {}
    for p in (7, 11, 19, 23, 31, 43, 47, 59):
        nonsmooth_only = set()
        for product in range(1, p):
            smooth, singular = set(), set()
            for x in range(1, p):
                for y in range(1, p):
                    z = product * pow(x * y, -1, p) % p
                    total = (x * x + y * y + z * z) % p
                    (smooth if (x * x - z * z) % p or (y * y - z * z) % p else singular).add(total)
            nonsmooth_only.update((t, product) for t in singular - smooth)
        out[p] = nonsmooth_only
    return out


small = small_odd_prime_certificate()
check.eq("p=7: classes reached only at singular residue points", sorted(small[7]),
         sorted((s, c) for c in (1, 6) for s in (3, 5, 6)))
check("p=11,...,59: every reached class has a smooth residue point",
      all(not small[p] for p in (11, 19, 23, 31, 43, 47, 59)))
check("Hasse-Weil for genus four: p+1-8 sqrt(p)>0 for p>=67 and fails at 59",
      all((p + 1) ** 2 > 64 * p for p in (67, 71, 79)) and (59 + 1) ** 2 < 64 * 59
      and all(p % 4 == 1 or p < 7 or p > 59 or p in (7, 11, 19, 23, 31, 43, 47, 59)
              for p in range(3, 67) if is_prime(p)))
check("p=7 singular class: x=1+7b, y=1+7d gives 4(b^2+bd+d^2) after division by 49",
      all(((1 + 7 * b) ** 2 + (1 + 7 * d) ** 2 + pow((1 + 7 * b) * (1 + 7 * d), -2, 343) - 3) % 343
          == 49 * (4 * (b * b + b * d + d * d) % 7) for b in range(7) for d in range(7)))

check("p = 3 mod 4, singular reduction: v^2+w^2=-2 gives smooth points of x^2+y^2+z^2=3, xyz=1",
      all(any(((x * x + y * y + z * z - 3) % q, (x * y * z - 1) % q) == (0, 0)
              and ((x * x - z * z) % q or (y * y - z * z) % q)
              for vv in range(q) for ww in range(q) if (vv * vv + ww * ww + 2) % q == 0
              for u in [(ww * ww - vv * vv) * pow(4, -1, q) % q] if u not in (0, 1, q - 1)
              for x in [pow(u, -1, q)]
              for y, z in [(((x + 1) * ww + (x - 1) * vv) * pow(2, -1, q) % q,
                            ((x + 1) * ww - (x - 1) * vv) * pow(2, -1, q) % q)])
          for q in (67, 71, 79, 83)))
x0, y0, z0 = F(2, 3), F(-5, 7), F(3, 11)
S0, C0 = x0 * x0 + y0 * y0 + z0 * z0, x0 * y0 * z0
X0, Y0 = -2 * C0 / x0, -2 * C0 * (y0 - z0) / x0
check("the point (-2C/x, -2C(y-z)/x) lies on y^2 = X^3 + S X^2 - 4C^2",
      Y0 * Y0 == X0 ** 3 + S0 * X0 * X0 - 4 * C0 * C0)

# ---------------------------------------------------------------- 2. squared length 204
cols204 = [(1, -5, -2), (8, -4, 2), (8, 2, 4), (13, 1, 2)]
check("204: unit columns", all(a * a + 7 * b * b + 7 * c * c == 204 for a, b, c in cols204))
D, T, S, C = slice_data(cols204, 204)
check.eq("204: D", D, mat([[178, 8, -72], [8, 22, -12], [-72, -12, 40]]))
check.eq("204: det D and leading minors", minors(D), [178, 178 * 22 - 64, 168 ** 2])
check.eq("204: trace T", T[0][0] + T[1][1] + T[2][2], 3)
check.eq("204: (S, C)", (S, C), (F(12067, 102 ** 2), F(171249, 102 ** 3)))
check("204: v_3(171249)=1 and 12067 = 1 mod 3", vp(171249, 3) == 1 and 12067 % 3 == 1)
check("204: one unit is impossible, two units give 2 mod 3",
      all((a * a + b * b) % 3 == 2 for a in (1, 2) for b in (1, 2)))

# ---------------------------------------------------------------- 3. squared length 396
cols396 = [(5, 7, 2), (9, -3, -6), (9, -3, 6), (12, 0, 6)]
check("396: unit columns", all(a * a + 7 * b * b + 7 * c * c == 396 for a, b, c in cols396))
D, T, S, C = slice_data(cols396, 396)
check.eq("396: D", D, mat([[593, 19, -82], [19, 65, -14], [-82, -14, 20]]))
check.eq("396: leading minors", minors(D), [593, 38184, 504 ** 2])
check.eq("396: (S, C)", (S, C), (F(1571, 2178), F(-625, 15972)))
s396, c396 = S * 66 ** 2, -C * 66 ** 3
check.eq("396: scaled (S, C)", (s396, c396), (3142, 11250))
R = [[-22, -10, 3], [0, -4, -7], [4, 0, 2]]
check.eq("396: R R^T = D", mul(mat(R), tr(mat(R))), D)
check.eq("396: factorizations", (factor(3142), factor(11250)), ({2: 1, 1571: 1}, {2: 1, 3: 2, 5: 4}))
check("396: 2-adic k=1 and 3142 = 6 mod 8; 3-adic k=2", vp(11250, 2) == 1 and 3142 % 8 == 6
      and vp(11250, 3) == 2 and 3142 % 3 == 1)
check("396: 7-adic residue (3,3,4), valuation 2 and U/h^2 = 3 mod 49",
      (9 + 9 + 16 - 3142) % 7 == 0 and (3 * 3 * 4 - 11250) % 7 == 0
      and vp(3142 ** 3 - 27 * 11250 ** 2, 7) == 2
      and any(h ** 3 % 49 == 11250 % 49 and (3 * h * h - 3142) % 7 == 0
              and (3142 - 3 * h * h) % 49 == 0 for h in range(1, 49)))
table = {11: (1, 5, 6), 19: (2, 4, 5), 23: (6, 9, 9), 31: (1, 1, 28), 43: (5, 15, 21),
         47: (5, 12, 23), 59: (6, 7, 15)}
check("396: residue points at 11..59 are smooth",
      all((x * x + y * y + z * z - 3142) % p == 0 and (x * y * z - 11250) % p == 0
          and ((x * x - z * z) % p or (y * y - z * z) % p) for p, (x, y, z) in table.items()))
check("396: 1571 = 3 mod 4 divides the sum, and 5 = 1 mod 4",
      1571 % 4 == 3 and 3142 % 1571 == 0 and 11250 % 1571 and 5 % 4 == 1)
N = mul(mul(tr(mat(R)), mat([[F(QD[i], 396) * (i == j) for j in range(3)] for i in range(3)])), mat(R))
N = [[66 * (N[i][j] - (i == j)) for j in range(3)] for i in range(3)]
M = [[100, 110, -5], [110, -92, 83], [-5, 83, -8]]
check.eq("396: N = M/3", N, [[F(a, 3) for a in r] for r in M])


def charpoly3(A):
    a = A[0][0] + A[1][1] + A[2][2]
    b = sum(A[i][i] * A[j][j] - A[i][j] * A[j][i] for i in range(3) for j in range(i + 1, 3))
    return [1, -a, b, -det(A)]


check.eq("396: characteristic polynomial of N", charpoly3(N), [1, 0, -3142, 22500])
# eigenvalue lambda of the target matrix with lambda = 0 mod 9, computed 3-adically
mod = 3 ** 12
lam = [l for l in range(mod) if (l ** 3 - 3142 * l + 22500) % mod == 0 and l % 3 == 0]
check("396: target polynomial z^3-3142z+22500 has distinct roots mod 3 and one root 0 mod 9",
      sorted({l % 3 for l in range(3) if (l ** 3 - 3142 * l + 22500) % 3 == 0}) == [0, 1, 2]
      and len(lam) == 1 and lam[0] % 9 == 0)
l0 = lam[0]
vec = (2890 - 5 * l0, -2950 + 83 * l0, -7100 - 8 * l0 + 3 * l0 * l0)
Mm = [[M[i][j] - 3 * l0 * (i == j) for j in range(3)] for i in range(3)]
check("396: the vector is in the kernel of M - 3 lambda, mod 3^10",
      all(sum(Mm[i][k] * vec[k] for k in range(3)) % 3 ** 10 == 0 for i in range(3)))
check.eq("396: the vector mod 9 and its squared norm mod 9",
         (tuple(a % 9 for a in vec), sum(a * a for a in vec) % 9), ((1, 2, 1), 6))
# ---------------------------------------------------------------- rotations over Z_2
def padd(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def pmul(a, b):
    out = {}
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            out[(i + k, j + l)] = out.get((i + k, j + l), 0) + c * d
    return {k: v for k, v in out.items() if v}


def rotation(plane, var):
    """(1+u^2) times the rotation with tan(angle/2) = u in the given coordinate plane."""
    u = {var: 1}
    uu = pmul(u, u)
    c, s, d = padd({(0, 0): 1}, {k: -v for k, v in uu.items()}), {var: 2}, padd({(0, 0): 1}, uu)
    i, j = plane
    M = [[d if a == b else {} for b in range(3)] for a in range(3)]
    M[i][i], M[j][j], M[i][j], M[j][i] = c, c, {k: -v for k, v in s.items()}, s
    return M


def two_adic_certificate(H, planes, diags):
    """Diagonal entries `diags` of O^T H O, O = rotation(planes[0], s) rotation(planes[1], t),
    divided by the common power of 2: integral, zero mod 2 at s=t=0, odd Jacobian there."""
    A, B_ = rotation(planes[0], (1, 0)), rotation(planes[1], (0, 1))
    O = [[padd(*[pmul(A[i][k], B_[k][j]) for k in range(3)]) for j in range(3)] for i in range(3)]
    polys = []
    for d in diags:
        col = [O[r][d] for r in range(3)]
        polys.append(padd(*[{k: H[i][j] * v for k, v in pmul(col[i], col[j]).items()}
                            for i in range(3) for j in range(3)]))
    g = min(vp(c, 2) for f in polys for c in f.values())
    G = [{k: v // 2 ** g for k, v in f.items()} for f in polys]
    value = [f.get((0, 0), 0) for f in G]
    jac = [[f.get((1, 0), 0), f.get((0, 1), 0)] for f in G]
    dj = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0]
    return g, value, jac, all(v % 2 == 0 for v in value) and dj % 2 == 1


Bm = [[2 - 3 * (i == j) for j in range(3)] for i in range(3)]


def conj(A, P):
    return [[sum(P[k][i] * A[k][l] * P[l][j] for k in range(3) for l in range(3)) for j in range(3)]
            for i in range(3)]


v = (4, 2, 5)
O0 = [[F(45 * (i == j) - 2 * v[i] * v[j], 45) for j in range(3)] for i in range(3)]
Rr = mul(mat(R), O0)
check("396, p=7: the reflection sends the first row of R to (2,2,-2) mod 7",
      all((Rr[0][j].numerator * pow(Rr[0][j].denominator, -1, 7) - t) % 7 == 0
          for j, t in enumerate((2, 2, -2))))
K396 = [[200, 220, -10], [220, -184, 166], [-10, 166, -16]]
check.eq("396: K = R^T Q R - 396 I", [[sum(QD[k] * R[k][i] * R[k][j] for k in range(3)) - 396 * (i == j)
                                      for j in range(3)] for i in range(3)], K396)
M396 = conj(K396, Bm)
check.eq("396: B^T K B", M396, [[-112, 1316, -382], [1316, -1072, 2450], [-382, 2450, 1184]])
g, val, jac, ok = two_adic_certificate(M396, [(0, 2), (1, 2)], (0, 1))
check.eq("396, p=2: scale, values and Jacobian at s=t=0", (g, val, jac), (3, [-14, -134], [[-191, 0], [0, 1225]]))
check("396, p=2: Hensel applies", ok)
Ar = [[F(a) for a in r] for r in mul(mul(tr(Rr), mat([[QD[i] * (i == j) for j in range(3)] for i in range(3)])), Rr)]
Ar = [[(Ar[i][j] - 396 * (i == j)) for j in range(3)] for i in range(3)]
red = [[a.numerator * pow(a.denominator, -1, 7) % 7 for a in r] for r in Ar]
check("396, p=7: after the reflection, diagonal 0 and all off-diagonal entries units mod 7",
      all(red[i][i] == 0 for i in range(3)) and all(red[i][j] for i in range(3) for j in range(3) if i != j))

# ---------------------------------------------------------------- 4. squared length 7884
cols7884 = [(4, 32, 10), (24, -12, 30), (25, 14, 29), (88, 2, -4)]
check("7884: unit columns", all(a * a + 7 * b * b + 7 * c * c == 7884 for a, b, c in cols7884))
D, T, S, C = slice_data(cols7884, 7884)
R = [[73, 59, 25], [-22, 10, 26], [-11, 5, -25]]
check.eq("7884: R R^T = D", mul(mat(R), tr(mat(R))), D)
K = [[840, 1191, -127], [1191, -1764, 1210], [-127, 1210, 924]]
Kc = [[sum(QD[k] * R[k][i] * R[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
check.eq("7884: K = 3942 (R^T q R - I)", [[F(Kc[i][j], 2) - 3942 * (i == j) for j in range(3)] for i in range(3)],
         mat(K))
cp = charpoly3(mat(K))
check.eq("7884: characteristic polynomial t^3 - S t + 2C of K", cp, [1, 0, -5234246, 2 * 2123628534])
a, b, c = cp[1], cp[2], cp[3]
disc = 18 * a * b * c - 4 * a ** 3 * c + a * a * b * b - 4 * b ** 3 - 27 * c * c
bad = sorted(set(factor(det(mat(K)).numerator)) | set(factor(disc.numerator)) | {2})
check.eq("7884: primes dividing 2 det(K) disc", bad, [2, 3, 7, 191, 5189, 617693, 21277172986471])
check("7884: 21277172986471 is prime (deterministic range)", is_prime(21277172986471))
H = conj(K, Bm)
check.eq("7884, p=2: diagonal and two off-diagonal entries of B^T K B",
         ([H[i][i] for i in range(3)], H[0][1], H[0][2], H[1][2]), ([2904, -5328, 2424], 13665, -6417, 13218))
g, val, jac, ok = two_adic_certificate(H, [(0, 1), (0, 2)], (0, 1))
check("7884, p=2: Hensel applies to the first two diagonal entries (scale 2^%d)" % g, ok)
check("Hasse-Weil for genus 13: p+1-26 sqrt(p) > 24 exactly from p = 727 on among primes near it",
      (727 - 23) ** 2 > 676 * 727 and (719 - 23) ** 2 < 676 * 719)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def act(A, u):
    return tuple(dot(r, u) for r in A)


def reflected(A, b):
    n = dot(b, b)
    Hh = [[n * (i == j) - 2 * b[i] * b[j] for j in range(3)] for i in range(3)]
    L = [[dot(r, act(A, z)) for z in Hh] for r in Hh]
    g = gcd(*(x for r in L for x in r))
    return [[x // g for x in r] for r in L]


CERT = open(__file__.replace(".py", "-certificates.txt")).read()
seen = set()
good = True
for line in CERT.splitlines():
    if not line.strip() or line.startswith("#"):
        continue
    p, *vals = map(int, line.split())
    u, w, refl = vals[:3], vals[3:6], vals[6:]
    good &= p not in seen and is_prime(p)
    seen.add(p)
    A = reflected(K, refl) if refl else K
    x = cross(u, w)
    good &= dot(u, w) % p == 0
    for t in (u, w, x):
        good &= pow(dot(t, t) % p, (p - 1) // 2, p) == 1 and dot(t, act(A, t)) % p == 0
    good &= sum(bool(dot(r, act(A, z)) % p) for r, z in ((u, w), (u, x), (w, x))) >= 2
check("7884: all odd-prime certificates are orthogonal zero-diagonal frames with two nonzero edges", good)
check.eq("7884: primes covered", seen,
         {p for p in range(3, 727, 2) if is_prime(p)} | {5189, 617693, 21277172986471})

s7, c7, p = 5234246, 2123628534, 79
roots = [r for r in range(p) if (r ** 3 + s7 * r * r - 4 * c7 * c7) % p == 0]
check.eq("7884, p=79: roots of the cubic of E_1", roots, [1, 62, 73])
def chi(a):
    a %= p
    return 0 if a == 0 else (1 if pow(a, 39, p) == 1 else -1)


npts = 1 + sum(1 + chi(x ** 3 + s7 * x * x - 4 * c7 * c7) for x in range(p))
check.eq("7884, p=79: #E_1(F_79)", npts, 80)


def image(t):
    X = (-2 * c7 * pow(t, -1, p)) % p
    return tuple(pow((X - r) % p or (3 * r + 2 * s7) * r % p, 39, p) for r in roots)


count, spans = 0, True
for x in range(1, p):
    for y in range(1, p):
        z = c7 * pow(x * y, -1, p) % p
        if (x * x + y * y + z * z - s7) % p:
            continue
        # x, y, z are the correlations; the points of E_1 have abscissae -2C/x, -2C/y, -2C/z
        count += 1
        spans &= len({image(x), image(y), image(z)} - {(1, 1, 1)}) >= 2
check.eq("7884, p=79: ordered residue triples on the correlation curve", count, 72)
check("7884, p=79: the three points of every triple span E_1(F_79)/2", spans)
check("7884, p=79: 79 = 3 mod 4 and S, C are 79-adic units", p % 4 == 3 and s7 % p and c7 % p)
check.finish()
