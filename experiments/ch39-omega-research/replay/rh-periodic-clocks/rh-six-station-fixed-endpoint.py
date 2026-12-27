"""Six stations, direct reading fixed: 61803/250000 < Lambda_6 <= (sqrt 5 - 1)/5.

Setting.  Lambda_6 is the minimum, over x_0 = 0, x_1, ..., x_5 in R^3 with |x_5|^2 = 5, of the largest
error | |x_i - x_j|^2 - (j - i) |.  With tolerance t write the squared distances as D + tE, |E_ij| <= 1 on the
fourteen adjustable pairs, E = 0 on the diagonal and at (0,5).  The Gram matrix of the five increments is
K = I + (t/2) A(E), A(E) = -R E R', R = forward differences.  In R^3 it is positive semidefinite with two zero
eigenvalues, so its additive second compound L(K) (eigenvalues = pairwise sums) is singular.

What is computed (integers, rationals and exact numbers p + q sqrt 5; standard library only):
 A. Upper bound: the pentagon configuration, its five signed errors (-b, b, b, -b, 0), rank three.
 B. The five-station subset 0,2,3,4,5: det(zW - B) = 2z(z+2)(z^2-9z-15) and the bound it gives.
 C. Lower bound at t = 61803/250000: the error box cut by q'Kq >= 0, q = (7,-16,20,-16,7), has 15862 box
    vertices and 3630 edge points; at each one all ten leading principal minors of
    500000 L(K) = 1000000 I + 61803 L(A(E)) (denominators cleared) are positive integers.
    L(K) is affine in E, so it is positive definite on the whole polytope.

No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

FAILS = []


def check(name, ok, detail=''):
    print(('  ok    ' if ok else '  FAIL  ') + name + (('  [' + detail + ']') if detail else ''))
    sys.stdout.flush()
    if not ok:
        FAILS.append(name)


def control(name, holds):
    """`holds` is the truth value of an altered statement.  It has to be False."""
    print(('  ok    ' if not holds else '  FAIL  ') + 'control, altered statement is rejected: ' + name)
    sys.stdout.flush()
    if holds:
        FAILS.append('control: ' + name)


class Q5:
    """p + q*sqrt(5), p and q rational"""
    __slots__ = ('p', 'q')

    def __init__(self, p, q=0):
        self.p, self.q = F(p), F(q)

    @staticmethod
    def of(v):
        return v if isinstance(v, Q5) else Q5(v)

    def __add__(self, o):
        o = Q5.of(o)
        return Q5(self.p + o.p, self.q + o.q)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.p, -self.q)

    def __sub__(self, o):
        return self + (-Q5.of(o))

    def __rsub__(self, o):
        return Q5.of(o) - self

    def __mul__(self, o):
        o = Q5.of(o)
        return Q5(self.p * o.p + 5 * self.q * o.q, self.p * o.q + self.q * o.p)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Q5.of(o)
        n = o.p * o.p - 5 * o.q * o.q
        return self * Q5(o.p / n, -o.q / n)

    def __rtruediv__(self, o):
        return Q5.of(o) / self

    def sign(self):
        a, b = self.p, self.q
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        big = a * a - 5 * b * b
        return (1 if big > 0 else -1) if a > 0 else (1 if big < 0 else -1)

    def __eq__(self, o):
        o = Q5.of(o)
        return self.p == o.p and self.q == o.q

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __str__(self):
        return '%s%+s*sqrt5' % (self.p, self.q) if self.q else str(self.p)


R5 = Q5(0, 1)
b_page = (R5 - 1) / 5

# ---------------------------------------------------------------------------------------------- A
print('A. The pentagon configuration')
c1, c2 = (R5 - 1) / 4, -(R5 + 1) / 4
COS = [Q5(1), c1, c2, c2, c1]                                # cos(2 pi k/5), k mod 5
check('cos(2pi/5) = (sqrt5-1)/4 and cos(4pi/5) = -(sqrt5+1)/4: both roots of 4c^2+2c-1, positive and negative, c2 = 2c1^2-1',
      4 * c1 * c1 + 2 * c1 - 1 == 0 and 4 * c2 * c2 + 2 * c2 - 1 == 0 and c1 > 0 and c2 < 0 and c2 == 2 * c1 * c1 - 1)


def pentagon_gram(axial2, planar2):
    """Gram matrix of five increments: squared axial part, planar parts along successive pentagon edges"""
    return [[axial2 + planar2 * COS[(i - j) % 5] for j in range(5)] for i in range(5)]


KSTAR = pentagon_gram(Q5(F(1, 5)), 1 - R5 / 5)
block = lambda K, i, j: sum((K[a][b] for a in range(i, j) for b in range(i, j)), Q5(0))      # |x_j - x_i|^2
closed_form = lambda k: Q5(F(k * k, 5)) + (1 - R5 / 5) * (1 - COS[k % 5]) / (1 - c1)        # sin^2 ratio
check('a block of k increments has squared length k^2/5 + (1-sqrt5/5) sin^2(k pi/5)/sin^2(pi/5)',
      all(block(KSTAR, i, j) == closed_form(j - i) for i in range(6) for j in range(i + 1, 6)))


def errors_are(b, K=None):
    """signed errors by separation k = 1..5 are (-b, b, b, -b, 0) on all fifteen pairs"""
    K = K or KSTAR
    want = {1: -b, 2: b, 3: b, 4: -b, 5: Q5(0)}
    return all(block(K, i, j) - (j - i) == want[j - i] for i in range(6) for j in range(i + 1, 6))


check('signed errors for k = 1..5 are (-b, b, b, -b, 0), b = (sqrt5-1)/5 = %.10f' % (float(b_page.p) + float(b_page.q) * 5 ** 0.5), errors_are(b_page))


def rank(M):
    M, r = [row[:] for row in M], 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c].sign() != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, len(M)):
            f = M[i][c] / M[r][c]
            M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


check('the increments span a space of dimension three', rank(KSTAR) == 3)
control('errors with 1/4 in place of b', errors_are(Q5(F(1, 4))))
control('errors when the axial part is 1/6 and the planar part 5/6 - b', errors_are(b_page, pentagon_gram(Q5(F(1, 6)), F(5, 6) - b_page)))

# ---------------------------------------------------------------------------------------------- B
print('B. The five-station subset 0, 2, 3, 4, 5')
sites = [0, 2, 3, 4, 5]
basis = [[0] * i + [1, -1] + [0] * (3 - i) for i in range(4)]
dist = lambda x, y: -sum(abs(sites[i] - sites[j]) * x[i] * y[j] for i in range(5) for j in range(5))
Wd = [2, 1, 1, 1]
check('-a\'Da = 2 y\'Wy with W = diag(2,1,1,1)', all(dist(basis[i], basis[j]) == (2 * Wd[i] if i == j else 0) for i in range(4) for j in range(4)))
inc = [[1 if i in (r, r - 1) else 0 for i in range(4)] for r in range(5)]
Bm = [[sum(inc[i][p] * inc[j][q] for i in range(5) for j in range(5) if i != j and {i, j} != {0, 4}) for q in range(4)] for p in range(4)]


def det(M):
    M, d = [[F(x) for x in row] for row in M], F(1)
    for c in range(len(M)):
        piv = next((r for r in range(c, len(M)) if M[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv], d = M[piv], M[c], -d
        d *= M[c][c]
        for r in range(c + 1, len(M)):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d


def charpoly_is(lin, const):
    """det(zW - B) = 2z(z+2)(z^2 - lin z - const); both sides have degree four, five points decide"""
    return all(det([[z * Wd[p] * (p == q) - Bm[p][q] for q in range(4)] for p in range(4)]) == 2 * z * (z + 2) * (z * z - lin * z - const)
               for z in (F(1), F(2), F(3), F(5), F(7)))


check('det(zW - B) = 2z(z+2)(z^2-9z-15), B = %s; largest root (9+sqrt141)/2' % Bm, charpoly_is(9, 15) and 9 * 9 + 60 == 141)
control('the same with z^2-9z-14', charpoly_is(9, 14))
r_lo, r_hi = F(1187434, 10 ** 5), F(1187435, 10 ** 5)
low5 = ((r_lo - 9) / 15, (r_hi - 9) / 15)                     # 4/(9+sqrt141) = (sqrt141 - 9)/15
T_PAGE = (61803, 250000)
check('this subset alone gives Lambda_6 >= 4/(9+sqrt141) = (sqrt141-9)/15 = 0.19162..., above 1/6 and below 61803/250000',
      r_lo ** 2 < 141 < r_hi ** 2 and F(1, 6) < low5[0] and low5[1] < F(*T_PAGE) and F(19162, 10 ** 5) < low5[0] < low5[1] < F(19163, 10 ** 5))

# ---------------------------------------------------------------------------------------------- C
print('C. The certificate at t = 61803/250000')
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6) if (i, j) != (0, 5)]
RD = [[(-1 if c == r else 1 if c == r + 1 else 0) for c in range(6)] for r in range(5)]     # rows e_{r+1} - e_r
EXT = list(combinations(range(5), 2))


def a_matrix(i, j):
    """-R (e_i e_j' + e_j e_i') R'"""
    return [[-(RD[p][i] * RD[q][j] + RD[p][j] * RD[q][i]) for q in range(5)] for p in range(5)]


def additive(K):
    """matrix of u^v -> Ku^v + u^Kv on the basis e_a^e_b, a < b"""
    M = [[0] * 10 for _ in range(10)]
    for col, (a, b) in enumerate(EXT):
        for r in range(5):
            for (p, q), v in (((r, b), K[r][a]), ((a, r), K[r][b])):
                if p != q and v != 0:
                    M[EXT.index((min(p, q), max(p, q)))][col] += v if p < q else -v
    return M


def compound(M):
    return [[M[a][c] * M[b][d] - M[a][d] * M[b][c] for c, d in EXT] for a, b in EXT]


ident = [[int(i == j) for j in range(5)] for i in range(5)]
AM = {m: a_matrix(*m) for m in PAIRS}
plus = lambda X, h: [[ident[i][j] + h * X[i][j] for j in range(5)] for i in range(5)]
check('L equals the first-order part of the second compound of I + hX (eigenvalue sums) on I and on all fourteen A_ij',
      all([[2 * v for v in row] for row in additive(X)] == [[u - w for u, w in zip(ru, rw)] for ru, rw in zip(compound(plus(X, 1)), compound(plus(X, -1)))]
          for X in [ident] + list(AM.values())))
check('squared distances: the block sums of K = I + (t/2)A_ij change by t at the pair (i,j) only',
      all(sum(AM[m][p][q] for p in range(i, j) for q in range(i, j)) == (2 if (i, j) == m else 0) for m in PAIRS for i in range(6) for j in range(i + 1, 6)))
LFLAT = {m: [v for row in additive(AM[m]) for v in row] for m in PAIRS}


def positive_definite(flat):
    """all ten leading principal minors of an integer matrix, by fraction-free elimination"""
    M, prev = [list(flat[10 * r:10 * r + 10]) for r in range(10)], 1
    for c in range(10):
        piv = M[c][c]                                         # equals the (c+1)-st leading principal minor
        if piv <= 0:
            return False
        for r in range(c + 1, 10):
            f, row, top = M[r][c], M[r], M[c]
            for k in range(c + 1, 10):
                row[k] = (row[k] * piv - f * top[k]) // prev
        prev = piv
    return True


def certificate(num, den, q, stop_early=True):
    """vertices of {|E| <= 1} cut by q'Kq >= 0 at t = num/den; returns (all positive definite?, box vertices, edge points)"""
    qa = [sum(q[a] * AM[m][a][b] * q[b] for a in range(5) for b in range(5)) if q else 0 for m in PAIRS]
    base = 2 * den * (sum(x * x for x in q) if q else 1)
    # partial sums over the first and the last seven coordinates
    def half(ms):
        out = []
        for signs in product((-1, 1), repeat=7):
            out.append((sum(s * qa[PAIRS.index(m)] for s, m in zip(signs, ms)), [sum(s * LFLAT[m][k] for s, m in zip(signs, ms)) for k in range(100)]))
        return out
    left, right = half(PAIRS[:7]), half(PAIRS[7:])
    diag = [2 * 2 * den if k % 11 == 0 else 0 for k in range(100)]            # 2*den*L(K) = 4 den I + num L(A(E))
    cut, kept, edges, good = [], 0, 0, True
    for hl, _ in left:
        cut.extend(base + num * (hl + hr) for hr, _ in right)
    for v, h in enumerate(cut):
        lv, rv = left[v >> 7][1], right[v & 127][1]
        if h >= 0:
            kept += 1
            if good or not stop_early:
                good = positive_definite([d + num * (x + y) for d, x, y in zip(diag, lv, rv)]) and good
        for m in range(14):                                   # edges in direction m, counted from the end with E_m = -1
            bit = 1 << (13 - m)
            if v & bit:
                continue
            h2 = cut[v | bit]
            if (h > 0 > h2) or (h < 0 < h2):
                edges += 1
                if good or not stop_early:
                    n, d = h + h2, h - h2                     # E_m = (h + h2)/(h - h2)
                    if d < 0:
                        n, d = -n, -d
                    g = gcd(n, d)
                    n, d = n // g, d // g
                    lm = LFLAT[PAIRS[m]]
                    good = positive_definite([d * z + num * (d * (x + y) + (d + n) * w) for z, x, y, w in zip(diag, lv, rv, lm)]) and good
    return good, kept, edges, sum(h == 0 for h in cut)


Q_CUT = (7, -16, 20, -16, 7)
good, kept, edges, on_plane = certificate(*T_PAGE, Q_CUT)
check('retained box vertices 15862 of 16384, none on the cutting plane', kept == 15862 and on_plane == 0, 'found %d, on the plane %d' % (kept, on_plane))
check('intersections of the cutting plane with box edges: 3630', edges == 3630, 'found %d' % edges)
check('L(K) is positive definite at all %d vertices, hence on the whole cut box: no configuration in R^3 at tolerance 61803/250000' % (kept + edges), good)
control('15861 retained vertices', kept == 15861)
control('positive definite on the uncut box', certificate(*T_PAGE, None)[0])
control('the same certificate at tolerance 2473/10000 > (sqrt5-1)/5, where the pentagon is admissible', certificate(2473, 10000, Q_CUT)[0])
check('1/6 < 61803/250000 < (sqrt5-1)/5 < 2473/10000', F(1, 6) < F(*T_PAGE) and b_page > F(*T_PAGE) and b_page < F(2473, 10000))

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
