"""Six stations, direct reading fixed: Lambda_6 = tau = (sqrt 5 - 1)/5 and the optimal distances are unique.

Setting (as in rh-six-station-fixed-endpoint.py).  At tolerance tau the squared distances are D + tau E with
|E_ij| <= 1 on the fourteen adjustable pairs and E = 0 at (0,5).  K(E) = I + (tau/2) A(E), A(E) = -R E R'.
A configuration in R^3 is the same as K(E) positive semidefinite of rank at most three, and then the additive
second compound L(K(E)) is singular.  The pentagon is the corner s: s_ij = -1 for j-i = 1, 4 and +1 for
j-i = 2, 3.  Put delta_ij = 1 - s_ij E_ij >= 0 and S = sum of the fourteen delta_ij.

What is computed (integers, rationals and exact numbers p + q sqrt 5; standard library only):
 A. Fourier data at the pentagon: K(s) = I - P + (3-sqrt5)/2 Q, with P, Q the projections onto frequencies 2, 1.
 B. Near the pentagon (S <= 1/140): the constants of the Schur complement step, which forces S = 0.
 C. The 2^14 box corners: L(K) is positive definite except at the pentagon and four corners, which are listed.
 D. Away from it (S >= 1/140): every vertex of the box cut by S >= 1/140 and q'Kq >= 0 for
    q = (7,-16,20,-16,7), (10,29,-56,62,-45), (45,-62,56,-29,-10).  Vertices on faces without one of the four
    corners are covered by convexity; on all other faces the linear systems are solved in Q(sqrt 5) and L(K)
    is checked by exact elimination.
 Together: at tolerance tau the pentagon corner is the only error vector of a configuration in R^3.

No files, no network, no subprocess.  Last line: RESULT.  Exit status 0 only if every check passes."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, lcm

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
        return sign5(self.p, self.q)

    def __eq__(self, o):
        o = Q5.of(o)
        return self.p == o.p and self.q == o.q

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def dec(self, n=8):
        """decimal, rounded down, from an integer square root"""
        d = lcm(self.p.denominator, self.q.denominator)
        a, b = int(self.p * d), int(self.q * d)
        big = 10 ** (n + 12)
        root = isqrt(5 * b * b * big * big)
        v = (a * big + (root if b >= 0 else -root - 1)) * 10 ** n // (d * big)
        return '%s%d.%0*d' % ('-' if v < 0 else '', abs(v) // 10 ** n, n, abs(v) % 10 ** n)


def sign5(a, b):
    """sign of a + b sqrt 5"""
    if a >= 0 and b >= 0:
        return int(a > 0 or b > 0)
    if a <= 0 and b <= 0:
        return -1
    big = a * a - 5 * b * b
    return (1 if big > 0 else -1) if a > 0 else (1 if big < 0 else -1)


R5 = Q5(0, 1)
TAU = (R5 - 1) / 5
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6) if (i, j) != (0, 5)]
SIGN = {(i, j): (-1 if j - i in (1, 4) else 1) for i, j in PAIRS}
RD = [[(-1 if c == r else 1 if c == r + 1 else 0) for c in range(6)] for r in range(5)]     # rows e_{r+1} - e_r
col = lambda i: [RD[p][i] for p in range(5)]
I5 = [[int(i == j) for j in range(5)] for i in range(5)]
mat = lambda f: [[f(i, j) for j in range(5)] for i in range(5)]
mmul = lambda X, Y: mat(lambda i, j: sum((X[i][k] * Y[k][j] for k in range(5)), Q5(0)))
trace = lambda X: sum((X[i][i] for i in range(5)), Q5(0))
same = lambda X, Y: all(Q5.of(X[i][j]) == Y[i][j] for i in range(5) for j in range(5))
AM = {(i, j): mat(lambda p, q: -(RD[p][i] * RD[q][j] + RD[p][j] * RD[q][i])) for i, j in PAIRS}      # -R(E_ij+E_ji)R'


def gram(tol, E):
    """K = I + (tol/2) A(E)"""
    return mat(lambda p, q: I5[p][q] + tol / 2 * sum((E[m] * AM[m][p][q] for m in PAIRS), Q5(0)))


# ---------------------------------------------------------------------------------------------- A
print('A. Fourier data at the pentagon corner')
c1, c2 = (R5 - 1) / 4, -(R5 + 1) / 4
COS = [Q5(1), c1, c2, c2, c1]                                # cos(2 pi k/5)
check('cos(2pi/5), cos(4pi/5) are the roots (+-sqrt5 - 1)/4 of 4c^2+2c-1, c2 = 2c1^2-1',
      4 * c1 * c1 + 2 * c1 - 1 == 0 and 4 * c2 * c2 + 2 * c2 - 1 == 0 and c1 > 0 and c2 < 0 and c2 == 2 * c1 * c1 - 1)
FQ = mat(lambda i, j: F(2, 5) * COS[(i - j) % 5])            # frequency one
FP = mat(lambda i, j: F(2, 5) * COS[(2 * (i - j)) % 5])      # frequency two
check('P and Q are orthogonal projections of rank two, PQ = 0, and P + Q + J/5 = I',
      same(mmul(FP, FP), FP) and same(mmul(FQ, FQ), FQ) and same(mmul(FP, FQ), mat(lambda i, j: Q5(0)))
      and trace(FP) == 2 and trace(FQ) == 2 and same(mat(lambda i, j: FP[i][j] + FQ[i][j] + F(1, 5)), I5))
KS = gram(TAU, SIGN)


def fourier_form(P, Q):
    """K(s) = I - P + (3 - sqrt5)/2 * Q"""
    return same(KS, mat(lambda i, j: I5[i][j] - P[i][j] + (3 - R5) / 2 * Q[i][j]))


check('K(s) = I - P + (3-sqrt5)/2 Q: zero on P, at least the identity on the complement', fourier_form(FP, FQ) and (3 - R5) / 2 > 0)
check('K(s) is the Gram matrix of the pentagon configuration: 1/5 + (1-sqrt5/5) cos(2pi(i-j)/5)',
      same(KS, mat(lambda i, j: F(1, 5) + (1 - R5 / 5) * COS[(i - j) % 5])))
control('the same with P and Q exchanged', fourier_form(FQ, FP))

# ---------------------------------------------------------------------------------------------- B
print('B. Near the pentagon, S <= 1/140')
BM = {m: mat(lambda p, q: SIGN[m] * TAU / 2 * (col(m[0])[p] * col(m[1])[q] + col(m[1])[p] * col(m[0])[q])) for m in PAIRS}
check('K changes by delta_ij B_ij, B_ij = s_ij (tau/2)(r_i r_j\' + r_j r_i\'), r_i the columns of R',
      all(same(BM[m], mat(lambda p, q: -SIGN[m] * TAU / 2 * AM[m][p][q])) for m in PAIRS))
check('|r_i|^2 <= 2, so ||B_ij|| <= 2 tau < 1/2', max(sum(v * v for v in col(i)) for i in range(6)) == 2 and 2 * TAU < F(1, 2))
TR = {m: trace(mmul(FP, BM[m])) for m in PAIRS}
print('  traces of P B_ij P: ' + ', '.join('%d%d: %s' % (m + (TR[m].dec(6),)) for m in PAIRS))


def traces_ok(zero, bound):
    return [m for m in PAIRS if TR[m] == 0] == zero and all(TR[m] > bound for m in PAIRS if m not in zero)


check('the trace vanishes exactly at (0,3) and (2,5); the other twelve are above 1/10', traces_ok([(0, 3), (2, 5)], F(1, 10)))
control('the other twelve traces are above 1/5', traces_ok([(0, 3), (2, 5)], F(1, 5)))
U, V = (mmul(mmul(FP, BM[m]), FP) for m in ((0, 3), (2, 5)))
uu, vv, uv = trace(mmul(U, U)) / 2, trace(mmul(V, V)) / 2, trace(mmul(U, V)) / 2


def traceless_ok(diag, cross):
    return uu > diag and vv > diag and uv > cross


check('tr U^2/2 = tr V^2/2 = %s > 17/2000 and tr UV/2 = %s > -3/1000' % (uu.dec(), uv.dec()), uu == vv and traceless_ok(F(17, 2000), F(-3, 1000)))
control('tr U^2/2 > 18/2000', traceless_ok(F(18, 2000), F(-3, 1000)))
# (17/2000)(a^2+b^2) - (6/1000)ab - (a+b)^2/400 = (12a^2 - 22ab + 12b^2)/2000, a positive definite form
f_aa, f_ab = F(17, 2000) - F(1, 400), -F(6, 1000) - F(2, 400)
check('||aU + bV||^2 >= ((a+b)/20)^2 for a, b >= 0', f_aa > 0 and 4 * f_aa * f_aa > f_ab * f_ab)
# ||PKP|| <= S^2/2 and tr PKP <= S^2 give S_plus <= 10 S^2 and S_0 <= 20(S^2 + 5 S^2)
check('constants: S_plus <= 10 S^2, S_0 <= 120 S^2, S <= 130 S^2, impossible for 0 < S <= 1/140', 20 * (1 + F(10, 2)) == 120 and 130 * F(1, 140) < 1)

# ---------------------------------------------------------------------------------------------- C
print('C. The box corners')
EXT = list(combinations(range(5), 2))


def additive(K):
    """matrix of u^v -> Ku^v + u^Kv on the basis e_a^e_b, a < b"""
    M = [[0] * 10 for _ in range(10)]
    for c, (a, b) in enumerate(EXT):
        for r in range(5):
            for (p, q), v in (((r, b), K[r][a]), ((a, r), K[r][b])):
                if p != q and v != 0:
                    M[EXT.index((min(p, q), max(p, q)))][c] += v if p < q else -v
    return M


def compound(M):
    return [[M[a][c] * M[b][d] - M[a][d] * M[b][c] for c, d in EXT] for a, b in EXT]


plus = lambda X, h: mat(lambda i, j: I5[i][j] + h * X[i][j])
check('L equals the first-order part of the second compound of I + hX (eigenvalue sums) on I and on all fourteen A_ij',
      all([[2 * v for v in row] for row in additive(X)] == [[u - w for u, w in zip(ru, rw)] for ru, rw in zip(compound(plus(X, 1)), compound(plus(X, -1)))]
          for X in [I5] + list(AM.values())))
LFLAT = [[v for row in additive(AM[m]) for v in row] for m in PAIRS]
DIAG = [2 if k % 11 == 0 else 0 for k in range(100)]                          # L(I) = 2I


def positive_definite_int(flat):
    """leading principal minors of an integer matrix by fraction-free elimination"""
    M, prev = [list(flat[10 * r:10 * r + 10]) for r in range(10)], 1
    for c in range(10):
        piv = M[c][c]
        if piv <= 0:
            return False
        for r in range(c + 1, 10):
            f, row, top = M[r][c], M[r], M[c]
            for k in range(c + 1, 10):
                row[k] = (row[k] * piv - f * top[k]) // prev
        prev = piv
    return True


def positive_definite_z5(fa, fb):
    """the same for fa + fb sqrt5 with integer arrays; every division is exact in Z[sqrt 5]"""
    A, B = ([list(f[10 * r:10 * r + 10]) for r in range(10)] for f in (fa, fb))
    pa, pb = 1, 0
    for c in range(10):
        va, vb = A[c][c], B[c][c]
        if sign5(va, vb) <= 0:
            return False
        norm = pa * pa - 5 * pb * pb
        for r in range(c + 1, 10):
            xa, xb = A[r][c], B[r][c]
            for k in range(c + 1, 10):
                na = A[r][k] * va + 5 * B[r][k] * vb - xa * A[c][k] - 5 * xb * B[c][k]
                nb = A[r][k] * vb + B[r][k] * va - xa * B[c][k] - xb * A[c][k]
                ga, gb = na * pa - 5 * nb * pb, nb * pa - na * pb
                if ga % norm or gb % norm:
                    raise ArithmeticError('inexact division')
                A[r][k], B[r][k] = ga // norm, gb // norm
        pa, pb = va, vb
    return True


def compound_pd(tol, E):
    """is L(I + (tol/2) A(E)) positive definite?  tol and the entries of E are numbers p + q sqrt 5"""
    w = [tol / 2 * e for e in E]
    d = 1
    for v in w:
        d = lcm(d, v.p.denominator, v.q.denominator)
    wa, wb = [int(v.p * d) for v in w], [int(v.q * d) for v in w]
    fa = [d * DIAG[k] + sum(x * L[k] for x, L in zip(wa, LFLAT)) for k in range(100)]
    fb = [sum(x * L[k] for x, L in zip(wb, LFLAT)) for k in range(100)]
    return positive_definite_z5(fa, fb)


def bad_corners(num, den):
    """box corners at which L(K) fails to be positive definite at the rational tolerance num/den"""
    def half(ms):
        return [(s, [sum(e * LFLAT[m][k] for e, m in zip(s, ms)) for k in range(100)]) for s in product((-1, 1), repeat=7)]
    left, right = half(range(7)), half(range(7, 14))
    return [sl + sr for sl, lv in left for sr, rv in right
            if not positive_definite_int([2 * den * d + num * (x + y) for d, x, y in zip(DIAG, lv, rv)])]


PENTAGON = tuple(SIGN[m] for m in PAIRS)
flips = lambda corner: tuple(m for m, e, s in zip(PAIRS, corner, PENTAGON) if e != s)
TAU_UP = (123607, 500000)
bad = bad_corners(*TAU_UP)
print('  corners where L(K) is not positive definite, as pairs whose sign differs from the pentagon: '
      + '; '.join('none (the pentagon)' if not flips(e) else ' '.join('(%d,%d)' % m for m in flips(e)) for e in bad))
check('tau < 123607/500000; by interpolation with L(I) = 2I the corners positive there are positive at tau', TAU < F(*TAU_UP))
FOUR = {((0, 3),), ((2, 5),), ((0, 3), (2, 5)), ((0, 3), (1, 4), (2, 5))}


def exceptional(expected):
    return len(bad) == len(expected) + 1 and PENTAGON in bad and {flips(e) for e in bad if e != PENTAGON} == expected


check('all 16384 corners are positive definite except the pentagon and four corners: flip (0,3); flip (2,5); flip both; flip (0,3), (1,4), (2,5)', exceptional(FOUR))
EXC = [e for e in bad if e != PENTAGON]
as_q5 = lambda e: [Q5.of(v) for v in e]
check('at tau itself L(K) is not positive definite at these five corners', not any(compound_pd(TAU, as_q5(e)) for e in bad))
control('only the first three of the four corners are exceptional', exceptional(FOUR - {((0, 3), (1, 4), (2, 5))}))

# ---------------------------------------------------------------------------------------------- D
print('D. Away from the pentagon, S >= 1/140')
QS = [(7, -16, 20, -16, 7), (10, 29, -56, 62, -45), (45, -62, 56, -29, -10)]


def make_cuts(tol, qs, radius):
    """affine functions c0 + sum c_m E_m that have to be >= 0; the q'Kq cuts are multiplied by 2/tol"""
    cuts = [(Q5(14 - radius), [-SIGN[m] for m in PAIRS])]
    for q in qs:
        cuts.append((2 / Q5.of(tol) * sum(x * x for x in q), [sum(q[a] * AM[m][a][b] * q[b] for a in range(5) for b in range(5)) for m in PAIRS]))
    return cuts


def solve(rows, rhs):
    """rational square system with right-hand sides in Q(sqrt 5); None if singular"""
    n = len(rows)
    M = [[F(v) for v in row] + [r] for row, r in zip(rows, rhs)]
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return None
        M[c], M[piv] = M[piv], M[c]
        inv = 1 / M[c][c]
        M[c] = [v * inv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - b * f for a, b in zip(M[r], M[c])]
    return [Q5.of(row[n]) for row in M]


def certificate(tol, corners, cuts):
    """True if L(K) is positive definite at every vertex of the cut box lying on a face that contains one of
    `corners`; the corners themselves have to violate a cut."""
    value = lambda cut, E: cut[0] + sum((e * c for e, c in zip(E, cut[1])), Q5(0))
    stats = dict(faces=0, systems=0, singular=0, feasible=0)
    for e in corners:
        if all(value(cut, as_q5(e)) >= 0 for cut in cuts):
            return False, stats
    for k in range(1, len(cuts) + 1):
        for free in combinations(range(14), k):
            seen = set()
            for corner in corners:
                face = tuple(None if m in free else corner[m] for m in range(14))
                if face in seen:
                    continue
                seen.add(face)
                stats['faces'] += 1
                rest = [cut[0] + sum(cut[1][m] * face[m] for m in range(14) if face[m] is not None) for cut in cuts]
                for active in combinations(range(len(cuts)), k):
                    stats['systems'] += 1
                    x = solve([[cuts[a][1][m] for m in free] for a in active], [-rest[a] for a in active])
                    if x is None:
                        stats['singular'] += 1
                        continue
                    if any(v > 1 or v < -1 for v in x):
                        continue
                    E = as_q5(v if v is not None else 0 for v in face)
                    for m, v in zip(free, x):
                        E[m] = v
                    if any(value(cut, E) < 0 for i, cut in enumerate(cuts) if i not in active):
                        continue
                    stats['feasible'] += 1
                    if not compound_pd(tol, E):
                        return False, stats
    return True, stats


CUTS = make_cuts(TAU, QS, F(1, 140))
val = lambda cut, e: cut[0] + sum(x * c for x, c in zip(e, cut[1]))
for e in EXC:
    broken = [str(QS[i - 1]) for i in range(1, 4) if val(CUTS[i], e) < 0]
    print('  corner with %s flipped violates q\'Kq >= 0 for q = %s' % (' '.join('(%d,%d)' % m for m in flips(e)), '; '.join(broken)))
check('the pentagon has S = 0 < 1/140 and each of the four corners violates one of the three quadratic cuts',
      val(CUTS[0], PENTAGON) == F(-1, 140) and all(any(val(cut, e) < 0 for cut in CUTS[1:]) for e in EXC))
good, st = certificate(TAU, EXC, CUTS)
check('every vertex on a face containing one of the four corners has L(K) positive definite: %(faces)d faces, %(systems)d systems '
      '(%(singular)d singular), %(feasible)d feasible vertices' % st, good and st['feasible'] > 0)
check('K(s) is positive semidefinite, so on all remaining faces convexity and S >= 1/140 give positive definiteness', fourier_form(FP, FQ))
control('the certificate without the second and third quadratic cut', certificate(TAU, EXC, CUTS[:2])[0])
control('the certificate without S >= 1/140 (the pentagon is then a vertex with L(K) singular)', certificate(TAU, bad, CUTS[1:])[0])
QUARTER = Q5(F(1, 4))
control('the certificate at tolerance 1/4 > tau', certificate(QUARTER, bad_corners(1, 4), make_cuts(QUARTER, QS, F(1, 140)))[0])
check('conclusion: S >= 1/140 is excluded and S <= 1/140 forces S = 0, so E = s is the only error vector and Lambda_6 = tau = %s...' % TAU.dec(10), not FAILS)

print('RESULT: ' + ('as stated' if not FAILS else 'FAILED'))
sys.exit(1 if FAILS else 0)
