"""Second reader: own exact kernel.  Pure Python integers / Fractions only (no FLINT, no numpy).

Written from the statement in section 1 of the note and from the definition of the problem,
before looking at the author's seven_data.py, l3.py, polytrack.py or cert_exact.py.

Coordinates.  Points x_0..x_6, increments y_k = x_k - x_{k-1} (k = 1..6), K_ab = <y_a, y_b>.
Polarisation:  2 <x_a - x_{a-1}, x_b - x_{b-1}> = D(a,b-1) + D(a-1,b) - D(a,b) - D(a-1,b-1),
where D(i,j) = |x_i - x_j|^2 = |i-j| + eps_ij, eps_ii = 0, eps_06 = 0.

Exact criterion used here for "the sum of the three smallest eigenvalues of K is > 0".
It never builds a 20x20 matrix:
  T = tr A, B = 6A - T I (traceless), eigenvalues beta_a.  For a 3-subset S put w_S = sum_{a in S} beta_a.
  The complementary subset has w = -w_S, so w_S^2 takes 10 values z_1..z_10 (one per complementary pair).
  sum_{a in S} lambda_a = (w_S + 3T)/6.  All 20 sums are > 0  <=>  T > 0 and z_i < 9T^2 for i = 1..10.
  With u_i = 9T^2 - z_i this is  T > 0 and e_k(u) > 0 for k = 1..10   (all u_i are real:
  positive e_k means that prod (x + u_i) has positive coefficients, so no root x >= 0, so all -u_i < 0).
  Power sums of beta come from tr B^k (k <= 6) and the Cayley-Hamilton recurrence;
  power sums of w_S come from  e_3(exp(beta x)) = (E1^3 - 3 E1 E2 + 2 E3)/6,  Ej = sum_a exp(j beta_a x).
"""
from fractions import Fraction
from math import factorial
from itertools import combinations

PAIRS = [(i, j) for i in range(7) for j in range(i + 1, 7) if (i, j) != (0, 6)]
INDEX = {p: m for m, p in enumerate(PAIRS)}
NPAIR = len(PAIRS)
assert NPAIR == 20


def dist_table(eps, full=None):
    """7x7 table D from 20 errors (dictionary order of PAIRS)."""
    D = [[abs(i - j) for j in range(7)] for i in range(7)]
    for m, (i, j) in enumerate(PAIRS):
        D[i][j] = D[j][i] = D[i][j] + eps[m]
    return D


def twoK_from_D(D):
    """2K from the 7x7 squared distance table."""
    return [[D[a][b - 1] + D[a - 1][b] - D[a][b] - D[a - 1][b - 1] for b in range(1, 7)]
            for a in range(1, 7)]


# 2K is affine in eps: 2K(eps) = 2I + sum eps_m TK[m]
_ZERO = twoK_from_D(dist_table([0] * 20))
assert _ZERO == [[2 if a == b else 0 for b in range(6)] for a in range(6)]
TK = []
for _m in range(20):
    e = [0] * 20
    e[_m] = 1
    M = twoK_from_D(dist_table(e))
    TK.append([[M[a][b] - _ZERO[a][b] for b in range(6)] for a in range(6)])

UP = [(a, b) for a in range(6) for b in range(a, 6)]          # 21 upper entries
UPI = {ab: n for n, ab in enumerate(UP)}
TKU = [[TK[m][a][b] for (a, b) in UP] for m in range(20)]      # upper-triangular vectors


def twoK_upper(eps):
    """upper triangle (21 entries) of 2K(eps)."""
    out = [2 if a == b else 0 for (a, b) in UP]
    for m in range(20):
        em = eps[m]
        if em:
            row = TKU[m]
            for n in range(21):
                if row[n]:
                    out[n] += em * row[n]
    return out


def cut_from_q(q):
    """q^T (2K(eps)) q = 2 q.q + sum eps_m q^T TK_m q >= 0  written as a.eps <= b with integers."""
    a = []
    for m in range(20):
        M = TK[m]
        a.append(-sum(q[i] * M[i][j] * q[j] for i in range(6) for j in range(6)))
    return a, 2 * sum(x * x for x in q)


# ---------------------------------------------------------------------------------------------
# criterion 1: power sums on the 6x6 matrix (no 20x20 matrix)
# ---------------------------------------------------------------------------------------------
_F = [factorial(k) for k in range(21)]
_F20 = _F[20]
_SC = [_F20 // _F[k] for k in range(21)]                       # 20!/k!
_BIN = [[_F[n] // (_F[k] * _F[n - k]) for k in range(n + 1)] for n in range(21)]


def three_sum_positive(U):
    """U: 21 upper entries of a symmetric 6x6 INTEGER matrix A.  True iff every sum of three
    eigenvalues (distinct indices) is > 0."""
    T = U[0] + U[6] + U[11] + U[15] + U[18] + U[20]
    if T <= 0:
        return False
    # B = 6A - T I
    M = [[0] * 6 for _ in range(6)]
    n = 0
    for a in range(6):
        for b in range(a, 6):
            v = 6 * U[n]
            if a == b:
                v -= T
            M[a][b] = v
            M[b][a] = v
            n += 1
    R = range(6)
    # B^2, B^3
    M2 = [[0] * 6 for _ in R]
    for a in R:
        Ma = M[a]
        for b in range(a, 6):
            Mb = M[b]
            v = Ma[0]*Mb[0] + Ma[1]*Mb[1] + Ma[2]*Mb[2] + Ma[3]*Mb[3] + Ma[4]*Mb[4] + Ma[5]*Mb[5]
            M2[a][b] = v
            M2[b][a] = v
    M3 = [[0] * 6 for _ in R]
    for a in R:
        Ma = M[a]
        for b in range(a, 6):
            Mb = M2[b]
            v = Ma[0]*Mb[0] + Ma[1]*Mb[1] + Ma[2]*Mb[2] + Ma[3]*Mb[3] + Ma[4]*Mb[4] + Ma[5]*Mb[5]
            M3[a][b] = v
            M3[b][a] = v
    p2 = p3 = p4 = p5 = p6 = 0
    for a in R:
        Ma, M2a, M3a = M[a], M2[a], M3[a]
        p2 += M2a[a]
        p3 += M3a[a]
        p4 += M2a[a] * M2a[a]
        p5 += M2a[a] * M3a[a]
        p6 += M3a[a] * M3a[a]
        for b in range(a + 1, 6):
            p4 += 2 * M2a[b] * M2a[b]
            p5 += 2 * M2a[b] * M3a[b]
            p6 += 2 * M3a[b] * M3a[b]
    # elementary symmetric functions of beta (e1 = 0), Newton
    e2 = -p2 // 2
    e3 = p3 // 3
    # Newton: k e_k = sum_{i=1..k} (-1)^(i-1) e_{k-i} p_i   with p_1 = 0
    e4 = -e2 * p2 - p4
    assert e4 % 4 == 0
    e4 //= 4
    e5 = (-e3 * p2 + e2 * p3 + p5)
    assert e5 % 5 == 0
    e5 //= 5
    e6 = (-e4 * p2 + e3 * p3 - e2 * p4 - p6)
    assert e6 % 6 == 0
    e6 //= 6
    p = [6, 0, p2, p3, p4, p5, p6]
    # Cayley-Hamilton:  p_k = e1 p_{k-1} - e2 p_{k-2} + e3 p_{k-3} - e4 p_{k-4} + e5 p_{k-5} - e6 p_{k-6}
    for k in range(7, 21):
        p.append(-e2 * p[k-2] + e3 * p[k-3] - e4 * p[k-4] + e5 * p[k-5] - e6 * p[k-6])
    # s_k = p_k 20!/k!  so convolution of s = 20!^2/k! * sum binom p p
    s = [p[k] * _SC[k] for k in range(21)]
    s2 = [s[k] << k for k in range(21)]
    W = []
    for k in range(21):
        v = 0
        h = k // 2
        for i in range((k + 1) // 2):
            v += s[i] * s[k - i]
        v *= 2
        if k % 2 == 0:
            v += s[h] * s[h]
        W.append(v)
    # power sums of w_S, even orders 2..20, halved -> Z_1..Z_10
    Z = [10]
    F2 = _F20 * _F20
    F3 = F2 * _F20
    for k in range(2, 21, 2):
        t1 = 0
        t2 = 0
        for i in range(k + 1):
            t1 += W[i] * s[k - i]
            t2 += s[i] * s2[k - i]
        # t1 = 20!^3/k! T1_k ; t2 = 20!^2/k! T2_k
        num = _F[k] * (t1 - 3 * _F20 * t2)
        q, r = divmod(num, F3)
        assert r == 0
        P = q + 2 * 3 ** k * p[k]
        q, r = divmod(P, 12)
        assert r == 0
        Z.append(q)
    N9 = 9 * T * T
    pw = [1]
    for _ in range(10):
        pw.append(pw[-1] * N9)
    Us = []
    for k in range(1, 11):
        v = 0
        for j in range(k + 1):
            c = _BIN[k][j] * pw[k - j] * Z[j]
            v += -c if (j & 1) else c
        Us.append(v)
    E = [1]
    for k in range(1, 11):
        v = 0
        for i in range(1, k + 1):
            c = E[k - i] * Us[i - 1]
            v += c if (i & 1) else -c
        q, r = divmod(v, k)
        assert r == 0
        if q <= 0:
            return False
        E.append(q)
    return True


# ---------------------------------------------------------------------------------------------
# criterion 2: fraction-free symmetric elimination on the 20x20 matrix of the derivation on /\^3
# ---------------------------------------------------------------------------------------------
TRI = list(combinations(range(6), 3))
TRII = {s: n for n, s in enumerate(TRI)}


def _wedge_terms():
    """for each unordered (a,b): list of (row, col, sign): coefficient of e_row in D_X(e_col) where X e_c = sum_r X_rc e_r."""
    out = {}
    for col, S in enumerate(TRI):
        for pos, c in enumerate(S):
            for r in range(6):
                L = list(S)
                L[pos] = r
                if len(set(L)) < 3:
                    continue
                sgn = 1
                L2 = L[:]
                for x in range(3):
                    for y in range(x + 1, 3):
                        if L2[x] > L2[y]:
                            sgn = -sgn
                row = TRII[tuple(sorted(L))]
                out.setdefault((r, c), []).append((row, col, sgn))
    return out


_WT = _wedge_terms()


def derivation3(M):
    """20x20 matrix of u^v^w -> Mu^v^w + u^Mv^w + u^v^Mw."""
    Q = [[0] * 20 for _ in range(20)]
    for (r, c), L in _WT.items():
        v = M[r][c]
        if v:
            for (row, col, sg) in L:
                Q[row][col] += sg * v
    return Q


def bareiss_positive_definite(Q):
    """symmetric integer matrix: all leading principal minors > 0 (Sylvester), fraction free."""
    n = len(Q)
    A = [row[:] for row in Q]
    prev = 1
    for k in range(n):
        piv = A[k][k]
        if piv <= 0:
            return False
        Ak = A[k]
        for i in range(k + 1, n):
            Ai = A[i]
            f = Ak[i]
            for j in range(i, n):
                v = piv * Ai[j] - f * Ak[j]
                Ai[j] = v // prev
        prev = piv
    return True


def full_from_upper(U):
    M = [[0] * 6 for _ in range(6)]
    for n, (a, b) in enumerate(UP):
        M[a][b] = M[b][a] = U[n]
    return M


def three_sum_positive_ldl(U):
    return bareiss_positive_definite(derivation3(full_from_upper(U)))


def integral(U):
    """clear denominators of a list of Fractions (positive factor)."""
    from math import lcm, gcd
    d = 1
    for x in U:
        if isinstance(x, Fraction):
            d = lcm(d, x.denominator)
    V = [int(x * d) for x in U]
    g = 0
    for v in V:
        g = gcd(g, v)
    if g > 1:
        V = [v // g for v in V]
    return V


def good_point(eps):
    """exact: sum of three smallest eigenvalues of K(eps) > 0 ?   (criterion 1)"""
    return three_sum_positive(integral(twoK_upper(eps)))


def good_point_ldl(eps):
    return three_sum_positive_ldl(integral(twoK_upper(eps)))


REFL = [INDEX[(6 - j, 6 - i)] for (i, j) in PAIRS]

T1 = Fraction(493693, 1562500)
