#!/usr/bin/env python3
"""recheck.py -- the criterion rho_ii > G(R) for a general dephasing matrix C.

usage: python3 recheck.py            all phases, one after the other
       python3 recheck.py A C        only the named phases

Arithmetic.  "exact" = rational arithmetic (fractions.Fraction or flint.fmpq).
"ball" = python-flint arb: every number is an interval that is guaranteed to contain the true value, and a
comparison is True only if it holds for every point of the intervals.  Nothing below relies on plain floats
except where a line says "float" (used only to choose parameters or for extra evidence).

Notation of klein64-general-dephasing-criterion.md.  Q(R) = (C o R)^2, G(R) = lim (Tr Q^n(R))^(1/2^n).  Slots of the counterexamples:
0 = slot i, 1 = the single slot "2", 2.. = the coherent block B (m slots).

Phases (numbers refer to klein64-general-dephasing-criterion.md):
  A, B, C, D  Theorem 4: exact closed frames with a multiplier > 2; the first step fails; the criterion fails (4 slots and more)
  E, F        Lemma 1 and Lemma 2
  G           Theorem 3: partition identity, inequality (*), membership formulas
  H           Theorem 2: every link of the proof for 1/C conditionally negative definite
  I           first step, Lipschitz bound and criterion sampled in the two sufficient classes
  J           Theorem 5: four functionals that work for every C
  K           Theorem 6 (naive class version fails) and independent dephasing of every bit (table of the number of bits)
  L           sharpness of Theorem 2
  M           Theorem 8(b): no constant factor repairs the criterion, the factor must grow at least like n^(1/26)
  N           Theorem 6 (correct class version) and Theorem 7 on exact frames
  O           Lemma 6: N_2 and S_3 satisfy the first step for every C (so N_3, S_4 are valid), and N_4, S_5 fail
  P           Lemma 5 (lower bounds for G) and Theorem 8(a): the factor n^(1/26) is enough for every C
"""
import sys, time, math, random
from fractions import Fraction as F
from itertools import combinations, product
from flint import arb, arb_mat, fmpq, fmpq_mat, ctx

OK = {}
T0 = time.time()


def say(*a):
    print(*a, flush=True)


def check(name, cond, info=''):
    cond = bool(cond)
    OK.setdefault(PHASE[0], []).append(cond)
    say('  [%s] %s%s' % ('ok' if cond else 'FAILED', name, (' -- ' + info) if info else ''))
    return cond


PHASE = ['?']


# ---------------------------------------------------------------- exact helpers
def fq(x):
    return fmpq(x.numerator, x.denominator) if isinstance(x, F) else fmpq(x)


def mat(rows):
    return fmpq_mat(len(rows), len(rows[0]), [fq(x) for r in rows for x in r])


def had(C, X):
    n = X.nrows()
    return fmpq_mat(n, n, [C[i, j] * X[i, j] for i in range(n) for j in range(n)])


def Qx(C, X):
    S = had(C, X)
    return S * S


def tr(X):
    return sum((X[i, i] for i in range(X.nrows())), fmpq(0))


def is_psd(M):
    """exact test of positive semidefiniteness of a symmetric rational matrix (pivoted elimination)"""
    n = M.nrows()
    a = [[M[i, j] for j in range(n)] for i in range(n)]
    left = list(range(n))
    while left:
        if any(a[i][i] < 0 for i in left):
            return False
        k = max(left, key=lambda i: a[i][i])
        if a[k][k] == 0:
            return all(a[i][j] == 0 for i in left for j in left)
        left.remove(k)
        for i in left:
            f = a[i][k] / a[k][k]
            if f != 0:
                for j in left:
                    a[i][j] -= f * a[k][j]
    return True


# ---------------------------------------------------------------- ball helpers
def A(x):
    if isinstance(x, arb):
        return x
    return arb(fq(x))


def bmat(M):
    n = M.nrows()
    return [[arb(M[i, j]) for j in range(n)] for i in range(n)]


def bstep(C, X):
    n = len(X)
    S = arb_mat(n, n, [C[i][j] * X[i][j] for i in range(n) for j in range(n)])
    P = S * S
    return [[P[i, j] for j in range(n)] for i in range(n)]


def bscale(X, t):
    s = arb(t.mid())                                   # t itself wherever log t is booked: those callers pass an exact midpoint
    return [[x / s for x in r] for r in X]


def G_enclosure(C, X, n=60):
    """ball containing G(X) (X exact rational, C exact rational): max_k (Q^n)_kk <= G^(2^n) <= Tr Q^n"""
    B = bmat(X)
    CB = bmat(C)
    lg = arb(0)
    w = arb(1)
    for _ in range(n):
        t = sum((B[i][i] for i in range(len(B))), arb(0)).mid()
        lg += w * arb(t).log()
        B = bscale(B, arb(t))
        w = w / 2
        B = bstep(CB, B)
    T = sum((B[i][i] for i in range(len(B))), arb(0))
    d = [B[i][i] for i in range(len(B))]
    lo = max((x.lower() for x in d))
    return (lg + w * arb(lo).log()).exp().lower(), (lg + w * T.log()).exp().upper()


# ---------------------------------------------------------------- the two explicit blocks
def block(kind):
    """returns m, c, gamma, b, e: inner retention c, retention gamma to slot 2, exact closed frame b (diag), e (off)"""
    if kind == 'pair':
        return 2, F(41, 50), F(9539, 10000), F(25, 41), F(1000, 1681)
    return 6, F(1, 2), F(7637, 10000), F(5, 9), F(4, 9)


def C_full(m, c, g, p, q=None):
    q = p * g if q is None else q
    n = m + 2
    M = [[F(1)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            a, b = min(i, j), max(i, j)
            M[i][j] = (p if b == 1 else q) if a == 0 else (g if a == 1 else c)
    return mat(M)


def R_full(m, b, e):
    n = m + 1
    M = [[F(0)] * n for _ in range(n)]
    M[0][0] = F(1)
    for i in range(1, n):
        for j in range(1, n):
            M[i][j] = b if i == j else e
    return mat(M)


def sub(M, idx):
    return fmpq_mat(len(idx), len(idx), [M[i, j] for i in idx for j in idx])


def phase_A():
    say('Phase A (exact): the two closed frames X* = 1 (+) rho_B and the multipliers of the coherence with slot 2')
    for kind in ('pair', 'six'):
        m, c, g, b, e = block(kind)
        C = C_full(m, c, g, F(1, 50))
        CR = sub(C, list(range(1, m + 2)))
        X = R_full(m, b, e)
        check('%s: C (all %d slots) is PSD, unit diagonal, 0 < C_ij < 1' % (kind, m + 2),
              is_psd(C) and all(C[i, i] == 1 for i in range(m + 2)) and
              all(0 < C[i, j] < 1 for i in range(m + 2) for j in range(m + 2) if i != j))
        check('%s: Q(X*) = X* exactly, X* PSD and nonsingular (so G(X*) = 1 exactly)' % kind,
              Qx(CR, X) == X and is_psd(X) and X.det() > 0)
        s = b + (m - 1) * c * e          # eigenvalue of sigma_B on (1,...,1)
        mu = (1 + s) * g
        # (I + sigma_B) D_gamma 1 = mu 1
        row = g * (1 + b) + (m - 1) * g * c * e
        check('%s: (I + sigma_B) D_gamma has the positive eigenvector (1,..,1) with eigenvalue mu > 2' % kind,
              row == mu and mu > 2, 'mu = %s = %.9f' % (mu, float(mu)))
        # the full linearised un-normalised beat L(Y) = sigma (C o Y) + (C o Y) sigma at X*
        n = m + 1
        sig = had(CR, X)
        Y = fmpq_mat(n, n, [fmpq(1) if (i == 0) != (j == 0) else fmpq(0) for i in range(n) for j in range(n)])
        CY = had(CR, Y)
        check('%s: L(Y) = mu Y for Y = e_2 1^T + 1 e_2^T (multiplier mu of the closed frame)' % kind,
              sig * CY + CY * sig == fmpq_mat(n, n, [fq(mu) * Y[i, j] for i in range(n) for j in range(n)]))


def phase_B():
    say('Phase B (ball): the first step G(X + ww^T) <= G(X) + |w|^2 fails')
    for kind, i, j, N, prec in (('pair', 110, 113, 1200, 2600), ('six', 14, 17, 200, 600)):
        ctx.prec = prec
        m, c, g, b, e = block(kind)
        n = m + 1
        CR = sub(C_full(m, c, g, F(1, 50)), list(range(1, m + 2)))
        X = R_full(m, b, e)
        w = [F(1, 2**i)] + [F(1, 2**j)] * m
        W2 = sum(x * x for x in w)
        X0 = fmpq_mat(n, n, [X[a, k] + fq(w[a] * w[k]) for a in range(n) for k in range(n)])
        Bm = bmat(X0)
        CB = bmat(CR)
        lg = arb(0)
        wt = arb(1)
        good = None
        s = b + (m - 1) * c * e
        mu = A((1 + s) * g)
        y0 = A(w[0] * w[1])
        mono = True
        scale = arb(1)
        for k in range(N + 1):
            # un-normalised values are kept while they are moderate, so the hand-proof inequalities can be read off
            if k and good is None:
                pass
            t = max(x.lower() for x in (Bm[a][a] for a in range(n)))
            low = (lg + wt * arb(t).log())            # log G(X0) >= low
            if low > (1 + A(W2)).log():
                good = k
                val = low
                break
            if k < N and mono and lg == 0:
                y = Bm[0][1]
                if not (y >= y0 * mu**k * (1 - arb(2)**(-prec // 2))):
                    mono = False
            Bm = bstep(CB, Bm)
            wt = wt / 2
            T = sum((Bm[a][a] for a in range(n)), arb(0))
            if T > 8:
                r = T.mid()
                lg += wt * arb(r).log()
                Bm = bscale(Bm, arb(r))
        check('%s (%d slots): w = (2^-%d, 2^-%d,...): G(X* + ww^T) > 1 + |w|^2 = G(X*) + |w|^2' % (kind, n, i, j),
              good is not None, '' if good is None else 'certified after %d beats, log G / |w|^2 >= %s'
              % (good, (val / A(W2)).str(8, radius=False)))
        check('%s: along the orbit y_k >= y_0 mu^k (inequality used in the hand proof)' % kind, mono)
    # the ratio (G(X + ww^T) - G(X)) / |w|^2 is unbounded: 51 slots
    ctx.prec = 600
    m, c, g = 50, F(1, 4), F(514, 1000)
    x = F(7666, 10000)                                  # off-diagonal entry of the block divided by its diagonal entry
    cm = c + (1 - c) / m
    check('51 slots: c = 1/4, gamma = 514/1000 gives a PSD matrix', g * g <= cm)
    be = floor_dec(1 / GBup(m, c, F(1), x, 300), 80)
    Up = GBup(m, c, be, be * x, 300)                    # block scaled so that G(block) <= 1, hence G(X) = 1
    for K in (20, 40):
        w2, wB = F(7, 10) * F(1, 10**(K // 2)), F(1, 10) * F(1, 10**(K // 2))
        W2 = w2 * w2 + m * wB * wB
        st = [arb(0), 1 + A(w2 * w2), A(be + wB * wB), A(be * x + wB * wB), arb(0), arb(0), A(w2 * wB)]
        lg, wt, best = arb(0), arb(1), None
        for k in range(200):
            t = arb(st[1].mid())
            low = lg + wt * st[1].log()
            best = low if best is None or low > best else best
            lg += wt * t.log()
            st = beat(m, A(c), A(g), arb(0), arb(0), [z / t for z in st])
            wt = wt / 2
        ratio = (best.exp() - 1) / A(W2)
        check('51 slots: |w|^2 = %.2e: (G(X + ww^T) - G(X)) / |w|^2 >= %d' % (float(W2), math.floor(float(ratio.lower()))),
              Up <= 1 and ratio > 100)


# ---------------------------------------------------------------- symmetric reduced model
def beat(m, c, g, p, q, st):
    """one un-normalised beat of the symmetric family; st = a, alpha, b, e, v2, vB, y"""
    a, al, b, e, v2, vB, y = st
    a1 = a * a + p * p * v2 * v2 + m * q * q * vB * vB
    al1 = al * al + p * p * v2 * v2 + m * g * g * y * y
    b1 = b * b + (m - 1) * c * c * e * e + q * q * vB * vB + g * g * y * y
    e1 = 2 * c * b * e + (m - 2) * c * c * e * e + q * q * vB * vB + g * g * y * y
    S = b + (m - 1) * c * e
    v21 = p * v2 * (a + al) + m * q * vB * g * y
    vB1 = q * vB * (a + S) + p * v2 * g * y
    y1 = g * y * (al + S) + p * v2 * q * vB
    return [a1, al1, b1, e1, v21, vB1, y1]


def floor_dec(x, k):
    """largest multiple of 10^-k that is certainly <= the ball x"""
    v = (x * arb(10)**k).lower().floor().unique_fmpz()
    return F(int(v), 10**k)


def GBup(m, c, b, e, n):
    """upper bound (as a ball) of G on the block: (Tr Q^n)^(1/2^n)"""
    c, b, e = A(c), A(b), A(e)
    lg = arb(0)
    w = arb(1)
    for _ in range(n):
        b2 = b * b + (m - 1) * c * c * e * e
        e2 = 2 * c * b * e + (m - 2) * c * c * e * e
        t = arb(b2.mid())
        w = w / 2
        lg = lg + w * t.log()
        b = b2 / t
        e = e2 / t
    return (lg + w * (m * b).log()).exp()


def full_state(m, st):
    a, al, b, e, v2, vB, y = st
    n = m + 2
    M = [[F(0)] * n for _ in range(n)]
    M[0][0], M[1][1] = a, al
    M[0][1] = M[1][0] = v2
    for i in range(2, n):
        M[0][i] = M[i][0] = vB
        M[1][i] = M[i][1] = y
        for j in range(2, n):
            M[i][j] = b if i == j else e
    return mat(M)


def phase_C():
    say('Phase C (ball, full matrices): the criterion fails -- a > G(R) = 1 exactly, yet slot 2 passes 1/2')
    cases = [('six', 8, F(1, 50), F(1, 500), F(1, 3500), F(3, 10**12), 400, 400),
             ('pair', 4, F(1, 50), F(1, 2**105), F(1, 2**108), F(1, 2**236), 1600, 2500)]
    for kind, slots, p, v2, vB, dl, prec, maxn in cases:
        ctx.prec = prec
        m, c, g, b, e = block(kind)
        C = C_full(m, c, g, p)
        R = R_full(m, b, e)
        a = 1 + dl
        rho = full_state(m, [a, F(1), b, e, v2, vB, F(0)])
        idx = list(range(1, m + 2))
        ok = (is_psd(C) and is_psd(rho) and all(0 < C[i, j] < 1 for i in range(m + 2) for j in range(m + 2) if i != j)
              and sub(rho, idx) == R and Qx(sub(C, idx), R) == R and rho[0, 0] > 1)
        check('%d slots: C and rho are PSD, C_ij < 1 off the diagonal, Q(R) = R so G(R) = 1, rho_11 = 1 + %.4g > G(R)'
              % (slots, float(dl)), ok)
        X = bmat(rho)
        CB = bmat(C)
        res = None
        for k in range(maxn + 1):
            T = sum((X[i][i] for i in range(m + 2)), arb(0))
            for j in range(m + 2):
                if 2 * X[j][j] > T:
                    res = (k, j, (X[j][j] / T), (X[0][0] / T))
            if res:
                break
            X = bstep(CB, bscale(X, X[1][1]))
        check('%d slots: another slot carries more than half of the trace (majority wins, so the orbit ends there)' % slots,
              res is not None and res[1] != 0,
              '' if res is None else 'beat %d, slot %d has weight %s, slot 1 has %s'
              % (res[0], res[1] + 1, res[2].str(8), res[3].str(8)))
    # instance of the hand proof: every inequality of Theorem 4(b) along the orbit
    for kind, p, M, prec, maxn in (('six', F(1, 40), 300, 1500, 700), ('pair', F(1, 16), 10000, 21000, 21000)):
        ctx.prec = prec
        m, c, g, b, e = block(kind)
        cmin = min(c, g)
        K = 4 / cmin**2
        cond = p <= 1 / (2 * (K + 2)) and p <= cmin / 2
        eps2 = arb(2)**(-2 * M)
        # unit vector yhat = (1,..,1)/sqrt(m): v = eps (1, yhat)
        rm = arb(m).sqrt()
        st = [1 + eps2, arb(1), A(b), A(e), arb(2)**(-M), arb(2)**(-M) / rm, arb(0)]
        s = b + (m - 1) * c * e
        mu = A((1 + s) * g)
        cc, gg, pp, qq = A(c), A(g), A(p), A(p * g)
        N = None
        good_v = good_a = good_y = True
        slack = 1 + arb(2)**(-prec // 4)
        v0 = (st[4]**2 + m * st[5]**2).sqrt()
        t0 = time.time()
        step = max(1, maxn // 400)
        for k in range(maxn + 1):
            a, al, bb, ee, v2, vB, y = st
            lam_lower = max((al.lower(), (bb + (m - 1) * ee).lower()))      # lambda_max(R) >= these Rayleigh quotients
            lam_upper = al + bb + (m - 1) * ee                              # lambda_max(R) <= sum of the two diagonal blocks' maxima
            if N is None and k % step == 0:
                if not ((v2**2 + m * vB**2).sqrt() <= v0 * arb(2)**(-k) * slack):
                    good_v = False
                if not (a.log() <= arb(2)**(k + 1) * eps2 * slack):
                    good_a = False
                if k >= 1 and not (y * rm * slack >= A(p)**2 * A(g) * eps2 * mu**(k - 1)):
                    good_y = False
            if lam_lower >= A(K):
                N = k
                r = a / (A(cmin)**2 * lam_lower)
                break
            st = beat(m, cc, gg, pp, qq, st)
        beta = arb(2).log() / mu.log()
        n1 = ((A(K) / (A(p)**2 * A(g) * eps2)).log() / mu.log())
        check('%s: hand-proof instance p = %s, eps = 2^-%d: parameters admissible' % (kind, p, M), cond, 'K = %s' % K)
        check('%s: |v_n| <= 2^-n |v_0|, log a_n <= 2^(n+1) eps^2, |y_n| >= p^2 gamma eps^2 mu^(n-1) until lambda_max(R_n) >= K' % kind,
              good_v and good_a and good_y and N is not None, 'N = %s beats (%.0f s)' % (N, time.time() - t0))
        check('%s: N <= n_1 + 2 and r_N = a_N / G(R_N) <= 1/2' % kind,
              N is not None and N <= n1 + 2 and r <= arb(1) / 2, 'n_1 = %s, r_N <= %s' % (n1.str(8, radius=False), r.str(6, radius=False)))


# m, c, gamma, p, q, b = e, v2, vB, certified margin
TABLE = [
    (2, F(41, 50), F(9539, 10000), F(1, 50), F(9539, 500000), (F(25, 41), F(1000, 1681)), F(1, 2**105), F(1, 2**108), F(1, 2**236)),
    (6, F(14, 25), F(3979, 5000), F(1, 500), F(1, 1000), None, F(9, 100), F(1, 50), F(5, 10**11)),
    (10, F(9, 20), F(71, 100), F(47, 5000), F(9, 1250), None, F(163, 500), F(259, 5000), F(6, 10**8)),
    (20, F(1, 3), F(121, 200), F(187, 10000), F(133, 10000), None, F(37, 40), F(15071, 100000), F(7, 10**6)),
    (30, F(7, 25), F(551, 1000), F(4, 125), F(77, 5000), None, F(937, 1000), F(10373, 50000), F(5, 10**5)),
    (50, F(2, 9), F(487, 1000), F(507, 10000), F(229, 10000), None, F(118, 125), F(9721, 50000), F(26, 10**5)),
    (100, F(3, 20), F(199, 500), F(39, 500), F(261, 10000), None, F(949, 1000), F(616, 3125), F(87, 10**5)),
    (1000, F(1, 20), F(9, 40), F(73, 500), F(179, 10000), None, F(941, 1000), F(21869, 100000), F(13, 1000)),
    (10**4, F(1, 50), F(1407, 10000), F(179, 1000), F(43, 5000), None, F(118, 125), F(49827, 250000), F(53, 1000)),
    (10**5, F(1, 200), F(697, 10000), F(207, 1000), F(123, 50000), None, F(477, 500), F(136967, 500000), F(103, 1000)),
    (10**6, F(1, 500), F(437, 10000), F(117, 500), F(111, 100000), None, F(983, 1000), F(9343, 40000), F(185, 1000)),
]


def phase_D():
    say('Phase D: the symmetric family with m + 2 slots; certified relative leads a/G(R) - 1 that still lose (not claimed to be the largest)')
    rnd = random.Random(5)
    ok = True
    for _ in range(60):
        m = rnd.choice([2, 3, 4, 5])
        r = lambda: F(rnd.randint(1, 60), 61)
        c, g, p, q = r(), r(), r(), r()
        st = [r() for _ in range(7)]
        C = C_full(m, c, g, p, q)
        ok &= Qx(C, full_state(m, st)) == full_state(m, beat(m, c, g, p, q, st))
    check('exact: the seven-variable beat equals the full matrix beat on 60 random rational symmetric states', ok)
    for m, c, g, p, q, blk, v2, vB, dl in TABLE:
        ctx.prec = 1800 if m == 2 else 400
        cm = c + (1 - c) / m
        psdC = (0 <= c < 1 and min(p, q, g) > 0 and max(p, q, g) < 1 and
                is_psd(mat([[F(1), p, q], [p, F(1), g], [q, g, cm]])))
        if blk is None:
            U = GBup(m, c, F(1), F(1), 90)
            b = e = F(math.floor(float((1 / U).lower()) * 10**13), 10**13) if m < 1000 else F(math.floor(float((1 / U).lower()) * 10**9), 10**9)
        else:
            b, e = blk
        U = GBup(m, c, b, e, 90 if m > 2 else 400)
        a = 1 + dl
        psdR = b >= e >= 0 and a - v2 * v2 - m * vB * vB / (b + (m - 1) * e) >= 0
        lead = A(a) > U                              # alpha = 1 < a and G(B) <= U < a, no coherence inside R: G(R) = max(1, G(B)) < a
        st = [A(z) for z in (a, F(1), b, e, v2, vB, F(0))]
        cc, gg, pp, qq = [A(z) for z in (c, g, p, q)]
        res = None
        for k in range(3000):
            T = st[0] + st[1] + m * st[2]
            if 2 * st[1] > T or 2 * st[0] > T:
                res = (k, bool(2 * st[1] > T), st[1] / T, st[0] / T)
                break
            s = arb((1 / st[1]).mid())
            st = [z * s for z in beat(m, cc, gg, pp, qq, st)]
        check('%7d slots, c = %s: a = (1 + %.3g) with G(R) <= max(1, %s) < a, and slot 2 ends above 1/2'
              % (m + 2, c, float(dl), U.str(10, radius=False)), psdC and psdR and lead and res is not None and res[1],
              '' if res is None else 'beat %d: slot 2 %s, slot 1 %s' % (res[0], res[2].str(5), res[3].str(5)))


# ---------------------------------------------------------------- more exact helpers
def dot(U, V):
    n = U.nrows()
    return sum((U[i, j] * V[i, j] for i in range(n) for j in range(n)), fmpq(0))


def smul(t, X):
    n = X.nrows()
    return fmpq_mat(n, n, [t * X[i, j] for i in range(n) for j in range(n)])


def diag(d):
    n = len(d)
    return fmpq_mat(n, n, [d[i] if i == j else fmpq(0) for i in range(n) for j in range(n)])


def anti(U, V):
    return smul(fmpq(1, 2), U * V + V * U)


def lyap(H, N):
    """exact solution M (symmetric) of (N M + M N)/2 = H"""
    n = H.nrows()
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    pos = {p: k for k, p in enumerate(idx)}
    a = fmpq_mat(len(idx), len(idx))
    for r, (i, j) in enumerate(idx):
        for k in range(n):
            a[r, pos[min(i, k), max(i, k)]] += N[k, j] / 2
            a[r, pos[min(k, j), max(k, j)]] += N[i, k] / 2
    x = a.solve(fmpq_mat(len(idx), 1, [H[p] for p in idx]))
    return fmpq_mat(n, n, [x[pos[min(i, j), max(i, j)], 0] for i in range(n) for j in range(n)])


def is_pd(M):
    return is_psd(M) and M.det() > 0


def rnd_sym(rnd, n, k=4, dens=(1, 1, 2, 3)):
    b = [[fmpq(rnd.randint(-k, k), rnd.choice(dens)) for _ in range(n)] for _ in range(n)]
    return fmpq_mat(n, n, [b[i][j] + b[j][i] for i in range(n) for j in range(n)])


def rnd_psd(rnd, n, k=4, rank=None):
    r = rank or rnd.randint(1, n)
    b = fmpq_mat(n, r, [fmpq(rnd.randint(-k, k)) for _ in range(n * r)])
    X = b * b.transpose()
    return X if tr(X) > 0 else rnd_psd(rnd, n, k, rank)


def partition(lab):
    n = len(lab)
    return fmpq_mat(n, n, [fmpq(int(lab[i] == lab[j])) for i in range(n) for j in range(n)])


def rnd_C(rnd, n):
    """random PSD matrix, unit diagonal, entries in [0,1]: Schur products of planar Gram matrices, mixed with partitions"""
    C = fmpq_mat(n, n, [fmpq(1)] * (n * n))
    for _ in range(rnd.randint(1, 3)):
        t = [fmpq(rnd.randint(0, 9), 9) for _ in range(n)]
        u = [(2 * z / (1 + z * z), (1 - z * z) / (1 + z * z)) for z in t]
        C = had(C, fmpq_mat(n, n, [u[i][0] * u[j][0] + u[i][1] * u[j][1] for i in range(n) for j in range(n)]))
    if rnd.random() < .5:
        w = fmpq(rnd.randint(0, 6), 6)
        C = smul(w, C) + smul(1 - w, partition([rnd.randint(0, 2) for _ in range(n)]))
    return C


def rnd_cauchy(rnd, n, dim, den=3):
    """C_jk = 1/(1+|x_j-x_k|^2) with rational points x_j"""
    x = [[fmpq(rnd.randint(-4, 4), den) for _ in range(dim)] for _ in range(n)]
    return fmpq_mat(n, n, [1 / (1 + sum(((x[i][a] - x[j][a])**2 for a in range(dim)), fmpq(0))) for i in range(n) for j in range(n)])


def EF(C, X):
    S = had(C, X)
    return dot(X, S), dot(S * S, S)


def phase_E():
    say('Phase E (exact): Lemma 1, the inequalities behind G(X) >= f(X) = F/E, for random C and X')
    rnd = random.Random(11)
    ok, cnt = True, 0
    for _ in range(400):
        n = rnd.randint(2, 5)
        C, X = rnd_C(rnd, n), rnd_psd(rnd, n)
        E, F0 = EF(C, X)
        E1, F1 = EF(C, Qx(C, X))
        ok &= is_psd(C) and all(0 <= C[i, j] <= 1 for i in range(n) for j in range(n))
        ok &= E1 * E >= F0**2 and E1**3 <= F0**2 * F1 and F1 * E * E >= F0**2 * E1 and F0 <= E * tr(X) and F0 > 0
        cnt += 1
    check('E_1 E >= F^2, E_1^3 <= F^2 F_1, f(Q(X)) >= f(X)^2, 0 < f(X) <= Tr X on %d random rational pairs (C, X)' % cnt, ok)


def closed_frames(rnd):
    """exact closed frames Q(X) = X: list of (C, X, name)"""
    out = []
    pairs = []
    for u in (F(1, 2), F(1, 3), F(2, 3), F(4, 5), F(9, 10)):
        c = (1 + u * u) / 2
        b = 1 / (1 + u * u)
        pairs.append((mat([[1, c], [c, 1]]), mat([[b, u * b / c], [u * b / c, b]]), 'pair c=%s' % c))
    blocks = []
    for m in range(3, 9):
        b = F(4 * (m - 1), m * m)
        e = b * F(m - 2, m - 1)
        blocks.append((mat([[F(1) if i == j else F(1, 2) for j in range(m)] for i in range(m)]),
                       mat([[b if i == j else e for j in range(m)] for i in range(m)]), 'block m=%d c=1/2' % m))
    circ = []
    while len(circ) < 25:                              # circulant sigma; then C = tau sigma / sigma^2 entrywise
        n = rnd.randint(3, 6)
        s = [F(rnd.randint(8, 20))] + [F(0)] * (n - 1)
        for d in range(1, n // 2 + 1):
            s[d] = s[n - d] = F(rnd.randint(1, 9))
        sg = mat([[s[(i - j) % n] for j in range(n)] for i in range(n)])
        q = sg * sg
        tau = q[0, 0] / sg[0, 0]
        C = fmpq_mat(n, n, [tau * sg[i, j] / q[i, j] for i in range(n) for j in range(n)])
        if is_psd(sg) and is_psd(C) and all(C[i, j] <= 1 for i in range(n) for j in range(n)):
            circ.append((C, smul(1 / tau**2, q), 'circulant n=%d' % n))
    base = pairs + blocks + circ
    out += base
    for _ in range(40):                                # direct sums, arbitrary retention p between the two blocks
        (C1, X1, n1), (C2, X2, n2) = rnd.choice(base[:11]), rnd.choice(base[:11])
        a, b = C1.nrows(), C2.nrows()
        p = fmpq(rnd.randint(0, 5), 20)
        C = fmpq_mat(a + b, a + b, [C1[i, j] if i < a and j < a else C2[i - a, j - a] if i >= a and j >= a else p for i in range(a + b) for j in range(a + b)])
        X = fmpq_mat(a + b, a + b, [X1[i, j] if i < a and j < a else X2[i - a, j - a] if i >= a and j >= a else fmpq(0) for i in range(a + b) for j in range(a + b)])
        if is_psd(C):
            out.append((C, X, n1 + ' + ' + n2))
    # classes with two slots: pure states of a class next to a coherent pair, rotated inside the class by (3/5, 4/5)
    c = F(5, 8)
    b, u = F(4, 5), F(1, 2)
    C = mat([[1, 1, c, F(1, 2)], [1, 1, c, F(1, 2)], [c, c, 1, F(1, 2)], [F(1, 2), F(1, 2), F(1, 2), 1]])
    X = mat([[b, 0, u * b / c, 0], [0, 0, 0, 0], [u * b / c, 0, b, 0], [0, 0, 0, 0]])
    U = mat([[F(3, 5), F(4, 5), 0, 0], [F(-4, 5), F(3, 5), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    out.append((C, U * X * U.transpose(), 'rotated pair on classes {1,2},{3},{4}'))
    Pu = mat([[F(9, 25), F(12, 25), 0, 0], [F(12, 25), F(16, 25), 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]])
    out.append((C, Pu, 'pure state of the class {1,2}'))
    return out


def phase_F():
    say('Phase F (exact): Lemma 2 on closed frames Q(X) = X: G(R) >= f(R) >= 1 - a for every slot, equality only for class-pure frames')
    rnd = random.Random(12)
    fr = closed_frames(rnd)
    ok, eq, cnt, okf = True, [], 0, True
    for C, X, name in fr:
        n = C.nrows()
        okf &= Qx(C, X) == X and is_psd(X) and is_psd(C)
        for i in range(n):
            a = X[i, i]
            if a == 0:
                continue
            idx = [k for k in range(n) if k != i]
            R, CR = sub(X, idx), sub(C, idx)
            if tr(R) == 0:
                continue
            E, F0 = EF(CR, R)
            coh = any(X[i, k] * C[i, k] != 0 for k in idx)
            cnt += 1
            if coh:
                ok &= F0 >= (1 - a) * E
                if F0 == (1 - a) * E:
                    eq.append(name)
            else:
                ok &= a == 1 and Qx(CR, R) == R
    check('%d exact closed frames (uniform blocks, 25 non-uniform circulant C, direct sums, class rotations)' % len(fr), okf)
    check('f(R) >= tau - a on %d (frame, slot) pairs' % cnt, ok)
    check('equality occurs exactly for the pure state inside one class', sorted(set(eq)) == ['pure state of the class {1,2}'], str(sorted(set(eq))))


def phase_G():
    say('Phase G (exact): the partition identity, inequality (*) on the cone K+, and the membership formulas')
    rnd = random.Random(13)
    ok = True
    for _ in range(300):
        n = rnd.randint(2, 6)
        lab = [rnd.randint(0, n - 1) for _ in range(n)]
        P = partition(lab)
        Aa, W = rnd_sym(rnd, n), rnd_sym(rnd, n)
        M = anti(Aa, W)
        Xi = W * Aa - Aa * W
        s = fmpq(0)
        for u in set(lab):
            Pj = diag([fmpq(int(z == u)) for z in lab])
            Ej = W * Pj * Aa - Aa * Pj * W
            s += dot(Ej, Ej)
        PM, PX = had(P, M), had(P, Xi)
        ok &= dot(Aa * Aa, had(P, W * W)) - dot(PM, PM) == s / 2 - dot(PX, PX) / 4
        ok &= s * len(set(lab)) >= dot(Xi, Xi)
    check('Tr(A^2 P(W^2)) - |P(M)|^2 = (1/2) sum |E_j|^2 - (1/4)|P([W,A])|^2 on 300 random rational cases', ok)
    ok, cnt = True, 0
    for _ in range(3000):
        n = rnd.randint(3, 6)
        C = fmpq_mat(n, n)
        need = fmpq(0)
        for _k in range(rnd.randint(1, 3)):
            lab = [rnd.randint(0, rnd.randint(1, n - 1)) for _ in range(n)]
            r = len(set(lab))
            if 2 <= r < n:
                w = fmpq(rnd.randint(0, 5))
                C += smul(w, partition(lab))
                need += w * (1 - fmpq(2, r))
        wi = fmpq(rnd.randint(0, 6))
        C += smul(wi, partition(list(range(n)))) + smul(need - fmpq(2, n) * wi, partition([0] * n))
        Aa, W = rnd_sym(rnd, n), rnd_sym(rnd, n)
        M = anti(Aa, W)
        cnt += 1
        ok &= dot(C, had(M, M)) <= dot(had(C, Aa * Aa), W * W)
    check('(*) sum C M^2 <= Tr((C o A^2) W^2) on %d random cases on the boundary w_J + (2/n) w_I = sum w_P (1 - 2/r_P)' % cnt, ok)
    ok = True
    for _ in range(2000):                              # three slots: decomposition with weights >= 0 iff 1 - C is a metric
        a, b, c = [fmpq(rnd.randint(0, 20), 20) for _ in range(3)]
        lo, hi = max(fmpq(0), (a + b + c - 1) / 2), min(a, b, c)
        ok &= (lo <= hi) == (a + b <= 1 + c and a + c <= 1 + b and b + c <= 1 + a)
    check('three slots: weights j, C_12 - j, C_13 - j, C_23 - j, 1 - sum C + 2j can be chosen >= 0 iff C_ij + C_ik <= 1 + C_jk', ok)
    ok = True
    S8 = list(product((0, 1), repeat=3))
    chi = lambda u, x: (-1) ** sum(p * q for p, q in zip(u, x))
    for _ in range(100):                               # Z_2^3: C = sum p_a chi_a = w_J J + w_I I + sum w_a P_a
        cb = [fmpq(rnd.randint(0, 12), 12) for _ in range(3)]
        pa = {u: fmpq(1, 8) * math.prod([(1 + z) if not k else (1 - z) for k, z in zip(u, cb)], start=fmpq(1)) for u in S8}
        s = min(pa[u] for u in S8 if any(u))
        w = {u: 2 * (pa[u] - s) for u in S8 if any(u)}
        wI, wJ = 8 * s, 2 * pa[(0, 0, 0)] - 1 + 6 * s
        for x in S8:
            for y in S8:
                z = [(p + q) % 2 for p, q in zip(x, y)]
                val = wJ + wI * int(x == y) + sum((w[u] for u in w if chi(u, z) == 1), fmpq(0))
                ok &= val == math.prod([zb if k else fmpq(1) for k, zb in zip(z, cb)], start=fmpq(1))
        ok &= (wJ + wI / 4 >= 0) == (pa[(0, 0, 0)] + 4 * s >= fmpq(1, 2))
        ok &= s == math.prod([1 - z for z in cb], start=fmpq(1)) / 8
    check('three bits: decomposition of the bitwise C and the condition prod(1+c_b) + 4 prod(1-c_b) >= 4', ok)
    ok, cnt = True, 0
    for _ in range(1500):                              # random sign flips: C = p_0 J + sum p_a eps_a eps_a^T, p_0 >= 1/2
        n = rnd.randint(3, 7)
        ws = [rnd.randint(1, 6) for _ in range(rnd.randint(1, 5))]
        p0 = sum(ws) + rnd.choice([0, 0, 1, 5])
        total = p0 + sum(ws)
        J = partition([0] * n)
        C, D = smul(fmpq(p0, total), J), smul(fmpq(2 * p0 - total, total), J)
        for w in ws:
            eps = [rnd.choice((-1, 1)) for _ in range(n)]
            C += fmpq_mat(n, n, [fmpq(w * x * y, total) for x in eps for y in eps])
            D += smul(fmpq(2 * w, total), partition(eps))
        Aa, W = rnd_sym(rnd, n), rnd_sym(rnd, n)
        M = anti(Aa, W)
        ok &= C == D and dot(C, had(M, M)) <= dot(had(C, Aa * Aa), W * W)
        cnt += 1
    check('random sign flips, probability of no flip p_0 >= 1/2: C = (2p_0-1) J + 2 sum p_a P_a (two blocks each), and (*) on %d random cases' % cnt, ok)
    ok, cnt = True, 0
    for k in (2, 3, 4):                                # translation-invariant C on k bits: enough is p_0 + 2^(k-1) min p_a >= 1/2
        Sk = list(product((0, 1), repeat=k))
        zero = (0,) * k
        for _ in range(12):
            raw = {u: fmpq(rnd.randint(0, 9)) for u in Sk}
            raw[zero] += rnd.randint(0, 9 * 2**k) + 1
            tot = sum(raw.values(), fmpq(0))
            pa = {u: v / tot for u, v in raw.items()}
            s = min(v for u, v in pa.items() if u != zero)
            w = {u: 2 * (pa[u] - s) for u in Sk if u != zero}
            wI, wJ = 2**k * s, 2 * pa[zero] - 1 + (2**k - 2) * s
            for z in Sk:
                ok &= wJ + wI * int(z == zero) + sum((w[u] for u in w if chi(u, z) == 1), fmpq(0)) == sum((pa[u] * chi(u, z) for u in Sk), fmpq(0))
            ok &= (wJ + fmpq(2, 2**k) * wI >= 0) == (pa[zero] + 2**(k - 1) * s >= fmpq(1, 2))
            cnt += 1
    check('translation-invariant C on 2, 3, 4 bits: decomposition, and w_J + (2/n) w_I >= 0 iff p_0 + 2^(k-1) min p_a >= 1/2 (%d cases)' % cnt, ok)


def chain(C, Aa, eps, o=0):
    """every matrix of the proof of Theorem 2; returns list of booleans"""
    n = C.nrows()
    t = [2 / C[j, o] - 1 + eps for j in range(n)]
    T = diag(t)
    K = fmpq_mat(n, n, [(t[i] + t[j]) / 2 - 1 / C[i, j] for i in range(n) for j in range(n)])
    A2 = Aa * Aa
    B = T - Aa
    N = T - smul(fmpq(2), Aa) + had(C, A2)
    X = had(had(K, C), A2)
    r = [is_psd(K), all(K[i, i] > 0 for i in range(n)), is_pd(X), anti(T, N) == B * B + X, is_pd(N)]
    L = lyap(B * B, N)
    M = lyap(X, N)
    r += [M == T - L, is_psd(L), is_psd(L + N - smul(fmpq(2), B)), is_psd(had(C, A2) - M), is_psd(X - had(K, M))]
    return r


def rnd_good_C(rnd, n):
    kind = rnd.choice(['cauchy1', 'cauchy2', 'cauchy4', 'two-valued'])
    if kind == 'two-valued':
        c = fmpq(rnd.randint(1, 19), 20)
        lab = [rnd.randint(0, n - 1) for _ in range(n)]
        return smul(c, partition([0] * n)) + smul(1 - c, partition(lab)), kind
    return rnd_cauchy(rnd, n, int(kind[-1]), rnd.choice([1, 3, 10])), kind


def phase_H():
    say('Phase H (exact): Theorem 2 -- 1/C conditionally negative definite: every link of the proof, and inequality (M) itself')
    rnd = random.Random(14)
    cnt, bad, kinds = 0, 0, {}
    links = None
    while cnt < 260:
        n = rnd.randint(2, 5)
        C, kind = rnd_good_C(rnd, n)
        Aa = rnd_sym(rnd, n)
        eps = fmpq(1, rnd.choice([1, 10, 1000]))
        t = [2 / C[j, 0] - 1 + eps for j in range(n)]
        if Aa.det() == 0 or (diag(t) - Aa).det() == 0:
            continue
        r = chain(C, Aa, eps)
        links = [x and y for x, y in zip(links, r)] if links else r
        cnt += 1
        kinds[kind] = kinds.get(kind, 0) + 1
    names = ['K >= 0', 'diag K > 0', 'X = (K o C) o A^2 > 0', '(TN+NT)/2 = (T-A)^2 + X', 'N > 0', 'L_N^-1(X) = T - L', 'L >= 0',
             'N + L >= 2(T-A)', 'L_N^-1(X) <= C o A^2', 'K o L_N^-1(X) <= X']
    for nm, v in zip(names, links):
        check('%-28s on %d random rational (C, A)' % (nm, cnt), v)
    say('    kinds of C: %s' % kinds)
    ok, cnt, mx = True, 0, 0.0
    for _ in range(6000):
        n = rnd.randint(2, 6)
        C, kind = rnd_good_C(rnd, n)
        Y, X = rnd_sym(rnd, n), rnd_psd(rnd, n)
        if rnd.random() < .5:                          # strongly correlated choice: S close to Y or to Y^2
            X = Y * Y + smul(fmpq(1, 20), X)
        S = had(C, X)
        Y2 = Y * Y
        NC = sum((Y[i, j]**2 / C[i, j] for i in range(n) for j in range(n)), fmpq(0))
        lhs, rhs = dot(S, Y2)**2, NC * dot(S * S, had(C, Y2))
        ok &= lhs <= rhs
        cnt += 1
        if rhs != 0:
            mx = max(mx, float(lhs / rhs))
    check('(M): Tr(S Y^2)^2 <= (sum Y_jk^2/C_jk) Tr(S^2 (C o Y^2)) on %d random rational (C, X, Y)' % cnt, ok, 'largest ratio %.9f' % mx)


def G_pair(C, X, n=70):
    return G_enclosure(C, X, n)


def rand_w(rnd, n):
    return [fmpq(rnd.randint(-9, 9), rnd.choice([1, 10, 100, 1000])) for _ in range(n)]


def outer(w):
    return fmpq_mat(len(w), len(w), [x * y for x in w for y in w])


def down(x, k=30):
    return fq(floor_dec(arb(x), k))


def orbit_winner(C, rho, maxn=4000):
    """ball orbit of the full state; returns (beat, slot) once a slot certainly carries more than half of the trace"""
    n = C.nrows()
    X, CB = bmat(rho), bmat(C)
    for k in range(maxn):
        T = sum((X[i][i] for i in range(n)), arb(0))
        for j in range(n):
            if 2 * X[j][j] > T:
                return k, j
        X = bstep(CB, bscale(X, T))
    return None


def phase_I():
    ctx.prec = 700
    say('Phase I (ball): first step, Lipschitz bound and criterion for C in the two sufficient classes')
    rnd = random.Random(15)
    good = viol = und = lip = 0
    for q in range(500):
        n = rnd.randint(2, 5)
        if q % 4 == 0 and n >= 3:                      # three slots with 1 - C a metric
            n = 3
            while True:
                a, b, c = [fmpq(rnd.randint(1, 20), 20) for _ in range(3)]
                if a + b <= 1 + c and a + c <= 1 + b and b + c <= 1 + a:
                    break
            C = fmpq_mat(3, 3, [1, a, b, a, 1, c, b, c, 1])
        else:
            C, _k = rnd_good_C(rnd, n)
        X, w = rnd_psd(rnd, n), rand_w(rnd, n)
        W2 = sum((z * z for z in w), fmpq(0))
        if W2 == 0:
            continue
        l0, u0 = G_pair(C, X)
        l1, u1 = G_pair(C, X + outer(w))
        if u1 <= l0 + arb(W2):
            good += 1
        elif l1 > u0 + arb(W2):
            viol += 1
        else:
            und += 1
        X2 = rnd_psd(rnd, n)
        l2, u2 = G_pair(C, X2)
        d = sum((arb(C[i, j]) * arb(X[i, j] - X2[i, j])**2 for i in range(n) for j in range(n)), arb(0)).sqrt()
        lip += int(u2 - l0 <= d + arb(2)**(-60) and u0 - l2 <= d + arb(2)**(-60))
    check('G(X + ww^T) <= G(X) + |w|^2: %d certified, %d undecided, %d violated' % (good, und, viol), viol == 0 and good >= 400)
    check('|G(X) - G(X\')| <= |sqrt(C) o (X - X\')|_F on %d of %d random pairs' % (lip, good + und + viol), lip == good + und + viol)
    win = tot = 0
    late = 0
    while tot < 150:
        n = rnd.randint(3, 6)
        C, _k = rnd_good_C(rnd, n)
        if any(C[0, k] == 1 for k in range(1, n)):
            continue
        idx = list(range(1, n))
        R = rnd_psd(rnd, n - 1, rank=n - 1)
        if R.det() == 0:
            continue
        lo, up = G_pair(sub(C, idx), R)
        a = down(up) * (1 + fmpq(1, rnd.choice([10**2, 10**4, 10**7])))
        if not arb(a) > up:
            continue
        v = fmpq_mat(n - 1, 1, [fmpq(rnd.randint(-9, 9)) for _ in range(n - 1)])
        q0 = (v.transpose() * R.inv() * v)[0, 0]
        if q0 == 0:
            continue
        s = fq(F(math.floor(math.sqrt(float(a / q0)) * 0.97 * 10**6), 10**6)) * rnd.choice([1, 1, fmpq(1, 3)])
        rho = fmpq_mat(n, n, [a if i == j == 0 else s * v[max(i, j) - 1, 0] if min(i, j) == 0 else R[i - 1, j - 1] for i in range(n) for j in range(n)])
        if not is_psd(rho):
            continue
        tot += 1
        res = orbit_winner(C, rho)
        if res is not None and res[1] == 0:
            win += 1
            late = max(late, res[0])
    check('criterion: a = (1 + 10^-2..10^-7) G(R), random coherences up to 97%% of the PSD limit: slot i wins %d of %d' % (win, tot), win == tot, 'latest decision at beat %d' % late)


def lam_encl(M, k=60):
    """ball enclosure of the largest eigenvalue of a PSD ball matrix: (Tr M^(2^k)/n)^(1/2^k) <= lambda <= (Tr M^(2^k))^(1/2^k)"""
    n = len(M)
    X = arb_mat(n, n, [M[i][j] for i in range(n) for j in range(n)])
    lg, w = arb(0), arb(1)
    for _ in range(k):
        t = sum((X[i, i] for i in range(n)), arb(0)).mid()
        lg += w * arb(t).log()
        X = X * (1 / arb(t))
        w = w / 2
        X = X * X
    T = sum((X[i, i] for i in range(n)), arb(0))
    return (lg + w * (T / n).log()).exp().lower(), (lg + w * T.log()).exp().upper()


def rungs(C, R):
    """N_0, N_1^2 exact; S_1, S_2 as enclosures"""
    n = C.nrows()
    n0 = lambda Z: max(sum((C[j, k]**2 * Z[k, k] for k in range(n)), fmpq(0)) for j in range(n))
    Q1 = Qx(C, R)
    s1 = lam_encl(bmat(had(C, R)))
    s2 = lam_encl(bmat(had(C, Q1)))
    return n0(R), n0(Q1), s1, (s2[0].sqrt().lower(), s2[1].sqrt().upper())


def phase_J():
    ctx.prec = 400
    say('Phase J: Theorem 5 -- the four functionals valid for every C (random C, not in the good classes)')
    rnd = random.Random(16)
    ok0 = ok1 = okS1 = okS2 = okG = True
    tol = arb(2)**(-40)
    for _ in range(250):
        n = rnd.randint(2, 5)
        C, R, w = rnd_C(rnd, n), rnd_psd(rnd, n), rand_w(rnd, n)
        W2 = sum((z * z for z in w), fmpq(0))
        R1 = Qx(C, R) + outer(w)
        a, b = rungs(C, R), rungs(C, R1)
        ok0 &= b[0] <= a[0]**2 + W2
        # N_1(R1) <= N_1(R)^2 + |w|^2  <=>  N_1(R1)^2 <= (N_1(R)^2 + |w|^2)^2, both sides rational
        ok1 &= b[1] <= (a[1] + W2)**2
        okS1 &= bool(b[2][0] <= a[2][1]**2 + arb(W2) + tol)
        okS2 &= bool(b[3][0] <= a[3][1]**2 + arb(W2) + tol)
        lo, up = G_pair(C, R)
        okG &= bool(lo <= arb(a[0]) + tol and lo <= arb(a[1]).sqrt() + tol and lo <= a[2][1] + tol and lo <= a[3][1] + tol)
    check('N_0(Q(R) + ww^T) <= N_0(R)^2 + |w|^2 (exact), 250 random cases', ok0)
    check('N_1(Q(R) + ww^T) <= N_1(R)^2 + |w|^2 (exact)', ok1)
    check('S_1 and S_2: no violation of the same inequality (ball)', okS1 and okS2)
    check('G(R) <= N_0, N_1, S_1, S_2 (ball)', okG)
    win = tot = 0
    while tot < 150:
        n = rnd.randint(3, 6)
        C = rnd_C(rnd, n)
        if any(C[0, k] == 1 for k in range(1, n)):
            continue
        R = rnd_psd(rnd, n - 1, rank=n - 1)
        if R.det() == 0:
            continue
        a0, a1, s1, s2 = rungs(sub(C, list(range(1, n))), R)
        low = min(arb(a0), arb(a1).sqrt(), s1[1], s2[1], key=lambda z: float(z))
        a = down(low.upper(), 20) + fmpq(1, 10**6)
        v = fmpq_mat(n - 1, 1, [fmpq(rnd.randint(-9, 9)) for _ in range(n - 1)])
        q0 = (v.transpose() * R.inv() * v)[0, 0]
        if q0 == 0:
            continue
        s = fq(F(math.floor(math.sqrt(float(a / q0)) * 0.97 * 10**6), 10**6))
        rho = fmpq_mat(n, n, [a if i == j == 0 else s * v[max(i, j) - 1, 0] if min(i, j) == 0 else R[i - 1, j - 1] for i in range(n) for j in range(n)])
        if not is_psd(rho):
            continue
        tot += 1
        res = orbit_winner(C, rho)
        win += int(res is not None and res[1] == 0)
    check('a = min(N_0, N_1, S_1, S_2)(R) + 10^-6 for arbitrary random C: slot i wins %d of %d' % (win, tot), win == tot)


def phase_K():
    say('Phase K: classes with several slots, and a register with independent dephasing of every bit')
    h = F(1, 2)
    C = mat([[1, 1, h], [1, 1, h], [h, h, 1]])
    X = mat([[10, 0, 0], [0, 8, 8], [0, 8, 9]])
    okp = is_psd(C) and is_psd(X)
    seq = [X]
    for _ in range(12):
        seq.append(Qx(C, seq[-1]))
    d = [[Z[i, i] for i in range(3)] for Z in seq]
    beatn = next((k for k, z in enumerate(d) if 2 * z[2] > sum(z, fmpq(0))), None)
    check('naive class version fails (exact): lambda_max(rho_KK) = 10 > 9 = G(slot 3), diagonals %s; slot 3 passes 1/2'
          % [[str(x) for x in z] for z in d[1:4]], okp and beatn is not None, 'at beat %s' % beatn)
    # independent bits, per-bit factor g: Theorem 3 covers up to k bits; string 0 against the m strings of weight one breaks the first step
    ctx.prec = 300
    ok, rows = True, []
    for name, gam, k0, m0 in (('1/2', arb(1) / 2, 2, 35), ('1/sqrt 2', 1 / arb(2).sqrt(), 4, 12), ('4/5', arb(4) / 5, 6, 14), ('9/10', arb(9) / 10, 13, 24),
                              ('19/20', arb(19) / 20, 27, 44), ('99/100', arb(99) / 100, 138, 204), ('999/1000', arb(999) / 1000, 1385, 2004)):
        def good(k):
            return ((1 + gam) / 2)**k + arb(2)**(k - 1) * ((1 - gam) / 2)**k - arb(1) / 2
        def mult(m):                                   # multiplier g (1 + s), s = top eigenvalue of the coherent closed frame of m slots, retention g^2
            cc = gam**2
            BB = 1 + 2 * (m - 1) / cc - (m - 1)
            disc = BB * BB - 4 * m * (m - 1) * (1 - cc) / cc**2
            return arb(0) if disc < 0 else gam * (1 + (BB + disc.sqrt()) / (2 * m))
        ok &= bool(good(k0) > 0) and bool(good(k0 + 1) < 0) and bool(mult(m0) > 2) and bool(mult(m0 - 1) < 2)
        rows.append('%s: %d / %d' % (name, k0, m0))
    check('independent bits, factor g per bit: ((1+g)/2)^k + 2^(k-1) ((1-g)/2)^k >= 1/2 up to k bits / multiplier g(1+s) > 2 from m bits', ok, '; '.join(rows))
    # slots 0, e_1..e_12 with per-bit factor 2^(-1/2): C_{0,e} = 2^(-1/2), C_{e,e'} = 1/2
    ctx.prec = 400
    m = 12
    b, e = F(4 * (m - 1), m * m), F(4 * (m - 2), m * m)
    g = 1 / arb(2).sqrt()
    s = b + (m - 1) * h * e
    mu = g * A(1 + s)
    exact_frame = (b * b + (m - 1) * h * h * e * e == b and 2 * h * b * e + (m - 2) * h * h * e * e == e)
    check('12 bits, per-bit factor 1/sqrt 2: 1 (+) block on the strings e_1..e_12 is a closed frame with multiplier (1+s)/sqrt 2 > 2', exact_frame and mu > 2,
          'multiplier %s; 11 bits: %s' % (mu.str(9, radius=False), (g * A(1 + F(20, 11))).str(9, radius=False)))
    ctx.prec = 40000
    g = 1 / arb(2).sqrt()
    p = arb(2)**(-arb(11) / 2)
    K = arb(16)
    M0 = 9000
    eps2 = arb(2)**(-2 * M0)
    rm = arb(m).sqrt()
    st = [1 + eps2, arb(1), A(b), A(e), arb(2)**(-M0), arb(2)**(-M0) / rm, arb(0)]
    hh, q = A(h), p * g
    N, t0 = None, time.time()
    for k in range(30000):
        lam = max((st[1].lower(), (st[2] + (m - 1) * st[3]).lower()))
        if lam >= K:
            N = k
            break
        st = beat(m, hh, g, p, q, st)
    r = st[0] / (hh**2 * lam) if N is not None else arb(1)
    check('23 bits, per-bit factor 1/sqrt 2 (slot i differs from string 0 in 11 further bits, p = 2^-5.5): p <= 1/(2(K+2)), p <= c_min/2; a = 1 + 2^-%d > G(R) = 1 loses' % (2 * M0),
          p <= 1 / (2 * (K + 2)) and p <= hh / 2 and N is not None and r <= arb(1) / 2, 'lambda_max(R) >= 16 at beat %s, then a/G(R) <= %s (%.0f s)' % (N, r.str(6, radius=False), time.time() - t0))


def beat2(m, ca, cb, g, pA, pB, st):
    """one un-normalised beat of the two-cloud family; st = a, diag/off of A, diag/off of B, cross entry, vA, vB"""
    a, b1, e1, b2, e2, y, vA, vB = st
    wA, wB, z = pA * vA, pB * vB, g * y
    SA, SB = b1 + (m - 1) * ca * e1, b2 + (m - 1) * cb * e2
    return [a * a + m * wA**2 + m * wB**2,
            b1**2 + (m - 1) * (ca * e1)**2 + m * z * z + wA**2, 2 * b1 * ca * e1 + (m - 2) * (ca * e1)**2 + m * z * z + wA**2,
            b2**2 + (m - 1) * (cb * e2)**2 + m * z * z + wB**2, 2 * b2 * cb * e2 + (m - 2) * (cb * e2)**2 + m * z * z + wB**2,
            z * (SA + SB) + wA * wB, wA * (a + SA) + m * z * wB, wB * (a + SB) + m * z * wA]


def phase_L():
    say('Phase L (exact, last orbit ball): how sharp Theorem 2 is -- one more slot next to a uniform block, and two uniform blocks')
    ok1 = ok2 = True
    rows = []
    for m in list(range(5, 13)) + [50]:
        n = m + 1
        mk = lambda gm: mat([[F(1) if i == j else (gm if min(i, j) == 0 else F(1, 2)) for j in range(n)] for i in range(n)])
        g1, g2 = F(2 * m, 3 * m - 1), F(2 * m, 3 * m - 2)
        def cnd(C):                                    # Schoenberg: 1/C_j0 + 1/C_k0 - 1 - 1/C_jk is PSD
            return is_psd(fmpq_mat(n, n, [1 / C[i, 0] + 1 / C[j, 0] - 1 - 1 / C[i, j] for i in range(n) for j in range(n)]))
        ok1 &= cnd(mk(g1)) and not cnd(mk(g1 + F(1, 10**6)))
        gm = g2 + F(1, 10**6)
        b, e = F(4 * (m - 1), m * m), F(4 * (m - 2), m * m)
        C = mk(gm)
        X = mat([[F(1) if i == j == 0 else F(0) if min(i, j) == 0 else b if i == j else e for j in range(n)] for i in range(n)])
        Y = fmpq_mat(n, n, [fmpq(1) if (i == 0) != (j == 0) else fmpq(0) for i in range(n) for j in range(n)])
        sg, CY = had(C, X), had(C, Y)
        LY = sg * CY + CY * sg
        lam = LY[0, 1]
        ok2 &= is_psd(C) and Qx(C, X) == X and LY == smul(lam, Y) and lam > 2
        rows.append('m=%d: %.4f / %.4f' % (m, float(g1), float(g2)))
    check('1/C is conditionally negative definite exactly up to gamma = 2m/(3m-1)', ok1)
    check('just above gamma = 2m/(3m-2) a closed frame has a multiplier > 2, so the first step fails there', ok2)
    say('    holds up to / fails from: ' + '; '.join(rows))
    # two clouds of m slots, inner retentions cA, cB, cross retention gamma: harmonic mean versus geometric mean
    def frame(m, x):
        """uniform block: sigma has eigenvalue s on (1,..,1) and x s elsewhere; returns c, s, b, e"""
        c = 1 / (1 + m * x / (1 + (m - 1) * x * x))
        s = 1 / (c * (1 + x))
        return c, s, (s * s + (m - 1) * x * x * s * s) / m, (s * s - x * x * s * s) / m
    ok3 = ok4 = True
    rows = []
    for m, xa, xb, g in ((12, F(1, 15), F(1, 150), F(7499, 10000)), (20, F(1, 30), F(1, 190), F(3769, 5000)), (40, F(1, 60), F(1, 400), F(7471, 10000))):
        cA, sA, bA, eA = frame(m, xa)
        cB, sB, bB, eB = frame(m, xb)
        n = 2 * m
        blk = lambda i, j, d, inA, inB, cr: (d[0 if i < m else 1] if i == j else inA if max(i, j) < m else inB if min(i, j) >= m else cr)
        mkC = lambda gm: mat([[blk(i, j, (F(1), F(1)), cA, cB, gm) for j in range(n)] for i in range(n)])
        X = mat([[blk(i, j, (bA, bB), eA, eB, F(0)) for j in range(n)] for i in range(n)])
        C = mkC(g)
        Y = fmpq_mat(n, n, [fmpq(int((i < m) != (j < m))) for i in range(n) for j in range(n)])
        sg, CY = had(C, X), had(C, Y)
        LY = sg * CY + CY * sg
        har = 2 / (1 / cA + 1 / cB)
        ok3 &= is_psd(C) and Qx(C, X) == X and is_pd(X) and LY == smul(fq(g * (sA + sB)), Y) and g * (sA + sB) > 2 and har < g
        C = mkC(har)
        ok4 &= is_psd(fmpq_mat(n, n, [1 / C[i, 0] + 1 / C[j, 0] - 1 - 1 / C[i, j] for i in range(n) for j in range(n)]))
        rows.append('m=%d: c_A=%.4f c_B=%.4f harmonic mean %.4f, gamma=%.4f, multiplier %.4f' % (m, cA, cB, har, g, g * (sA + sB)))
    check('two clouds: gamma above the harmonic mean and C still PSD: an exact closed frame has a multiplier > 2', ok3, '; '.join(rows))
    check('two clouds: at gamma = harmonic mean 1/C is conditionally negative definite', ok4)
    rnd, same = random.Random(18), True
    for _ in range(40):                                # the reduced beat equals the full matrix beat
        mm = rnd.choice([2, 3])
        q = [F(rnd.randint(1, 60), 61) for _ in range(13)]
        z = [0] + [1] * mm + [2] * mm
        CC = {(0, 1): q[0], (0, 2): q[1], (1, 1): q[2], (2, 2): q[3], (1, 2): q[4]}
        full = lambda t: mat([[(t[0], t[1], t[3])[z[i]] if i == j else {(0, 1): t[6], (0, 2): t[7], (1, 1): t[2], (2, 2): t[4], (1, 2): t[5]}[min(z[i], z[j]), max(z[i], z[j])]
                               for j in range(2 * mm + 1)] for i in range(2 * mm + 1)])
        Cf = mat([[F(1) if i == j else CC[min(z[i], z[j]), max(z[i], z[j])] for j in range(2 * mm + 1)] for i in range(2 * mm + 1)])
        same &= Qx(Cf, full(q[5:])) == full(beat2(mm, q[2], q[3], q[4], q[0], q[1], q[5:]))
    check('exact: the eight-variable beat equals the full matrix beat on 40 random rational states', same)
    # Theorem 4 on the last example: C_ik = p (C_R u)_k with u uniform on cloud A, v = eps (1,..,1), a = 1 + eps^2
    ctx.prec = 4000
    p, M0 = F(1, 50), 600
    cmin = min(cA, cB, g)
    K = 4 / cmin**2
    pA, pB = A(p * (cA + (1 - cA) / m)), A(p * g)
    ca, cb, gg = A(cA), A(cB), A(g)
    eps = arb(2)**(-M0)
    a, b1, e1, b2, e2, y, vA, vB = 1 + eps**2, A(bA), A(eA), A(bB), A(eB), arb(0), eps, eps
    N = None
    for k in range(3000):
        lam = max((b1 + (m - 1) * e1).lower(), (b2 + (m - 1) * e2).lower())
        if lam >= A(K):
            N = k
            break
        a, b1, e1, b2, e2, y, vA, vB = beat2(m, ca, cb, gg, pA, pB, [a, b1, e1, b2, e2, y, vA, vB])
    r = a / (A(cmin)**2 * lam) if N is not None else arb(1)
    check('two clouds, 81 slots, a = 1 + 2^-%d > G(R) = 1: the lead is lost (Theorem 4)' % (2 * M0), p * (2 + K) <= F(1, 2) and p <= cmin / 2 and N is not None and r <= arb(1) / 2,
          'lambda_max(R) >= K at beat %s, then a/G(R) <= %s' % (N, r.str(6, radius=False)))
    # pairs: c = (1+u^2)/2, gamma^2 = (1+c)/2 (PSD limit): multiplier^2 > 4 iff (3+u^2)(2+u+u^2)^2 > 16 (1+u^2)^2
    f = lambda u: (3 + u * u) * (2 + u + u * u)**2 - 16 * (1 + u * u)**2
    lo, hi = F(70, 100), F(71, 100)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    grid = all(f(F(k, 1000)) > 0 for k in range(709, 1000)) and all(f(F(k, 1000)) < 0 for k in range(1, 707))
    check('pairs: the multiplier can exceed 2 for inner retention c in (%.6f, 1)' % float((1 + lo * lo) / 2), f(lo) <= 0 < f(hi) and grid)


def sqrt_down(x, bits=60):
    """a rational number just below sqrt(x), x > 0 rational"""
    k, y = 0, F(x)
    while y < F(4)**bits:
        y *= 4
        k += 1
    return F(math.isqrt(y.numerator // y.denominator), 2**k)


BIG = [  # Lambda, j (c = 4^-j), kappa (C_1B = kappa c); m = 16/c^2, C_12 = 7/25, C_2B = (24/25) sqrt c
    (F(3, 2), 8, F(3, 5)), (F(2), 11, F(3, 5)), (F(3), 15, F(3, 5)), (F(10), 27, F(1)), (F(100), 50, F(6, 5)), (F(1000), 73, F(3, 2))]


def phase_M():
    say('Phase M: no constant factor repairs the criterion -- a = Lambda G(R) still loses, with enough slots')
    p, g0 = F(7, 25), F(24, 25)
    for Lam, j, kap in BIG:
        c = F(1, 4**j)
        m = 16 * 4**(2 * j)
        g, q = g0 / 2**j, kap * c
        cm, ct2 = c + (1 - c) / m, c * c + (1 - c * c) / m
        psd = is_psd(mat([[F(1), p, q], [p, F(1), g], [q, g, cm]])) and 0 < min(p, q, g, c) and max(p, q, g, c) < 1
        b = 1 / (m * ct2)                              # R = 1 (+) R_B, R_B = lam u u^T, all entries b; N_0(R_B) = 1, so G(R) = 1
        n0 = (c * c * m + 1 - c * c) * b
        v2, vB = sqrt_down(Lam * F(3, 5)), sqrt_down(Lam * F(2, 5) * b)
        psdR = v2 * v2 + vB * vB / b <= Lam
        ctx.prec = 600
        st = [A(z) for z in (Lam, F(1), b, b, v2, vB, F(0))]
        cc, gg, pp, qq = [A(z) for z in (c, g, p, q)]
        res = None
        for k in range(60):
            T = st[0] + st[1] + m * st[2]
            if 2 * st[1] > T or 2 * st[0] > T:
                res = (k, bool(2 * st[1] > T), (st[0] / T))
                break
            s = arb((1 / T).mid())
            st = [z * s for z in beat(m, cc, gg, pp, qq, st)]
        check('a = %s G(R), %.3g slots, c = 4^-%d: slot 2 passes 1/2' % (Lam, m + 2, j), psd and n0 == 1 and b <= 1 and psdR and res is not None and res[1],
              '' if res is None else 'beat %d, slot 1 has weight %s' % (res[0], res[2].str(5, radius=False)))
    # Theorem 8(b): c = 4/sqrt(n-1) <= K0 = 1.7e-5, Lambda = (K0/c)^(1/13), C_1k = c sqrt(Lambda), v_2^2 = c~^2 |v_B|^2 = Lambda/2.
    # every bound of the proof along the first four beats, then the closing conditions, for Lambda in [1, borderline]
    ctx.prec = 900
    K0 = arb(17) / 10**6
    rnd, good, close, cnt, nb = random.Random(20), True, True, 0, 0
    slack = 1 + arb(2)**(-300)
    ua = [1, F(154, 100), F(301, 100), F(987, 100), 100]              # a_k <= ua Lambda^(2^k)
    ual, xal = [1, F(104, 100), F(121, 100), F(177, 100)], [0, 1, 3, 7]   # alpha_k <= ual Lambda^xal
    uw = [F(1, 2), F(51, 100), F(52, 100), F(53, 100)]                # c~^2 |v_B|^2 <= uw Lambda^(k+1)
    uL = [1, F(10001, 10000), F(10003, 10000), F(10008, 10000), F(101, 100)]
    lo_y, up_y = [0, F(1358, 10000), F(115, 1000), F(869, 10000)], [0, F(14, 100), F(136, 1000), F(132, 1000)]
    psdc = True
    for t in range(400):
        j = rnd.choice([8, 9, 10, 12, 15, 20, 30, 45, 70, 100, 140])
        c = F(1, 4**j)
        m = 16 * 16**j
        ct2 = A(c * c + (1 - c * c) / m)
        cc, gg, pp = A(c), A(g0 / 2**j), A(p)
        lmax = (K0 / cc)**(arb(1) / 13)
        x = arb(1) if t % 3 == 0 else arb(rnd.choice([rnd.random(), 1 - 10.0**-rnd.randint(2, 9)]))
        L0 = arb((1 + (lmax - 1) * x).mid()) * (1 - arb(2)**(-120)) if t % 7 else arb(1)
        nb += int(t % 3 == 0 and t % 7 != 0)
        qq = cc * L0.sqrt()
        cmm = A(c + (1 - c) / m)
        dt = (1 * (cmm - gg * gg) - pp * (pp * cmm - gg * qq) + qq * (pp * gg - qq))
        psdc &= bool(dt > 0) and bool(cmm - gg * gg > 0) and bool(qq < 1)
        b0 = 1 / (m * ct2)
        st = [L0, arb(1), b0, b0, (L0 / 2).sqrt(), (L0 * b0 / 2).sqrt(), arb(0)]
        rm = arb(m).sqrt()
        for k in range(5):
            a, al, bb, ee, v2, vB, y = st
            L, Y, om2 = ct2 * m * bb, rm * y, ct2 * m * vB * vB
            good &= bool(a <= A(ua[k]) * L0**(2**k) * slack) and bool(L <= A(uL[k]) * slack)
            if k < 4:
                good &= bool(al <= A(ual[k]) * L0**xal[k] * slack) and bool(om2 <= A(uw[k]) * L0**(k + 1) * slack)
            if 1 <= k <= 3:
                z = Y * cc.sqrt()**(k - 1) / L0**(arb(3) / 2)
                good &= bool(z >= A(lo_y[k])) and bool(z <= A(up_y[k]) * slack)
            if k == 4:
                good &= bool(al * cc >= arb(69) / 10000 * L0**3)
                close &= bool(a / al <= arb(1) / 4) and bool(L0 * L / al <= arb(1) / 4)
            st = beat(m, cc, gg, pp, qq, st)
        cnt += 1
    check('Theorem 8(b): the 3x3 test for C >= 0 on %d cases (c = 4^-8 .. 4^-140, Lambda from 1 to (1.7e-5/c)^(1/13))' % cnt, psdc)
    check('Theorem 8(b): all bounds on a, alpha, L, |v_B|, |y| in the first four beats, %d orbits' % cnt, good)
    check('Theorem 8(b): after four beats a/alpha <= 1/4 and Lambda L/alpha <= 1/4 (%d of them at the borderline Lambda)' % nb, close and nb > 60)
    ok = F(1, 4) + p * p + F(1, 4) < F(3, 5) and F(1, 16) + F(1, 1000) <= F(1, 4) and 100 * F(17, 10**6) / F(69, 10000) <= F(1, 4)
    check('Theorem 8(b): the arithmetic of the closing step', ok)
    ok = True                                          # C_R >= kappa J on slot 2 + cloud: (1-kappa)(c-kappa) >= (g-kappa)^2 is enough
    for j in (8, 9, 10, 12, 15, 20, 30, 45, 70, 100, 140):
        c = F(1, 4**j)
        k, g = F(78, 1000) * c, g0 / 2**j
        ok &= (1 - k) * (c - k) >= (g - k)**2 and k <= g
    ok &= bool((A(F(17, 10**6) * F(78, 1000)))**(arb(1) / 13) > A(F(35, 100)))
    check('Theorem 8(b): in this family C_R >= kappa J with kappa = 0.078 c, so Lambda >= 0.35 kappa^(-1/13)', ok)


def phase_N():
    ctx.prec = 500
    say('Phase N: classes with several slots -- psi^T rho psi > N(R_psi) sends the orbit into the class; multipliers <= 2 on exact frames')
    rnd = random.Random(19)
    win = {'G': 0, 'rung': 0}
    tot = {'G': 0, 'rung': 0}
    while min(tot.values()) < 120:
        kind = 'G' if tot['G'] < 120 else 'rung'
        n = rnd.randint(3, 6)
        k = rnd.randint(2, n - 1)                      # class K = slots 0..k-1, psi = e_0 (any psi in K can be rotated to e_0)
        lab = [0] * k + [rnd.randint(1, 2) for _ in range(n - k)]
        nc = max(lab) + 1
        if kind == 'G':                                # two-valued C: first step proved (Theorem 2)
            c = fmpq(rnd.randint(1, 19), 20)
            Cc = smul(c, partition([0] * nc)) + smul(1 - c, partition(list(range(nc))))
        else:
            Cc = rnd_C(rnd, nc)
            if any(Cc[i, j] == 1 for i in range(nc) for j in range(i)):
                continue
        C = fmpq_mat(n, n, [Cc[lab[i], lab[j]] for i in range(n) for j in range(n)])
        R = rnd_psd(rnd, n - 1, rank=n - 1)
        if R.det() == 0:
            continue
        CR = sub(C, list(range(1, n)))
        if kind == 'G':
            up = G_pair(CR, R)[1]
        else:
            a0, a1, s1, s2 = rungs(CR, R)
            up = min(arb(a0), arb(a1).sqrt(), s1[1], s2[1], key=lambda z: float(z)).upper()
        a = down(up, 20) * (1 + fmpq(1, rnd.choice([10**2, 10**5]))) + fmpq(1, 10**19)
        if not arb(a) > up:
            continue
        v = fmpq_mat(n - 1, 1, [fmpq(rnd.randint(-9, 9)) for _ in range(n - 1)])
        q0 = (v.transpose() * R.inv() * v)[0, 0]
        if q0 == 0:
            continue
        s = fq(F(math.floor(math.sqrt(float(a / q0)) * 0.97 * 10**6), 10**6))
        rho = fmpq_mat(n, n, [a if i == j == 0 else s * v[max(i, j) - 1, 0] if min(i, j) == 0 else R[i - 1, j - 1] for i in range(n) for j in range(n)])
        if not is_psd(rho):
            continue
        tot[kind] += 1
        X, CB = bmat(rho), bmat(C)
        for _k in range(4000):                         # class block has an eigenvalue > 1/2 (Rayleigh quotient of a rounded power iterate)
            T = sum((X[i][i] for i in range(n)), arb(0))
            z = [1.0 + .1 * i for i in range(k)]
            Xf = [[float(X[i][j] / T) for j in range(k)] for i in range(k)]
            for _ in range(60):
                z = [sum(Xf[i][j] * z[j] for j in range(k)) for i in range(k)]
                nz = math.sqrt(sum(x * x for x in z)) or 1.0
                z = [x / nz for x in z]
            zz = [arb(x) for x in z]
            num = sum((zz[i] * X[i][j] * zz[j] for i in range(k) for j in range(k)), arb(0))
            if 2 * num > T * sum((x * x for x in zz), arb(0)):
                win[kind] += 1
                break
            if any(2 * X[j][j] > T for j in range(k, n)):
                break
            X = bstep(CB, bscale(X, T))
    check('two-valued C, a = (1 + 10^-2 or 10^-5) G(R_psi): the class block gets an eigenvalue > 1/2 in %d of %d' % (win['G'], tot['G']), win['G'] == tot['G'])
    check('arbitrary C, a > min(N_0, N_1, S_1, S_2)(R_psi): same in %d of %d' % (win['rung'], tot['rung']), win['rung'] == tot['rung'])
    ok, cnt = True, 0
    for C, X, name in closed_frames(rnd):
        n = C.nrows()
        if any(C[i, j] == 0 for i in range(n) for j in range(n)):
            continue
        if not is_psd(fmpq_mat(n, n, [1 / C[i, 0] + 1 / C[j, 0] - 1 - 1 / C[i, j] for i in range(n) for j in range(n)])):
            continue
        S = had(C, X)
        idx = [(i, j) for i in range(n) for j in range(i, n)]
        M = fmpq_mat(len(idx), len(idx))               # quadratic form 2<Z,Z>_C - 2 Tr(S (C o Z)^2) on symmetric Z
        def bas(p):
            Z = fmpq_mat(n, n)
            Z[p[0], p[1]] = fmpq(1)
            Z[p[1], p[0]] = fmpq(1)
            return Z
        Zs = [bas(p) for p in idx]
        CZ = [had(C, Z) for Z in Zs]
        SZ = [S * W for W in CZ]
        for a in range(len(idx)):
            for b in range(a, len(idx)):
                val = 2 * dot(Zs[a], CZ[b]) - dot(SZ[a], CZ[b]) - dot(SZ[b], CZ[a])
                M[a, b] = val
                M[b, a] = val
        ok &= is_psd(M)
        cnt += 1
    check('all multipliers <= 2 (exact PSD test) on the %d exact closed frames whose 1/C is conditionally negative definite' % cnt, ok and cnt > 10)


def rung_ball(C, R, kind, k):
    """enclosure of N_k(R) = N_0(Q^k R)^(1/2^k) or S_k(R) = lambda_max(Q^k R)^(1/2^k), full matrices"""
    n = C.nrows()
    X, CB = bmat(R), bmat(C)
    lg, wt = arb(0), arb(1)
    for _ in range(k):
        t = arb(sum((X[i][i] for i in range(n)), arb(0)).mid())
        lg, wt = lg + wt * t.log(), wt / 2
        X = bstep(CB, bscale(X, t))
    if kind == 'N':
        vals = [sum((CB[j][l]**2 * X[l][l] for l in range(n)), arb(0)) for j in range(n)]
        lo, up = max(v.lower() for v in vals), max(v.upper() for v in vals)
    else:
        lo, up = lam_encl(X)
    return (lg + wt * arb(lo).log()).exp().lower(), (lg + wt * arb(up).log()).exp().upper()


def rung_cloud(m, c, g, al, b, e, y, kind, k):
    """the same for slot 2 + one cloud of m slots (state al, b, e, y), reduced model, ball numbers"""
    st = [arb(0), al, b, e, arb(0), arb(0), y]
    lg, wt = arb(0), arb(1)
    for _ in range(k):
        t = arb((st[1] + m * st[2]).mid())
        s = arb((1 / t).mid())
        lg, wt = lg - wt * s.log(), wt / 2
        st = beat(m, c, g, arb(0), arb(0), [z * s for z in st])
    al, b, e, y = st[1], st[2], st[3], st[6]
    if kind == 'N':
        v = [al + g * g * m * b, g * g * al + (1 + (m - 1) * c * c) * b]
    else:
        L = b + (m - 1) * e
        v = [(al + L) / 2 + ((al - L)**2 / 4 + m * y * y).sqrt(), b - e]
    lo, up = max(z.lower() for z in v), max(z.upper() for z in v)
    return (lg + wt * arb(lo).log()).exp().lower(), (lg + wt * arb(up).log()).exp().upper()


LADDER_FAIL = [  # kind, rung, m, c, g/sqrt(c), p, q/c, t, share f of the PSD budget, a
    ('S', 5, 10**22, F(5, 10**12), F(95, 100), F(31, 100), F(2), F(98, 100), F(9, 10), F(102, 100)),
    ('N', 4, 10**25, F(1, 10**12), F(94, 100), F(34, 100), F(5, 2), F(1, 4), F(85, 100), F(13, 10))]


def phase_O():
    ctx.prec = 500
    say('Phase O: how far the ladder works for every C -- N_2 and S_3 satisfy F(X + ww^T) <= F(X) + |w|^2, so N_3 and S_4 are valid; N_4 and S_5 are not')
    rnd = random.Random(23)
    names = ['C o E >= D_b E D_b for E = P^2, M^2 (D_b = diag of column b of C)',
             '|eta_b|^4 <= |w|^4 Tr(D_b^2 M^2), eta_b = D_b P D_b w',
             '|eta_b|^4 <= |w|^4 lambda_max(C o M^2)',
             'Tr(D_j^2 V^2) <= |w|^2 max_b |eta_b|^2 for every j, V = C o (PW+WP)/2, W = C o ww^T',
             'lambda_max(C o V^2) <= |w|^2 max_b |eta_b|^2',
             'the t-coefficient of Tr(K (C o Q(X + t ww^T))^2) is 4 <M, V>_K, for K = D_j^2 and K = C o psi psi^T']
    ok = dict.fromkeys(names, True)
    cnt = 0
    tight = 0.
    while cnt < 220:
        n = rnd.randint(2, 5)
        C, X = rnd_C(rnd, n), rnd_psd(rnd, n)
        if tr(X) == 0:
            continue
        cnt += 1
        P = had(C, X)
        P2 = P * P
        M = had(C, P2)
        M2 = M * M
        D = [diag([C[b, k] for k in range(n)]) for b in range(n)]
        if rnd.random() < .5:                          # w close to the worst direction: top eigenvector of D_b P D_b (float, rounded)
            b0 = rnd.randrange(n)
            z = [1.0] * n
            B = D[b0] * P * D[b0]
            for _ in range(60):
                z = [sum(float(B[i, j]) * z[j] for j in range(n)) for i in range(n)]
                s = max(abs(u) for u in z) or 1.0
                z = [u / s for u in z]
            w = [fmpq(round(u * 1000), 1000) for u in z]
        else:
            w = rand_w(rnd, n)
        W2 = sum((u * u for u in w), fmpq(0))
        if W2 == 0:
            continue
        wv = fmpq_mat(n, 1, w)
        eta = [D[b] * P * D[b] * wv for b in range(n)]
        e2 = [(z.transpose() * z)[0, 0] for z in eta]
        mx = max(e2)
        for b in range(n):
            ok[names[0]] &= is_psd(had(C, P2) - D[b] * P2 * D[b]) and is_psd(had(C, M2) - D[b] * M2 * D[b])
            Fb = tr(D[b] * D[b] * M2)
            ok[names[1]] &= e2[b]**2 <= W2**2 * Fb
            if Fb > 0:
                tight = max(tight, float(e2[b]**2 / (W2**2 * Fb)))
        CM2 = had(C, M2)
        ok[names[2]] &= not is_pd(smul(mx**2 / W2**2, diag([fmpq(1)] * n)) - CM2)
        W = had(C, outer(w))
        V = smul(fmpq(1, 2), had(C, P * W + W * P))
        ok[names[3]] &= all(tr(D[j] * D[j] * V * V) <= W2 * mx for j in range(n))
        ok[names[4]] &= is_psd(smul(W2 * mx, diag([fmpq(1)] * n)) - had(C, V * V))
        psi = [fmpq(rnd.randint(-5, 5)) for _ in range(n)]
        for K in (D[rnd.randrange(n)]**2, had(C, outer(psi))):
            f = []
            for t in range(5):                         # a polynomial of degree 4 in t: its t-coefficient from 5 values
                Y = had(C, Qx(C, X + smul(fmpq(t), outer(w))))
                f.append(tr(K * Y * Y))
            co = (-25 * f[0] + 48 * f[1] - 36 * f[2] + 16 * f[3] - 3 * f[4]) / 12
            ok[names[5]] &= co == 2 * tr(K * (M * V + V * M))
    for nm in names:
        check('%s, %d random rational cases' % (nm, cnt), ok[nm], ('largest ratio %.4f' % tight) if nm == names[1] else '')
    # the two inequalities themselves
    good = bad = 0
    for _ in range(250):
        n = rnd.randint(2, 5)
        C, X, w = rnd_C(rnd, n), rnd_psd(rnd, n), rand_w(rnd, n)
        W2 = arb(sum((u * u for u in w), fmpq(0)))
        for kind, k in (('N', 2), ('S', 3)):
            l0, u0 = rung_ball(C, X, kind, k)
            l1, u1 = rung_ball(C, X + outer(w), kind, k)
            good += int(bool(u1 <= u0 + W2 + arb(2)**(-40)))
            bad += int(bool(l1 > u0 + W2))
    check('N_2(X + ww^T) <= N_2(X) + |w|^2 and the same for S_3: 250 random (C, X, w) each', good == 500 and bad == 0)
    good = bad = 0
    far = {'N': 0, 'S': 0}
    for _ in range(3000):                              # slot 2 + a cloud with inner retention down to 10^-20, up to 10^40 slots
        c = arb(10)**(-arb(20 * rnd.random()))
        m = 10**rnd.randint(1, 40)
        cm = c + (1 - c) / m
        g = cm.sqrt() * arb(rnd.choice([1 - 10.0**-rnd.randint(1, 6), rnd.random()]))
        al = arb(10)**arb(rnd.uniform(-12, 12))
        b = 1 / (m * (c * c + (1 - c * c) / m))
        e = b * arb(rnd.choice([1, 1, rnd.random()]))
        y = (al * (b + (m - 1) * e) / m).sqrt() * arb(rnd.choice([0, rnd.random(), 10.0**-rnd.randint(1, 20)]))
        s = arb(10)**arb(rnd.uniform(-8, 8))            # |w|^2 = s, split between slot 2 and the cloud
        f = arb(rnd.choice([.5, rnd.random()]))
        w2, wB = (s * f).sqrt(), (s * (1 - f) / m).sqrt()
        for kind, k in (('N', 2), ('S', 3)):
            l0, u0 = rung_cloud(m, c, g, al, b, e, y, kind, k)
            l1, u1 = rung_cloud(m, c, g, al + w2 * w2, b + wB * wB, e + wB * wB, y + w2 * wB, kind, k)
            good += int(bool(u1 <= (u0 + s) * (1 + arb(2)**(-60))))
            bad += int(bool(l1 > u0 + s))
        for kind, k in (('N', 3), ('S', 4)):           # the next rung: the same inequality is false for tiny c
            l0, u0 = rung_cloud(m, c, g, al, b, e, y, kind, k)
            l1, u1 = rung_cloud(m, c, g, al + w2 * w2, b + wB * wB, e + wB * wB, y + w2 * wB, kind, k)
            far[kind] += int(bool(l1 > u0 + s))
    check('the same two inequalities for slot 2 + a cloud of up to 10^40 slots: 3000 states each', good == 6000 and bad == 0)
    check('control: for N_3 and S_4 the inequality is violated on some of these states', far['N'] > 0 and far['S'] > 0, '%d and %d of 3000' % (far['N'], far['S']))
    # the criterion with N_3 and S_4 for arbitrary C
    win = tot = 0
    while tot < 150:
        n = rnd.randint(3, 6)
        C = rnd_C(rnd, n)
        if any(C[0, k] == 1 for k in range(1, n)):
            continue
        R = rnd_psd(rnd, n - 1, rank=n - 1)
        if R.det() == 0:
            continue
        CR = sub(C, list(range(1, n)))
        ups = [rung_ball(CR, R, 'N', 3)[1], rung_ball(CR, R, 'S', 4)[1]]
        a = down(min(ups, key=lambda z: float(z)), 20) + fmpq(1, 10**6)
        v = fmpq_mat(n - 1, 1, [fmpq(rnd.randint(-9, 9)) for _ in range(n - 1)])
        q0 = (v.transpose() * R.inv() * v)[0, 0]
        if q0 == 0:
            continue
        s = fq(F(math.floor(math.sqrt(float(a / q0)) * 0.97 * 10**6), 10**6))
        rho = fmpq_mat(n, n, [a if i == j == 0 else s * v[max(i, j) - 1, 0] if min(i, j) == 0 else R[i - 1, j - 1] for i in range(n) for j in range(n)])
        if not is_psd(rho):
            continue
        tot += 1
        res = orbit_winner(C, rho)
        win += int(res is not None and res[1] == 0)
    check('a = min(N_3, S_4)(R) + 10^-6 for arbitrary random C: slot i wins %d of %d' % (win, tot), win == tot)
    # C_R >= kappa J gives G(R) >= kappa lambda_max(C_R o R)
    okk, nk = True, 0
    while nk < 150:
        n = rnd.randint(2, 5)
        C, R = rnd_C(rnd, n), rnd_psd(rnd, n)
        if C.det() == 0 or tr(R) == 0:
            continue
        kap = 1 / sum((x for x in C.inv().entries()), fmpq(0))
        okk &= is_psd(C - fmpq_mat(n, n, [kap] * (n * n))) and bool(G_pair(C, R)[1] + arb(2)**(-40) >= arb(kap) * lam_encl(bmat(had(C, R)))[0])
        nk += 1
    check('C_R >= kappa J, kappa = 1/(1^T C_R^-1 1), and G(R) >= kappa lambda_max(C_R o R): %d random cases' % nk, okk)
    # N_4 and S_5 fail
    ctx.prec = 700
    for kind, k, m, c, th, p, qc, t, f, a in LADDER_FAIL:
        g, q = sqrt_down(th * th * c), qc * c
        cm, ct2 = c + (1 - c) / m, c * c + (1 - c * c) / m
        psd = is_psd(mat([[F(1), p, q], [p, F(1), g], [q, g, cm]])) and 0 < min(p, q, g, c) and max(p, q, g, c) < 1
        b = t / (m * ct2)                              # R = 1 (+) b J, N_0 of the cloud is t < 1, so G(R) = 1
        v2, vB = sqrt_down(a * f), sqrt_down(a * (1 - f) * b)
        psdR = v2 * v2 + vB * vB / b <= a and b <= 1 and t < 1
        lo, up = rung_cloud(m, A(c), A(g), arb(1), A(b), A(b), arb(0), kind, k)
        st = [A(z) for z in (a, F(1), b, b, v2, vB, F(0))]
        cc, gg, pp, qq = [A(z) for z in (c, g, p, q)]
        res = None
        for i in range(80):
            T = st[0] + st[1] + m * st[2]
            if 2 * st[1] > T or 2 * st[0] > T:
                res = (i, bool(2 * st[1] > T), st[0] / T)
                break
            s = arb((1 / T).mid())
            st = [z * s for z in beat(m, cc, gg, pp, qq, st)]
        check('%s_%d fails: 10^%d + 2 slots, a = %s > %s_%d(R) (G(R) = 1), yet slot 2 passes 1/2' % (kind, k, round(math.log10(m)), a, kind, k),
              psd and psdR and up < A(a) and res is not None and res[1],
              '%s_%d(R) <= %s, beat %s, slot 1 has weight %s' % (kind, k, up.str(7, radius=False), res and res[0], res and res[2].str(5, radius=False)))


def rnd_H(rnd, n, r):
    """n rational unit vectors with entries >= 0 in dimension r (stereographic projection); C = H H^T"""
    if r == 1:
        return fmpq_mat(n, 1, [fmpq(1)] * n)
    rows = []
    while len(rows) < n:
        t = [fmpq(rnd.randint(0, 9), 9) * rnd.choice([0, 1, 1]) for _ in range(r - 1)]
        s = sum((z * z for z in t), fmpq(0))
        if s > 1:
            continue
        x = [2 * z / (1 + s) for z in t] + [(1 - s) / (1 + s)]
        rnd.shuffle(x)
        rows.append(x)
    return fmpq_mat(n, r, [z for x in rows for z in x])


def rnd_unit(rnd, r):
    """rational unit column vector in dimension r, any signs"""
    t = [fmpq(rnd.randint(-9, 9), rnd.randint(1, 9)) for _ in range(r - 1)]
    s = sum((z * z for z in t), fmpq(0))
    x = [2 * z / (1 + s) for z in t] + [(1 - s) / (1 + s)]
    rnd.shuffle(x)
    return fmpq_mat(r, 1, x)


def up_q(x, k=40):
    """a rational number >= the nonnegative ball x"""
    return down(x.upper(), k) + fmpq(1, 10**k)


def top_vec(M, it=80):
    """float approximation of the top eigenvector of a PSD rational matrix, rounded to rationals"""
    n = M.nrows()
    B = [[float(M[i, j]) for j in range(n)] for i in range(n)]
    s = max(max(abs(z) for z in r) for r in B) or 1.0
    z = [1.0 + .01 * i for i in range(n)]
    for _ in range(it):
        z = [sum(B[i][j] / s * z[j] for j in range(n)) for i in range(n)]
        q = max(abs(u) for u in z) or 1.0
        z = [u / q for u in z]
    return [fmpq(round(u * 10**4), 10**4) for u in z]


def lam_diag(y, M):
    """rational s, certified by an exact PSD test, with |D_sqrt(y) M D_sqrt(y)| <= s <= (1 + 1e-12) |...|; y > 0, M PSD"""
    n = len(y)
    hi = float(sum((y[k] * M[k, k] for k in range(n)), fmpq(0))) * 1.001 + 1e-300
    lo = hi / (1.01 * n)
    while hi / lo > 1 + 1e-12:
        mid = math.sqrt(lo * hi)
        if is_psd(diag([fq(F(mid)) / z for z in y]) - M):
            hi = mid
        else:
            lo = mid
    return fq(F(hi))


def bound82(N, a, W):
    """right-hand side of (8.2), units G(R) = 1: N(1 + 4 sqrt(dW)) + 6dW + 4 d^2 sqrt(dW) + d^4, d = min(a, W)"""
    d = a if bool(a <= W) else W
    q = (d * W).sqrt()
    return N * (1 + 4 * q) + 6 * d * W + 4 * d * d * q + d**4


def phase_P():
    ctx.prec = 400
    say('Phase P: lower bounds for G (Lemma 5) and Theorem 8(a) -- rho_ii >= n^(1/26) G(R) is enough for every C')
    rnd = random.Random(29)
    names = ['(a) C o P^2 >= D_h P^2 D_h and |D_h P D_h| <= G(X), h h^T <= C',
             '(b) |D_sqrt(y) P D_sqrt(y)| <= G(X), y = diag(H D H^T), D >= 0, Tr D = 1',
             'step of (c): |(H Xi H^T) o P|^2 <= |D_sqrt(y) (C o P^2) D_sqrt(y)|, y = diag(H Xi^2 H^T)',
             '(c) |C o (P (C o uu^T) P)| <= |u|^2 G(X)^2',
             '(d) |C o (P (C o uu^T))|_F <= |u|^2 G(X)',
             '(e) |C o ww^T| <= rho_ii G(R), w = C_i o v']
    ok, tight, num = dict.fromkeys(names, True), dict.fromkeys(names, 0.), dict.fromkeys(names, 0)
    one = lambda n: diag([fmpq(1)] * n)
    fl = lambda M: float(lam_encl(bmat(M), 30)[1]) if tr(M) > 0 else 0.

    def rec(k, cond, ratio):
        ok[names[k]] &= bool(cond)
        tight[names[k]] = max(tight[names[k]], ratio)
        num[names[k]] += 1

    for cnt in range(300):
        n, r = rnd.randint(2, 5), rnd.randint(1, 4)
        H = rnd_H(rnd, n, r)
        Ht = H.transpose()
        C = H * Ht
        X = rnd_psd(rnd, n)
        P = had(C, X)
        P2 = P * P
        M = had(C, P2)                                 # = C o Q(X)
        up = up_q(G_pair(C, X)[1])
        G = float(up)
        xi = rnd_unit(rnd, r)
        if cnt % 2:                                    # aim: xi in the direction of H^T z, z the top eigenvector of P
            nu = Ht * fmpq_mat(n, 1, top_vec(P))
            q = (nu.transpose() * nu)[0, 0]
            hh = smul(1 / q, H * nu * nu.transpose() * Ht) if q > 0 else H * xi * xi.transpose() * Ht
        else:
            hh = H * xi * xi.transpose() * Ht          # = h h^T, h = H xi
        rec(0, is_psd(C - hh) and is_psd(M - had(hh, P2)) and is_psd(smul(up, one(n)) - had(hh, P)), fl(had(hh, P)) / G)
        ws = [fmpq(rnd.randint(1, 9)) for _ in range(rnd.randint(1, r + 1))]
        D = fmpq_mat(r, r)
        for z in ws:
            x = rnd_unit(rnd, r)
            D += smul(z / sum(ws, fmpq(0)), x * x.transpose())
        y = [(H * D * Ht)[k, k] for k in range(n)]
        if min(y) > 0:
            rec(1, tr(D) == 1 and is_psd(diag([up / z for z in y]) - P), float(lam_diag(y, P)) / G)
        Xi = rnd_psd(rnd, r)
        y = [(H * Xi * Xi * Ht)[k, k] for k in range(n)]
        if min(y) > 0 and tr(M) > 0:
            YP = had(H * Xi * Ht, P)
            tau = lam_diag(y, M)
            root = fq(F(math.sqrt(float(tau)) * (1 + 1e-14)))
            rec(2, root * root >= tau and is_psd(smul(root, one(n)) - YP), fl(YP) / float(root))
        u = [fmpq(rnd.randint(-9, 9)) for _ in range(n)]
        if cnt % 3:                                    # aim: alternating maximisation of the quadratic form in (c)
            for _ in range(6):
                u = top_vec(had(C, P * had(C, outer(u)) * P), 30)
        U2 = sum((z * z for z in u), fmpq(0))
        if U2 > 0:
            Au = had(C, outer(u))
            Z = had(C, P * Au * P)
            rec(3, is_psd(smul(U2 * up * up, one(n)) - Z), fl(Z) / float(U2) / G**2)
            Z = had(C, P * Au)
            f2 = sum((z * z for z in Z.entries()), fmpq(0))
            rec(4, f2 <= U2 * U2 * up * up, math.sqrt(float(f2)) / float(U2) / G)
        rho = rnd_psd(rnd, n)
        idx = list(range(1, n))
        R, CR = sub(rho, idx), sub(C, idx)
        if n >= 3 and tr(R) > 0:
            gu = up_q(G_pair(CR, R)[1])
            Z = had(CR, outer([C[0, k] * rho[0, k] for k in idx]))
            rec(5, is_psd(smul(rho[0, 0] * gu, one(n - 1)) - Z), fl(Z) / float(rho[0, 0] * gu) if rho[0, 0] > 0 else 0.)
    for nm in names:
        check('%s: %d rational cases, exact PSD tests' % (nm, num[nm]), ok[nm] and num[nm] >= 200, 'largest ratio %.6f' % tight[nm])

    t = [fmpq(449, 1000), fmpq(687, 1000), fmpq(229, 1000), fmpq(37, 50), fmpq(161, 250), fmpq(297, 500)]
    rows = []
    for i in range(3):
        a, b = t[2 * i], t[2 * i + 1]
        rows += [2 * a / (1 + a * a + b * b), 2 * b / (1 + a * a + b * b), (1 - a * a - b * b) / (1 + a * a + b * b)]
    H = fmpq_mat(3, 3, rows)
    L = fmpq_mat(3, 3, [fmpq(z, 1000) for z in (-1005, -360, -993, -731, -1392, 816, 395, 896, -680)])
    C, u = H * H.transpose(), [fmpq(689, 500), fmpq(-3, 20), fmpq(259, 1000)]
    P, Au = had(C, L * L.transpose()), had(C, outer(u))
    P1 = had(C, P * P)
    k0, k1, u2 = tr(Au * P * Au * P), tr(Au * P1 * Au * P1), sum((z * z for z in u), fmpq(0))
    check('control: (c) cannot be proved beat by beat with a fixed u -- Tr(APAP)^2 <= |u|^4 Tr(AP\'AP\') is false for an exact example with 3 slots',
          is_psd(C) and min(C.entries()) >= 0 and k0 * k0 > u2 * u2 * k1, 'ratio %.7f' % float(k0 * k0 / (u2 * u2 * k1)))
    # (8.2): S_4(R_1)^4 after one beat, in units G(R) = 1; small states, then slot 2 + a cloud
    cert = viol = tot = win = 0
    worst = 0.
    while tot < 300:
        n = rnd.randint(3, 6)
        C, rho = rnd_C(rnd, n), rnd_psd(rnd, n)
        idx = list(range(1, n))
        CR, R = sub(C, idx), sub(rho, idx)
        if min(R[k, k] for k in range(n - 1)) <= 0 or rho[0, 0] <= 0:
            continue
        rho[0, 0] = rho[0, 0] * rnd.choice([1, 1, 2, 5])
        tot += 1
        w = [C[0, k] * rho[0, k] for k in idx]
        lo, up = G_pair(CR, R)
        s = rung_ball(CR, Qx(CR, R) + outer(w), 'S', 4)
        rhs = bound82(arb(n - 1).sqrt().sqrt(), arb(rho[0, 0]) / up, arb(sum((z * z for z in w), fmpq(0))) / (up * up))
        val = (s[1] / (lo * lo))**4
        cert += int(bool(val <= rhs * (1 + arb(2)**(-60))))
        viol += int(bool((s[0] / (up * up))**4 > rhs * (1 + arb(2)**(-60))))
        worst = max(worst, float(val / rhs))
    check('(8.2): S_4(R_1)^4 <= N(1+4 sqrt(dW)) + 6dW + 4d^2 sqrt(dW) + d^4, N = n^(1/4): %d of %d random states certified' % (cert, tot),
          viol == 0 and cert == tot, 'largest ratio %.4f' % worst)
    tot = 0
    while tot < 200:                                   # arbitrary random C, a = n^(1/26) G(R), n = 2..5 other slots
        n = rnd.randint(3, 6)
        C = rnd_C(rnd, n)
        if any(C[0, k] == 1 for k in range(1, n)):
            continue
        R = rnd_psd(rnd, n - 1, rank=n - 1)
        if R.det() == 0:
            continue
        a = up_q(G_pair(sub(C, list(range(1, n))), R)[1] * arb(n - 1)**(arb(1) / 26), 30)
        v = fmpq_mat(n - 1, 1, [fmpq(rnd.randint(-9, 9)) for _ in range(n - 1)])
        q0 = (v.transpose() * R.inv() * v)[0, 0]
        if q0 == 0:
            continue
        s = fq(F(math.floor(math.sqrt(float(a / q0)) * 0.999 * 10**6), 10**6))
        rho = fmpq_mat(n, n, [a if i == j == 0 else s * v[max(i, j) - 1, 0] if min(i, j) == 0 else R[i - 1, j - 1] for i in range(n) for j in range(n)])
        if not is_psd(rho):
            continue
        tot += 1
        res = orbit_winner(C, rho)
        win += int(res is not None and res[1] == 0)
    check('arbitrary random C, 3 to 6 slots, a = n^(1/26) G(R): slot i wins %d of %d' % (win, tot), win == tot)
    ctx.prec = 900
    cert = tot = win = small = lost = 0
    worst = top = 0.
    while tot < 1500:                                  # inner retention c down to 10^-60, up to 10^130 slots
        near = tot % 2                                 # every second state is close to the losing family of Theorem 8(b)
        c = arb(10)**(-arb(rnd.uniform(6 if near else 1, 60)))
        m = int((rnd.uniform(1, 40) / c**2).floor().mid().unique_fmpz()) if near else 10**rnd.randint(1, 130)
        n = m + 1                                      # R = 1 (+) b J on the cloud, N_0 of the cloud is <= 1, so G(R) = 1
        root = arb(n)**(arb(1) / 26)
        full = rnd.random() < .5
        a = root if full else 1 + (root - 1) * arb(rnd.uniform(.05, .9))
        cm, ct2 = c + (1 - c) / m, c * c + (1 - c * c) / m
        g = arb(rnd.uniform(.9, .98) if near else rnd.choice([.96, 1 - 10.0**-rnd.randint(1, 6), rnd.random()])) * cm.sqrt()
        p = arb(rnd.uniform(.15, .4) if near else rnd.random())
        q = c * a.sqrt() * arb(rnd.uniform(.5, 3)) if near else c * arb(10)**arb(rnd.uniform(-1, 4)) if rnd.random() < .5 else g * p * arb(rnd.random())
        if not ((1 - p * p) * (cm - q * q) >= (g - p * q)**2 and q < 1):
            continue
        b = arb(1 if near else rnd.choice([1, rnd.random(), 10.0**-rnd.randint(1, 5)])) / (m * ct2)
        f = arb(rnd.choice([.5, .9, rnd.random()]))
        v2, vB = (a * f).sqrt(), (a * (1 - f) * b).sqrt()   # coherences on the PSD border
        tot += 1
        st = [a, arb(1), b, b, v2, vB, arb(0)]
        s1 = beat(m, c, g, p, q, st)
        s = rung_cloud(m, c, g, s1[1], s1[2], s1[3], s1[6], 'S', 4)
        rhs = bound82(arb(n).sqrt().sqrt(), a, p * p * v2 * v2 + m * q * q * vB * vB)
        cert += int(bool(s[1]**4 <= rhs * (1 + arb(2)**(-60))))
        worst = max(worst, float(s[1]**4 / rhs))
        res = None
        for k in range(300):
            T = st[0] + st[1] + m * st[2]
            if 2 * st[0] > T or 2 * st[1] > T:
                res = 1 if 2 * st[0] > T else 2
                break
            z0 = arb((1 / T).mid())
            st = [z * z0 for z in beat(m, c, g, p, q, st)]
        if full:
            small += 1
            win += int(res == 1)
        elif res == 2:
            lost += 1
            top = max(top, float(a / root))
    check('(8.2) for slot 2 + a cloud of up to 10^130 slots: %d of %d states certified' % (cert, tot), cert == tot, 'largest ratio %.4f' % worst)
    check('the same clouds with a = n^(1/26) G(R), coherences on the PSD border: slot 1 wins %d of %d' % (win, small), win == small,
          'below that multiple slot 2 won %d times, up to a = %.3f n^(1/26) G(R)' % (lost, top))
    good = True
    for j, th, p, x, f in ((10, 920, 370, F(7, 8), 890), (20, 870, 480, F(168, 100), 950), (40, 860, 490, F(41, 10), 991), (60, 860, 500, F(99, 10), 998)):
        c, m = arb(10)**(-j), 23 * 10**(2 * j)         # explicit members of the family that lose with a = 0.55 n^(1/26) G(R)
        a = A(F(55, 100)) * arb(m + 1)**(arb(1) / 26)
        cm, ct2 = c + (1 - c) / m, c * c + (1 - c * c) / m
        g, p, q, f = A(F(th, 1000)) * cm.sqrt(), A(F(p, 1000)), A(x) * c * a.sqrt(), A(F(f, 1000))
        b = 1 / (m * ct2)
        good &= bool((1 - p * p) * (cm - q * q) > (g - p * q)**2) and bool(q < 1) and bool(a > 1)
        st = [a, arb(1), b, b, (a * f).sqrt(), (a * (1 - f) * b).sqrt(), arb(0)]
        res = None
        for k in range(60):
            T = st[0] + st[1] + m * st[2]
            if 2 * st[0] > T or 2 * st[1] > T:
                res = 1 if 2 * st[0] > T else 2
                break
            z0 = arb((1 / T).mid())
            st = [z * z0 for z in beat(m, c, g, p, q, st)]
        good &= res == 2
    check('a = 0.55 n^(1/26) G(R) still loses for n = 23 c^-2 + 1, c = 10^-10, 10^-20, 10^-40, 10^-60', good)
    # (8.3): the inequality that closes the proof, in s = sqrt(a) > 1 and t = W/a
    good = True
    for _ in range(20000):
        s = 1 + arb(10)**arb(rnd.uniform(-9, 9 if rnd.random() < .5 else 0))
        t = arb(10)**arb(rnd.uniform(-20, 20) if rnd.random() < .5 else rnd.uniform(-1, 1))
        z = t if bool(t <= 1) else t.sqrt()
        good &= bool(s**13 + 4 * s**15 * z < s**16 + 4 * t * s**14 + 6 * t * t * s**4 * (s**8 - 1) + 4 * t**3 * s**6 * (s**4 - 1))
        good &= bool(bound82(s**13, s * s, t * s * s) < (s**4 + t * s * s)**4)
    ident = all(k**4 - 3 * k**3 + k**2 + 4 == (k - 2)**2 * (k * k + k + 1) for k in range(-3, 4))
    q, r = F(100, 262), F(13, 10)
    small = (F(262, 100)**2 - 3 * F(262, 100) + 1 > 0 and F(27, 8) * (1 + q + q**2 + q**3) > F(53, 10) and 3 * (1 + 1 / r + 1 / r**2) > 7 > 2 * r**3
             and 2 * r**6 > 3 + 2 * r**2 and 2 * r**2 < 3 * (r**3 - 1))
    check('(8.3) and its use: 20000 points (a - 1 from 10^-9 to 10^18, W/a from 10^-20 to 10^20); the numbers in its hand proof', good and ident and small)
    # smaller multiples for given n: the difference (a^2 + W)^4 - rhs of (8.2) is positive for every W >= 0
    def positive(n, a):
        N, a = arb(n).sqrt().sqrt(), A(a)
        ra = a.sqrt()
        if not bool(N <= 1.4 * a**6 * ra) or not bool(1 < a < 8):   # range in which the difference grows with a
            return False

        def rec2(lo, hi, depth, low):                  # z in [lo, hi]; z = W for W <= a, z = sqrt(W) for W >= a
            z = arb((lo + hi) / 2, (hi - lo) / 2 + 2.0**-40)   # the pad covers the rounding of the end points
            if low:
                d = a**8 - N - 4 * (N - a**6) * z + 6 * (a**4 - 1) * z**2 + 4 * (a**2 - 1) * z**3
            else:
                d = (a * a + z * z)**4 - N * (1 + 4 * ra * z) - 6 * a * z * z - 4 * a * a * ra * z - a**4
            if d > 0:
                return True
            if depth == 0:
                return False
            mid = (lo + hi) / 2
            return rec2(lo, mid, depth - 1, low) and rec2(mid, hi, depth - 1, low)
        Z = 8.0                                        # for z >= 8: (a^2+z^2)^4 >= z^8 + 4 a^2 z^6 beats every term below
        big = bool(arb(Z)**7 > 2 * (N * (1 / arb(Z) + 4 * ra) + 6 * a * arb(Z) + 4 * a * a * ra + a**4 / arb(Z)))
        return rec2(0.0, float(a) * (1 + 1e-12), 30, True) and rec2(float(ra) * (1 - 1e-12), Z, 30, False) and big
    enough = [(3, F(1038, 1000)), (7, F(1067, 1000)), (11, F(1084, 1000)), (21, F(1107, 1000)), (51, F(1141, 1000)), (101, F(1168, 1000)),
              (1001, F(1265, 1000)), (10**4 + 1, F(1373, 1000)), (10**5 + 1, F(1493, 1000)), (10**6 + 1, F(1626, 1000))]
    check('sufficient multiples from (8.2) for 4, 8, 12, 22, 52, 102, 1002, 10^4+2, 10^5+2, 10^6+2 slots: ' + ', '.join('%.3f' % a for n, a in enough),
          all(positive(n, a) and A(a) < arb(n)**(arb(1) / 26) for n, a in enough) and not positive(7, F(106, 100)))


PHASES = {'A': phase_A, 'B': phase_B, 'C': phase_C, 'D': phase_D, 'E': phase_E, 'F': phase_F, 'G': phase_G,
          'H': phase_H, 'I': phase_I, 'J': phase_J, 'K': phase_K, 'L': phase_L,
          'M': phase_M, 'N': phase_N, 'O': phase_O, 'P': phase_P}


def main():
    want = [a for a in sys.argv[1:]] or sorted(PHASES)
    for k in want:
        PHASE[0] = k
        t = time.time()
        try:
            PHASES[k]()
        except Exception as ex:                      # an exception is a failure, never a pass
            OK.setdefault(k, []).append(False)
            say('  [FAILED] exception in phase %s: %r' % (k, ex))
        say('  phase %s: %.1f s' % (k, time.time() - t))
    n = sum(len(v) for v in OK.values())
    good = sum(sum(v) for v in OK.values())
    say('checks passed: %d of %d; phases: %s; total %.0f s' % (good, n, ' '.join(want), time.time() - T0))
    say('RESULT: as stated' if n and good == n else 'RESULT: FAILED')


if __name__ == '__main__':
    main()
