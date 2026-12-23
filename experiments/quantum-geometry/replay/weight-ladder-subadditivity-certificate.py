#!/usr/bin/env python3
"""Exact certificates for the weight ladder N_n of Appendix J.3 ("ladder of criteria").

Standard library only (fractions, math).  Exit status 0 iff every check passes.

Notation: 0 < c < 1 (c = 1 - eta); D(M) multiplies the off-diagonal entries of M by c;
Q(M) = D(M)^2; l_k(M) = c^2 Tr M + (1 - c^2) M_kk; mu = max_k l_k;
N_n(R) = mu(Q^n(R))^(1/2^n); piece p_n^(k)(R) = l_k(Q^n(R)).

Part 1  (d = 2, every c, both pieces):  the gradient of p_2^(k) is positive semidefinite at
        every 2x2 PSD matrix.  With the lemma in weight-ladder-subadditivity.md this gives
        convexity, hence subadditivity, of N_3 for d = 2 and every eta in (0,1).
        Method: exact polynomial algebra and a Bernstein-coefficient sign check.
Part 2  break test: the same checker applied to a corrupted gradient (first dephasing
        removed) must reject, and an exact rational point must make the corrupted
        determinant negative.
Part 3  exact witnesses that the monotonicity hypothesis of the lemma fails:
        N_2 for d = 4 (c = 1/5) and N_3 for d = 3 (c = 21/50), at points of Q(PSD).
        These block the proof route only; they are not counterexamples to subadditivity.
Part 4  sanity check of the Schur-multiplier matrix used for N_1 and N_2 (all d).
Part 5  the three-slot example of the appendix: the polynomials 23^(2^n) N_n(R)^(2^n) and the
        boundary of the criterion for N_3.
Part 6  (only with --samples) exact sampling at rational points: the gradient of p_2^(k) for
        d = 3 and of p_n^(k), n = 3..6, for d = 2 is positive semidefinite at every sampled
        rational PSD matrix.  This is evidence for the two unproved statements E1 and E2 of the
        note, not a proof of them.
"""
from fractions import Fraction as F
from math import comb
import sys

FAILURES = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        FAILURES.append(msg)


# ---------------------------------------------------------------- polynomials
# A polynomial is a dict {exponent tuple: Fraction}; variables are fixed per use.
def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0:
            del r[k]
    return r


def pmul(a, b):
    r = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            r[k] = r.get(k, 0) + va * vb
    return {k: v for k, v in r.items() if v != 0}


def pscale(a, s):
    return {k: v * s for k, v in a.items() if v * s != 0}


def pvar(i, nv):
    return {tuple(1 if j == i else 0 for j in range(nv)): F(1)}


def pconst(s, nv):
    return {tuple([0] * nv): F(s)} if s != 0 else {}


def pdiff(a, i):
    r = {}
    for k, v in a.items():
        if k[i] > 0:
            kk = list(k)
            kk[i] -= 1
            r[tuple(kk)] = r.get(tuple(kk), 0) + v * k[i]
    return {k: v for k, v in r.items() if v != 0}


def peval(a, vals):
    tot = F(0)
    for k, v in a.items():
        t = v
        for x, e in zip(vals, k):
            t *= F(x) ** e
        tot += t
    return tot


# 2x2 matrices of polynomials in (p, q, b, c)
NV = 4
p_, q_, b_, c_ = (pvar(i, NV) for i in range(4))
ZERO = {}


def mmul(A, B):
    return [[padd(pmul(A[i][0], B[0][j]), pmul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]


def madd(A, B):
    return [[padd(A[i][j], B[i][j]) for j in range(2)] for i in range(2)]


def mdeph(M):  # D_eta: off-diagonal times c
    return [[M[0][0], pmul(c_, M[0][1])], [pmul(c_, M[1][0]), M[1][1]]]


def mQ(M):
    A = mdeph(M)
    return mmul(A, A)


c2 = pmul(c_, c_)


def ell1(M):  # piece k = 1 (first slot): weights (1, c^2)
    return padd(M[0][0], pmul(c2, M[1][1]))


def to_theta_u(P):
    """Substitute b^2 = theta*p*q and c^2 = u.  Requires even exponents of b and c.
    New variable order (p, q, theta, u)."""
    r = {}
    for (ep, eq, eb, ec), v in P.items():
        if eb % 2 or ec % 2:
            return None
        k = (ep + eb // 2, eq + eb // 2, eb // 2, ec // 2)
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def bernstein(P):
    """P in (p, q, theta, u), homogeneous in (p, q).  Returns (#negative, #total, min)
    Bernstein coefficients w.r.t. x = p/(p+q) in [0,1], theta in [0,1], u in [0,1]."""
    degs = {k[0] + k[1] for k in P}
    assert len(degs) == 1, "not homogeneous in (p,q)"
    D = degs.pop()
    I = max(k[2] for k in P)
    K = max(k[3] for k in P)
    C = {}
    for (ep, eq, et, eu), v in P.items():
        C[(ep, et, eu)] = C.get((ep, et, eu), 0) + v
    neg, tot, mn = 0, 0, None
    for a in range(D + 1):
        for j in range(I + 1):
            for m in range(K + 1):
                val = F(0)
                for i in range(j + 1):
                    for l in range(m + 1):
                        cf = C.get((a, i, l))
                        if cf:
                            val += cf * F(comb(j, i), comb(I, i)) * F(comb(m, l), comb(K, l))
                val /= comb(D, a)
                tot += 1
                neg += val < 0
                mn = val if mn is None or val < mn else mn
    return neg, tot, mn, (D, I, K)


def grad_from(pfun):
    """Gradient matrix (w.r.t. trace pairing) of the polynomial pfun(X), X = [[p,b],[b,q]]."""
    X = [[p_, b_], [b_, q_]]
    P = pfun(X)
    return [[pdiff(P, 0), pscale(pdiff(P, 2), F(1, 2))], [pscale(pdiff(P, 2), F(1, 2)), pdiff(P, 1)]]


def psd_certificate(G, label):
    """Checks G11 >= 0, G22 >= 0 and det G >= 0 on {p,q >= 0, b^2 <= pq, c^2 <= 1}."""
    ok = True
    for idx in [(0, 0), (1, 1)]:
        E = G[idx[0]][idx[1]]
        good = all(v > 0 and k[2] % 2 == 0 and k[3] % 2 == 0 for k, v in E.items())
        ok &= good
        print(f"    G{idx[0]+1}{idx[1]+1}: {len(E)} monomials, all coefficients positive with even b,c exponents: {good}")
    det = padd(pmul(G[0][0], G[1][1]), pmul(G[0][1], G[1][0]), -1)
    T = to_theta_u(det)
    if T is None:
        print("    det has odd b or c exponents")
        return False
    if all(k[0] >= 1 and k[1] >= 1 and k[3] >= 1 for k in T):
        T = {(k[0] - 1, k[1] - 1, k[2], k[3] - 1): v for k, v in T.items()}
        print("    det G = u*p*q*g(p,q,theta,u) exactly (b^2 = theta*p*q, u = c^2)")
    neg, tot, mn, degs = bernstein(T)
    print(f"    {label}: Bernstein degrees (pq, theta, u) = {degs}; negative coefficients {neg}/{tot}; min {mn}")
    return ok and neg == 0


# ---------------------------------------------------------------- Part 1
print("Part 1: d = 2, gradient of p_2^(1) is PSD on the 2x2 PSD cone (all c with c^2 <= 1)")
p2 = lambda X: ell1(mQ(mQ(X)))
G = grad_from(p2)
# consistency with the chain-rule formula grad p_2 = D(Om A + A Om), Om = D(Dl B + B Dl), B = D(A^2)
X = [[p_, b_], [b_, q_]]
A = mdeph(X)
Dl = [[pconst(1, NV), ZERO], [ZERO, c2]]
B = mdeph(mmul(A, A))
Om = mdeph(madd(mmul(Dl, B), mmul(B, Dl)))
Gc = mdeph(madd(mmul(Om, A), mmul(A, Om)))
check(all(padd(G[i][j], Gc[i][j], -1) == {} for i in range(2) for j in range(2)),
      "symbolic gradient equals chain-rule formula D(Om A + A Om)")
check(psd_certificate(G, "true gradient"), "det of grad p_2^(1) has no negative Bernstein coefficient, "
      "so grad p_2^(1) >= 0 for every 2x2 PSD X; piece k = 2 follows by swapping the two slots")

# ---------------------------------------------------------------- Part 2
print("Part 2: break test (remove the first dephasing: p~(X) = l_1(Q(X^2)))")
pbad = lambda X: ell1(mQ(mmul(X, X)))
Gb = grad_from(pbad)
rej = not psd_certificate(Gb, "corrupted gradient")
check(rej, "checker rejects the corrupted gradient")
pt = (F(1), F(1, 10), F(3, 10), F(1, 10))  # p, q, b, c ; b^2 = 9/100 <= pq = 1/10
detb = peval(padd(pmul(Gb[0][0], Gb[1][1]), pmul(Gb[0][1], Gb[1][0]), -1), pt)
dett = peval(padd(pmul(G[0][0], G[1][1]), pmul(G[0][1], G[1][0]), -1), pt)
print(f"    at p=1, q=1/10, b=3/10, c=1/10: corrupted det = {float(detb):.6g}, true det = {float(dett):.6g}")
check(detb < 0 <= dett, "corrupted determinant is negative at an exact PSD point; the true one is not")


# ---------------------------------------------------------------- Part 3
def deph(M, c):
    n = len(M)
    return [[M[i][j] if i == j else c * M[i][j] for j in range(n)] for i in range(n)]


def mm(A, B):
    n = len(A)
    return [[sum(A[i][l] * B[l][j] for l in range(n)) for j in range(n)] for i in range(n)]


def Qx(M, c):
    A = deph(M, c)
    return mm(A, A)


def mu(M, c):
    dg = [M[i][i] for i in range(len(M))]
    return c * c * sum(dg) + (1 - c * c) * max(dg)


def dpiece(X, E, n, k, c):
    """Exact directional derivative of p_n^(k) at X along E (forward mode)."""
    M0, M1 = X, E
    for _ in range(n):
        A0, A1 = deph(M0, c), deph(M1, c)
        M0, M1 = mm(A0, A0), [[x + y for x, y in zip(r, s)] for r, s in zip(mm(A0, A1), mm(A1, A0))]
    return c * c * sum(M1[i][i] for i in range(len(M1))) + (1 - c * c) * M1[k][k]


def witness(label, d, n, c, X0, v, k):
    print(f"  {label}: d={d}, n={n}, c={c}, slot k={k + 1}")
    X = Qx(X0, c)  # a point of Q(PSD)
    E = [[v[i] * v[j] for j in range(d)] for i in range(d)]  # E = v v^T >= 0
    M = X
    for _ in range(n):
        M = Qx(M, c)
    dg = [M[i][i] for i in range(d)]
    check(all(dg[k] > dg[j] for j in range(d) if j != k), f"{label}: piece k={k + 1} is the strict maximum of mu at Q^{n}(X)")
    der = dpiece(X, E, n, k, c)
    check(der < 0, f"{label}: d/de p_{n}^(k)(X + e vv^T) at e=0 equals {float(der):.4e} < 0")
    base = mu(M, c)
    for j in range(8, 80, 2):
        eps = F(1, 2 ** j)
        Y = [[X[i][l] + eps * E[i][l] for l in range(d)] for i in range(d)]
        for _ in range(n):
            Y = Qx(Y, c)
        if mu(Y, c) < base:
            check(True, f"{label}: X <= X' = X + 2^-{j} vv^T but N_{n}(X') < N_{n}(X) "
                        f"(relative drop of mu(Q^{n}) = {float((base - mu(Y, c)) / base):.3e})")
            return
    check(False, f"{label}: no step size found")


print("Part 3: exact witnesses that N_n is not monotone on Q(PSD) (they block the lemma route)")
w = [F(4), F(-1), F(-1), F(-1)]
witness("W1", 4, 2, F(1, 5), [[a * b for b in w] for a in w], [F(1), F(300), F(300), F(300)], 0)
L = [["0.0608542644260569", "-0.0139523623289758", "0.0128335327715284"],
     ["0.0419198167662606", "-0.0674937713566267", "0.0154719682647234"],
     ["-0.0342372019769392", "-0.028875882460125", "-0.00301267674022411"]]
L = [[F(x) for x in r] for r in L]
X0 = [[sum(L[i][l] * L[j][l] for l in range(3)) for j in range(3)] for i in range(3)]  # L L^T >= 0
v = [F(x) for x in ["0.0121741328297449", "-0.00137337295990973", "0.999924949351978"]]
witness("W2", 3, 3, F(21, 50), X0, v, 1)

# ---------------------------------------------------------------- Part 4
print("Part 4: Schur multiplier K (K_jj = 2 d_j, K_jl = c^2 (d_j + d_l)) is positive definite")


def is_pd(M):
    M = [r[:] for r in M]
    n = len(M)
    for i in range(n):
        if M[i][i] <= 0:
            return False
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for s in range(i, n):
                M[r][s] -= f * M[i][s]
    return True


allpd = True
for d in range(2, 8):
    for c in [F(1, 10), F(1, 2), F(9, 10), F(99, 100)]:
        for k in range(d):
            dd = [c * c] * d
            dd[k] = F(1)
            K = [[2 * dd[i] if i == j else c * c * (dd[i] + dd[j]) for j in range(d)] for i in range(d)]
            allpd &= is_pd(K)
check(allpd, "K > 0 for d = 2..7, c in {1/10, 1/2, 9/10, 99/100}, every slot (sanity check of the written proof)")

# ---------------------------------------------------------------- Part 5
print("Part 5: three-slot example of the appendix (slot 3, a = 10/23, R = [[9,6],[6,4]]/23)")
Mc = [[pconst(9, NV), pconst(6, NV)], [pconst(6, NV), pconst(4, NV)]]
expected = {1: [81, 52, 36], 2: [6561, 6088, 8532, 7380],
            3: [43046721, 76593040, 131442408, 148430340, 213693588, 170985168, 31539456]}
for n in (1, 2, 3):
    Mc = mQ(Mc)
    gap = padd(Mc[0][0], Mc[1][1], -1)  # slot 1 of R carries the maximum of mu for every c >= 0
    mun = ell1(Mc)                      # 23^(2^n) N_n(R)^(2^n) as a polynomial in c
    coeffs = [mun.get((0, 0, 0, 2 * j), 0) for j in range(len(expected[n]))]
    only_even = all(k[3] % 2 == 0 and k[:3] == (0, 0, 0) for k in mun)
    check(only_even and coeffs == expected[n] and len(mun) == len(expected[n]) and all(v > 0 for v in gap.values()),
          f"23^{2 ** n} N_{n}(R)^{2 ** n} = {' + '.join(f'{x} c^{2 * j}' for j, x in enumerate(coeffs))}")
f3 = lambda cv: F(10 ** 8) - peval(mun, (0, 0, 0, cv))
check(f3(F(6021, 10000)) > 0 > f3(F(6022, 10000)),
      "criterion rho_33 > N_3(R) holds exactly for c < c_3 with 0.6021 < c_3 < 0.6022 "
      "(all coefficients positive, so N_3(R) increases with c)")

# ---------------------------------------------------------------- Part 6
def grad_piece(X, n, k, c):
    """Exact gradient of p_n^(k) = l_k o Q^n at the rational symmetric matrix X (reverse mode).

    If Y = A^2 with A = D(X) and G is the gradient at Y, the gradient at X is D(G A + A G)."""
    d = len(X)
    As, M = [], X
    for _ in range(n):
        A = deph(M, c)
        As.append(A)
        M = mm(A, A)
    G = [[(F(1) if i == k else c * c) if i == j else F(0) for j in range(d)] for i in range(d)]
    for A in reversed(As):
        GA, AG = mm(G, A), mm(A, G)
        G = deph([[GA[i][j] + AG[i][j] for j in range(d)] for i in range(d)], c)
    return G


def det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    return sum((-1) ** j * M[0][j] * det([r[:j] + r[j + 1:] for r in M[1:]]) for j in range(n))


def is_psd(M):
    """All principal minors are nonnegative (exact)."""
    n = len(M)
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        if det([[M[i][j] for j in idx] for i in idx]) < 0:
            return False
    return True


def sample_psd(rng, d):
    r = rng.randint(1, d)  # rank at most r, so boundary points of the cone are sampled too
    L = [[F(rng.randint(-9, 9)) for _ in range(r)] for _ in range(d)]
    return [[sum(L[i][t] * L[j][t] for t in range(r)) for j in range(d)] for i in range(d)]


if "--samples" in sys.argv[1:]:
    import random
    print("Part 6: exact sampling at rational PSD points (evidence only)")
    # the reverse-mode gradient agrees with the forward-mode derivative of Part 3
    rng = random.Random(20261223)
    agree = True
    for _ in range(40):
        d = rng.choice((2, 3, 4))
        X, E, c = sample_psd(rng, d), sample_psd(rng, d), F(rng.randint(1, 99), 100)
        n, k = rng.choice((1, 2, 3)), rng.randrange(d)
        G = grad_piece(X, n, k, c)
        agree &= sum(G[i][j] * E[i][j] for i in range(d) for j in range(d)) == dpiece(X, E, n, k, c)
    check(agree, "reverse-mode gradient equals the forward-mode derivative at 40 random rational points")
    # the sampler does detect a failure: at the point W1 the gradient of p_2 (d = 4) is not PSD
    c = F(1, 5)
    w = [F(4), F(-1), F(-1), F(-1)]
    check(not is_psd(grad_piece(Qx([[a * b for b in w] for a in w], c), 2, 0, c)),
          "control: at the point W1 (d = 4, n = 2) the sampled test reports a gradient that is not PSD")
    for d, n, count in ((3, 2, 3000), (2, 3, 1500), (2, 4, 800), (2, 5, 400), (2, 6, 200)):
        rng = random.Random(1000 * d + n)
        bad = 0
        for _ in range(count):
            X, c = sample_psd(rng, d), F(rng.randint(1, 99), 100)
            for k in range(d):
                bad += not is_psd(grad_piece(X, n, k, c))
        check(bad == 0, f"d = {d}, n = {n}: gradient of p_{n}^(k) PSD at {count} sampled rational PSD points, every slot "
                        f"({bad} failures)")

print()
if FAILURES:
    print(f"{len(FAILURES)} check(s) failed")
    sys.exit(1)
print("all checks passed")
