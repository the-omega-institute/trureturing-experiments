#!/usr/bin/env python3
"""Two slots, every rung: exact checks for weight-ladder-two-slot-gradient.md.

Setting: 0 < c < 1, D multiplies the off-diagonal entry of a real symmetric
2x2 matrix by c, Q(M) = D(M)^2, l_k(M) = c^2 Tr M + (1 - c^2) M_kk,
p_n = l_k o Q^n.  Write X = [[p, b], [b, q]] and the gradient of p_n at X
(trace pairing) as G = [[al, be], [be, ga]].  The chain rule gives
G_n(X) = D(G_{n-1}(Q X) A + A G_{n-1}(Q X)), A = D(X), that is
  al' = 2 p al + 2 c b be,  ga' = 2 q ga + 2 c b be,
  be' = c^2 b (al + ga) + c (p + q) be.

Checks (exact rational arithmetic, standard library only):
  1. The recursion agrees with exact first-order Taylor coefficients of p_n.
  2. Emptying-slot limit: for X = S M S, S = diag(1, h), M = [[1, t], [t, m]],
     S^{-1} G_n S^{-1} -> [[2 a, c^2 t (a + b)], [., 2 c^2 t^2 b]] (a = a_{n-1},
     b = b_{n-1}; a_1 = 2, b_1 = c^2 (1 + c^2), a_n = 2 a_{n-1},
     b_n = c^2 (a_{n-1} + b_{n-1})).  Its squared correlation f(r_{n-1}),
     f(r) = c^2 (1 + r)^2 / (4 r), r = b/a, increases to 1/(2 - c^2) < 1.
  3. Exact sampling: (2 - c^2) be^2 < al ga and al, ga > 0 for n = 3..7,
     both slots k, at random rational X (many of them near a pure slot).
  4. Three natural induction hypotheses fail in one step at exact points.
  5. Break test: a corrupted recursion is caught by check 1.
Usage: python3 <this file> [--samples N]   (default N = 300 points)
"""
import random
import sys
from fractions import Fraction as F


def Dm(M, c):
    return [[M[0][0], c * M[0][1]], [c * M[1][0], M[1][1]]]


def mul(P, R):
    return [[P[i][0] * R[0][j] + P[i][1] * R[1][j] for j in range(2)] for i in range(2)]


def Qm(M, c):
    A = Dm(M, c)
    return mul(A, A)


def base(c, k):
    return (F(1), F(0), c * c) if k == 0 else (c * c, F(0), F(1))


def step(c, p, q, b, g, corrupt=False):
    al, be, ga = g
    cc = c if not corrupt else F(1)
    return (2 * p * al + 2 * cc * b * be,
            c * c * b * (al + ga) + c * (p + q) * be,
            2 * q * ga + 2 * cc * b * be)


def orbit(c, X, n):
    out = [X]
    for _ in range(n):
        out.append(Qm(out[-1], c))
    return out


def grad(c, X, n, k, orb=None, corrupt=False):
    orb = orb or orbit(c, X, n)
    g = base(c, k)
    for j in range(n - 1, -1, -1):
        Y = orb[j]
        g = step(c, Y[0][0], Y[1][1], Y[0][1], g, corrupt)
    return g


def taylor_grad(c, X, n, k):
    def first_order(H):
        M0, M1 = X, H
        for _ in range(n):
            A0, A1 = Dm(M0, c), Dm(M1, c)
            P, R = mul(A0, A1), mul(A1, A0)
            M0, M1 = mul(A0, A0), [[P[i][j] + R[i][j] for j in range(2)] for i in range(2)]
        return c * c * (M1[0][0] + M1[1][1]) + (1 - c * c) * M1[k][k]
    E11 = [[F(1), F(0)], [F(0), F(0)]]
    E22 = [[F(0), F(0)], [F(0), F(1)]]
    E12 = [[F(0), F(1)], [F(1), F(0)]]
    return (first_order(E11), first_order(E12) / 2, first_order(E22))


def check1():
    pts = [(F(3, 7), F(2, 5), F(1, 3)), (F(1), F(1, 1000), F(1, 40)), (F(1, 9), F(5), F(-2, 3))]
    for c in (F(1, 3), F(9, 10)):
        for (p, q, b) in pts:
            X = [[p, b], [b, q]]
            for n in range(1, 5):
                for k in (0, 1):
                    assert grad(c, X, n, k) == taylor_grad(c, X, n, k)
    print("1. recursion = exact Taylor gradient (n = 1..4, both slots, 6 points)")


def limit_closed_form(c, t, n):
    a, b = F(2), c * c * (1 + c * c)
    for _ in range(n - 2):
        a, b = 2 * a, c * c * (a + b)
    return (2 * a, c * c * t * (a + b), 2 * c * c * t * t * b), b / a


def limit_recursion(c, M, n):
    """H_n(M, 0): H_1 = K o M, H_n = D(H_{n-1}(M1) P1 D(M) + D(M) P1 H_{n-1}(M1)), M1 = D(M) P1 D(M)."""
    if n == 1:
        K = [[F(2), c * c * (1 + c * c)], [c * c * (1 + c * c), 2 * c * c]]
        return [[K[i][j] * M[i][j] for j in range(2)] for i in range(2)]
    A = Dm(M, c)
    P1 = [[F(1), F(0)], [F(0), F(0)]]
    M1 = mul(mul(A, P1), A)
    H = limit_recursion(c, M1, n - 1)
    L = mul(mul(H, P1), A)
    S = [[L[i][j] + L[j][i] for j in range(2)] for i in range(2)]
    return Dm(S, c)


def check2():
    for c in (F(1, 10), F(1, 2), F(99, 100)):
        for (t, m) in ((F(1, 3), F(1)), (F(-7, 10), F(1, 2)), (F(1), F(1))):
            M = [[F(1), t], [t, m]]
            for n in range(2, 9):
                H = limit_recursion(c, M, n)
                (a2, b2, g2), _ = limit_closed_form(c, t, n)
                assert (H[0][0], H[0][1], H[1][1]) == (a2, b2, g2)
            h = F(1, 10**30)
            X = [[M[0][0], h * t], [h * t, h * h * m]]
            for n in range(2, 7):
                al, be, ga = grad(c, X, n, 0)
                (a2, b2, g2), _ = limit_closed_form(c, t, n)
                for x, y in ((al, a2), (be / h, b2), (ga / (h * h), g2)):
                    assert abs(x - y) <= abs(y) * F(1, 10**50)
        kap = 1 / (2 - c * c)
        prev = F(0)
        for n in range(2, 62):
            (a2, b2, g2), r = limit_closed_form(c, F(1), n)
            rho2 = b2 * b2 / (a2 * g2)
            assert prev < rho2 < kap
            prev = rho2
        assert kap - prev < F(1, 10**15)
    print("2. emptying-slot limit: closed form = h=0 recursion (n = 2..8), actual gradient at h = 1e-30 "
          "matches to 1e-50, limit rho^2 increases to 1/(2-c^2) (n <= 61)")


def rand_point(rng):
    def rq(lo, hi, den=10**4):
        return F(rng.randint(lo, hi), den)
    u = rq(1, 10**4)
    v = rq(1, 10**4)
    mode = rng.random()
    if mode < 0.35:
        v = F(rng.randint(1, 9), 10 ** rng.randint(3, 12))
    elif mode < 0.5:
        u = F(rng.randint(1, 9), 10 ** rng.randint(3, 12))
    t = F(rng.randint(-10**4, 10**4), 10**4)
    if rng.random() < 0.3:
        t = rng.choice([1, -1]) * (1 - F(1, 10 ** rng.randint(1, 9)))
    if rng.random() < 0.1:
        t = F(rng.choice([1, -1]))
    p, q, b = u * u, v * v, t * u * v
    return [[p, b], [b, q]]


def check3(nsamp):
    rng = random.Random(11400)
    cs = [F(1, 50), F(1, 10), F(1, 3), F(1, 2), F(2, 3), F(9, 10), F(99, 100)]
    worst = F(0)
    count = 0
    for i in range(nsamp):
        c = cs[i % len(cs)] if i % 3 else F(rng.randint(1, 999), 1000)
        X = rand_point(rng)
        orb = orbit(c, X, 7)
        for n in range(3, 8):
            for k in (0, 1):
                al, be, ga = grad(c, X, n, k, orb)
                assert al > 0 and ga > 0 and (2 - c * c) * be * be < al * ga
                worst = max(worst, (2 - c * c) * be * be / (al * ga))
                count += 1
    print(f"3. sampling: {count} exact gradients (n = 3..7, both slots, {nsamp} points): "
          f"all satisfy (2-c^2) be^2 < al ga; largest ratio {float(worst):.6f}")


def check4():
    c = F(1, 2)
    # (a) "PSD at Q(X)" alone: G = [[1,1],[1,1]] >= 0, X = diag(1, 1/100) > 0
    p, q, b = F(1), F(1, 100), F(0)
    al, be, ga = step(c, p, q, b, (F(1), F(1), F(1)))
    assert al * ga - be * be < 0
    # (b) kernel hypothesis rho^2 <= theta (G = K o X with K >= 0) fails for the actual G_2
    h, t = F(1, 1000), F(1, 10)
    X = [[F(1), h * t], [h * t, h * h]]
    al, be, ga = grad(c, X, 2, 0)
    theta = (h * t) ** 2 / (h * h)
    assert be * be > theta * al * ga
    # (c) refined cone at Q(X): be >= 0, (2-c^2) be^2 <= al ga, b'be <= p'ga/c^2,
    #     b'be <= q'al/c^2, be >= c^2/(2-c^2) b'(al+ga); its image is not PSD
    p, q, b = F(1, 100000), F(99999, 100000), F(6666604, 666663733327)
    assert b * b <= p * q
    Y = Qm([[p, b], [b, q]], c)
    p1, q1, b1 = Y[0][0], Y[1][1], Y[0][1]
    g = (F(1), F(555549555565533370488929, 55554788890658893850000), F(100000))
    al, be, ga = g
    assert be >= 0 and (2 - c * c) * be * be <= al * ga and b1 * be <= p1 * ga / (c * c)
    assert b1 * be <= q1 * al / (c * c) and be >= c * c / (2 - c * c) * b1 * (al + ga)
    a2, b2, g2 = step(c, p, q, b, g)
    assert a2 * g2 - b2 * b2 < 0
    print("4. one-step failures (c = 1/2): PSD at Q(X) alone; kernel bound rho^2 <= theta for the "
          "actual G_2; refined five-inequality cone")


def check5():
    c, X = F(1, 3), [[F(3, 7), F(1, 3)], [F(1, 3), F(2, 5)]]
    assert grad(c, X, 3, 0, corrupt=True) != taylor_grad(c, X, 3, 0)
    print("5. break test: recursion with the wrong factor in al', ga' is caught by check 1")


def main():
    nsamp = int(sys.argv[sys.argv.index("--samples") + 1]) if "--samples" in sys.argv else 300
    check1()
    check2()
    check3(nsamp)
    check4()
    check5()
    print("all checks passed")


if __name__ == "__main__":
    main()
