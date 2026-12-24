"""Exact checks for the two-layer large-prime removal bound of Appendix C.13.4, for its lower side,
for the two-sided bound by multiplicative weights that closes the same section, and for the
ratio form of the dyadic estimates that carries that bound to every K.

Notation of the appendix: c(u) is the binary depth, h_i the harmonic sum of the block
[2^i, 2^(i+1)), q = 2^j, m_p the least m with p^q <= 2^m, w(p) = m_p/q, R = L+1, M = 2r,
lambda = h_10 - 2^(-11), C = 11/4 + 17/7 = 145/28, W_k the reciprocal sum of the primes in
[2^k, 2^(k+1)), and
    gamma(d) = alpha d - alpha_0 - (theta_2 d^2 + theta_1 d + theta_0)/R,
    alpha = lambda - h_j/q,  alpha_0 = g_j/q,  theta_2 = (1 + 1/q) h_j/2,
    theta_1 = (1 + 1/q)(h_j/2 + g_j) + C h_j,  theta_0 = C g_j.

Part 1 (two-sided dyadic estimate).  For q = 512 and 2 <= K <= 17 it checks
    K - 11/4 < beta_K < (1 + 1/q) K + 17/7,   beta_K = sum of w(p)/p over primes p < 2^(K+1),
with every 1/p rounded in the direction that makes the check harder.

Part 2 (the chain on actual primes).  For a few (L, j, r), with S the primes below 2^(L+1),
it evaluates as exact rationals
    P_S (M - mu) <= (1/q) sum_t T(t) <= sum_tau (H(2^(tau+1)-1) - N(tau))
                 <= sum_tau H - sum_k W_k sum_tau E(tau, k)
                 <= sum_tau H - sum_k W_k sum_tau (H(2^min(tau-k,k) - 1) + max(G(tau-k, k), 0))
                 <= sum_tau H - sum_k W_k (lambda I(k) + S(k))
                 <= sum_tau H - lambda (Xi - psi(R) e) - (Xi' - Phi(R) e)
                 <= h_j r (2r+1) + 2 g_j r - lambda (Xi_0 - psi(R) e) - (Xi'_0 - Phi(R) e),
where e = C + L/q, N(tau) is the reciprocal sum of the integers below 2^(tau+1) that are not
S-smooth, E(tau, k) the reciprocal sum of the e < 2^(tau-k) with all prime factors below 2^k,
G(n, k) the second-layer term (zero for n <= k), S(k) the sum of max(gamma(d), 0) over
1 <= d <= M-1-2k, Phi(k) = S(k)/(k+1), Xi' the sum of Phi(k) over R <= k < r, and Xi_0, Xi'_0
the closed lower bounds of Xi, Xi'.  It checks every inequality.  For these small L every
gamma(d) is negative, so a second run checks the second-layer bound where it is positive:
    G(n, k) > alpha (n-k) - alpha_0 - (theta_2 (n-k)^2 + theta_1 (n-k) + theta_0)/k
for q = 512 and 16 <= k < n <= 20, on the actual primes below 2^20 with directed rounding.

Part 3 (constants).  With j = 9, a = 5/4, b0 = 9 and r = ceil(3R/2) it checks, for R >= 16,
that gamma(d) > 0 for 1 <= d <= R, so that S(k) is the cubic Q(M-1-2k), and
    U_2(r, R) <= (a (R-1) + b0) (2r - mubar)   for every R >= 16,
where U_2 is the last line of Part 2 and mubar = (1 + 1/q)(R-1) + 9/2 + 3/(8q).  After
multiplication by R (R+1) (R+r+1) the difference is a polynomial of degree 5 in s on each
parity class R = 2s, 2s+1; its value and its first five differences at the first s are not
negative, and two more values confirm that the sixth difference vanishes.  It then checks
    (a L + b0) L/(L-1) <= a L + 11 for L >= 15,  and
    prod_{p < 2^(L+1)} p/(p-1) * L/(L-1) < a L + 11 for 2 <= L <= 14.

Part 4 (lower side).  With k = 3m, D = 8m, n_m the product of p^(a_p) over the primes p < 2^k,
where p^(a_p) < 2^D <= p^(a_p + 1), and Psi(D, k) the reciprocal sum of the integers below 2^D
with all prime factors below 2^k, it checks
    fewer than 2^(i+1)/i primes in [2^i, 2^(i+1)) for 2 <= i < 24,
    s_k <= 2^(k+1)/(k-3) for 6 <= k <= 200, where s_k is the sum of 2^(i+1)/i over 1 <= i < k,
    (8k/3) s_k <= 2^(k+3) for 9 <= k = 3m <= 200, and c(c(n_m)) <= 3m + 2 for m <= 4,
    sum of 1/k' over 3m <= k' < 8m  <=  1661/1680 + 5/(48m) for m <= 120,
and, on the actual primes with directed rounding, the chain
    sigma_1(n_m)/n_m >= Psi(8m, 3m) >= H(2^D - 1) - sum_k' W_k' H(2^(D-k') - 1)
                     >= lambda D - sum_k' W_k' ((D-k') h_j + g_j)   (m = 1, 2)
                     >  lambda D - (1 + 1/q) sum_k' F(k') - (C + (k-1)/q) F(k)   (m = 1, 2, 3),
where F(k') = ((D-k') h_j + g_j)/k', the sum of 1/k' is replaced by its chord bound, and the last
line equals A m - rest(m).  With j = 9 it then checks A >= 7/2, rest(3) <= 15/2 and the two
inequalities that turn 7m/2 - 15/2 into (7/6) L - 13.

Part 5 (lower side, one sum added back).  With k = 4s, D = 3k = 12s, K = (D-4)/2,
S(m) = H(2^m - 1), delta_k = C + (k-1)/q and delta* = C + K/q, the appendix proves
    Psi(D, k) >= S(D) - sum_{k'=k}^{D-1} W_k' S(D-k')
                      + sum_{k'=k}^{K} W_k' sum_{kappa=k'+1}^{D-k'-2} W_kappa S(D-k'-kappa-1)
              >  Lambda(s),
where Lambda(s) is the rational function obtained from the chord bound 30581/27720 + 1/(12s)
of the sum of 1/x over 4s <= x < 12s, and from the tangent lower bound of
    Delta = sum of (D+1-a-b)/(ab) over k < a < b <= D - a
on the cells is <= a < (i+1)s, is < b <= (i+1)s with midpoints (i + 1/2)s.  The run checks
    for s <= 12, in exact rationals: the chord bound, the tangent bound with every tangent
        value positive, J(k) <= (k-2)(k-1)/(2(k+2)), and the bound of the sum of B(k')/k',
    3k s_k <= 2^(k+3) for 12 <= k = 4s <= 200,
    the displayed expansion on the actual primes for five pairs (k, n) with n <= 3k + 3,
    for s = 1, 2 on the actual primes below 2^24: the single sum is below, and the double sum
        above, the closed forms that enter Lambda(s),
    s^4 (4s+1)(4s+2) (Lambda(s) - (6/5) 4s + 12), a polynomial of degree at most 7 in s, has a
        positive value and non-negative first seven differences at s = 3, and its eighth and
        ninth differences vanish,
and the two inequalities that turn (6/5) k - 12 into (6/5) L - 18.

Part 6 (multiplicative weights).  With P_K the product of p/(p-1) over the primes p < 2^K,
E_M(s) the sum of s^m/m! over m <= M, H_n the harmonic number and l_n(x) the sum of x^k/k over
k <= n, the appendix takes rationals 0 < y < 1, x = y^q, x' = y^(q+1), theta = q K (1 - y),
    Z = prod (1 - x^w(p)/p)^(-1),  y_p = (1 - x^w(p))/(p-1),  Y_1 = sum y_p,  Y_2 = sum y_p^2,
    f(t) = (1 - x^t)/t,  U = f(1) + ... + f(K-1),  U' = f(3) + ... + f(K),
    omega = x^K/(K (1-x)),  omegabar = (1 + 1/q) omega + (145/28 + (K-1)/q) x^K/K,
and proves P_K = Z prod (1 + y_p) together with
    lambda_J x'/(1-x') (1 - omegabar) <= Z <= g_J + h_J/(1-x),   lambda_J = h_J - 2^(-J-1),
    U' <= Y_1 <= (1 + 1/q) U + (117/28)(1-x),   Y_2 <= 12 (1-x)^2,
    (1 - Y_2/2) E_M(Y_1) <= prod (1 + y_p) <= E_pi(Y_1),   pi the number of primes below 2^K,
    E_pi(U) (1 - omega) <= Gamma+ K (1-x),   E_M(U') >= E_M(H_K) (1-x) (1 - f(1) - f(2)),
where Gamma- < Gamma+ are rationals with E_M(H_n1) <= Gamma+ n1 for every M and
E_M(H_n1) >= Gamma- (n1+1) for one M.  For K >= K_0 this gives a- K - b- <= P_K <= a+ K + b+
with the closed forms of the appendix (function slopes below).  The run checks
    on small exact cases: E_M(a) E_N(b) <= E_(M+N)(a+b), E_M(a+b) <= E_M(a) E_M(b), every
        coefficient of E_M(l_n(x)) lies in [0, 1] and equals 1 up to degree min(M, n), and
        E_M(H_(n+1)) n <= E_M(H_n) (n+1),  E_(M+1)(H_(n+1)) (n+1) >= E_M(H_n) (n+2),
    the sum of (c(d)+1)^2/(d-1)^2 over all integers d >= 2 is below 12,
    k - 1 < sum of w(p)/(p-1) over p < 2^(k+1) < (1 + 1/q) k + 117/28 for q = 2, 4 and k <= 9,
    the inequalities of each step on the actual primes for q = 2, 4, K = 3, 5, 8,
        theta = 3/4, 1, 5/2, with h, g, lambda of index j and Gamma-, Gamma+ at n1 = q, the tail
        of the lower side of Z summed over the primes below 2^11, the three inequalities of the
        upper side at n = K, and the final bounds of both sides wherever their conditions hold,
    for q = 2^20, J = 20, n1 = 2^20, theta = 17/2, K_0 = 512, with every division rounded to
        2^(-256) in the direction that makes the check harder:
        Gamma- > 1.781071,  Gamma+ < 1.781074,  a- > 1.23451,  b- < 32.6,  a+ < 1.23459,
        b+ < 56.6, hence a- >= 2469/2000,  b- <= 33,  a+ <= 6173/5000,  b+ <= 57,
    for seven K >= 512 the final bounds of the upper-side and lower-side steps lie between the
        two closed lines,
    the closed forms with theta = 2, K_0 = 16 hold for the actual P_K, 16 <= K <= 22,
    for q = n1 = K_0 = 2^j, J = theta = j, 8 <= j <= 16: the conditions of the closed forms hold
        and a+ - a- < 2 (j+3)/2^j.

Part 7 (ratios).  With c = 145/28, T the sum of 1/(p-1) over the primes 2^K <= p < 2^K' and
Theta_K = (K+1)^2/((K+1-c)(1-2^(-K))), the appendix proves, for K' > K,
    H_K' - H_K - c/(K+1) <= T <= H_(K'-1) - H_(K-1) + c/K                             (K >= 2),
    (K'+1)/(K+1) (1 - c/(K+1)) (1 - 2^(-K)) <= P_K'/P_K <= (K'-1)/(K-1) / (1 - c/K)  (K >= 6),
and, from the two lines of Part 6 with K' as large as needed,
    2469/2000 (K-1)(1 - c/K) <= P_K <= 6173/5000 Theta_K   (K >= 6),
    2469/2000 K - 8 < P_K < 6173/5000 K + 9            (K >= 1).
The run checks
    the first two displayed lines on the actual primes below 2^22, with directed rounding,
    for q = 2, 4 and the primes below 2^10, in exact rationals: the block bounds of T, both
        partial summations, the bound of the sum of 1/(p-1)^2, the comparison of the product with
        E_M(T), and each step that uses E_M(a+b) <= E_M(a) E_M(b); the splitting of E_M(G) on the
        lower side involves no primes and is checked for 6 <= K <= 12, K' <= 40, where both of
        its cases G >= c/(K+1) and G < c/(K+1) occur,
    the last two displayed lines for the actual P_K, K <= 22; that Theta_K - K decreases and
        6173/5000 Theta_K is below 6173/5000 K + 9 from K = 29 on, not at K = 28; and that
        (5/4) K + 8, which bounds P_K for K >= 16 by Part 3, is below the same line up to K = 28,
    the inequalities that turn the two lines into 6173/5000 L + 12 and 2469/2000 L - 11, with
        the integers n_K of the lower side built for 6 <= K <= 9,
    |P_K'/K' - P_K/K| < (P_K/K) (1+c)/(K-1-c) on the actual primes, K' > K >= 7, and its
        consequence 10/K for K >= 50,
    the inequalities behind the family of slopes (the bound 1 + 3.41 x of the rational function
        of x = 1/q, and additive constants 8 and 10 for every slope pair with a- <= 5/4 and
        a+ <= 67/50) and behind the description of every slope a for which sigma_1(n)/n <= a L + b
        holds for all n >= 16 with some b (then b = 12 serves),
    that the first displayed line still holds on these primes with c replaced by 3/10.

Run with Python, no third-party package (under a minute):
    python large-prime-removal-certificate.py"""
from fractions import Fraction as F
from math import lcm


def block(i):
    return sum(F(1, d) for d in range(2 ** i, 2 ** (i + 1)))


H_BLOCK = [block(i) for i in range(11)]
LAM = H_BLOCK[10] - F(1, 2 ** 11)
C = F(11, 4) + F(17, 7)
C_SUM = F(17, 7) + F(7, 4)
C_SQUARE = F(12)


def smallest_factor(limit):
    spf = list(range(limit + 1))
    for p in range(2, int(limit ** 0.5) + 1):
        if spf[p] == p:
            for u in range(p * p, limit + 1, p):
                if spf[u] == u:
                    spf[u] = p
    return spf


def mertens(j=9, kmax=17, shift=160):
    q = 2 ** j
    spf = smallest_factor(2 ** (kmax + 1))
    low = high = 0
    ok, extremes = True, []
    for k in range(1, kmax + 1):
        for p in range(2 ** k, 2 ** (k + 1)):
            if spf[p] == p:
                m = (p ** q - 1).bit_length()
                low += m * ((1 << shift) // p)
                high += m * (-((-1 << shift) // p))
        if k >= 2:
            ok = ok and 4 * low > q * (4 * k - 11) << shift and 7 * high < (7 * (q + 1) * k + 17 * q) << shift
            extremes.append((F(low, q << shift) - k, F(high, q << shift) - k))
    print("Part 1: K - 11/4 < beta_K < (1 + 1/%d) K + 17/7 for 2 <= K <= %d: %s" % (q, kmax, ok))
    print("  beta_K - K lies between %.4f and %.4f" % (min(e[0] for e in extremes), max(e[1] for e in extremes)))
    return ok


def inner(m, k):
    """I(k) = sum over d = 1 .. M-1-k of min(d, k)."""
    return sum(min(d, k) for d in range(1, m - k))


def xi0(r, big_r):
    return (2 * LAM * r * r - 2 * r * big_r + F(3, 4) * big_r * big_r + (1 + LAM) * r - F(7, 4) * big_r
            - F(1, 4) - F((2 * r + 1) * (r - big_r), big_r + 1))


def psi(r, big_r):
    return F(big_r * (4 * r - 3 * big_r - 1), 2 * (big_r + 1))


def second_layer(j):
    """The coefficients (alpha, alpha_0, theta_2, theta_1, theta_0) of gamma."""
    q, hj = 2 ** j, H_BLOCK[j]
    gj = sum(H_BLOCK[i] - hj for i in range(j))
    return LAM - hj / q, gj / q, (1 + F(1, q)) * hj / 2, (1 + F(1, q)) * (hj / 2 + gj) + C * hj, C * gj


def gamma(j, scale, d):
    al, al0, th2, th1, th0 = second_layer(j)
    return al * d - al0 - (th2 * d * d + th1 * d + th0) / scale


def cubic(j, big_r, top):
    """Q(D) = sum of gamma(d) over 1 <= d <= D."""
    al, al0, th2, th1, th0 = second_layer(j)
    pairs, squares = F(top * (top + 1), 2), F(top * (top + 1) * (2 * top + 1), 6)
    return al * pairs - al0 * top - (th2 * squares + th1 * pairs + th0 * top) / big_r


def xi2_0(j, r, big_r):
    """Xi'_0 = 2/(R+r+1) times the sum of Q(2i+1) over 0 <= i < m, m = r - R."""
    al, al0, th2, th1, th0 = second_layer(j)
    m = r - big_r
    pairs, squares = F(m * (m + 1) * (4 * m - 1), 6), F(m * (m + 1) * (4 * m * m - 1), 6)
    return 2 * (al * pairs - al0 * m * m - (th2 * squares + th1 * pairs + th0 * m * m) / big_r) / (big_r + r + 1)


def closed(j, r, big_r, phi):
    """U_2(r, R) with a given value of Phi(R)."""
    hj = H_BLOCK[j]
    gj = sum(H_BLOCK[i] - hj for i in range(j))
    e = C + F(big_r - 1, 2 ** j)
    return (hj * r * (2 * r + 1) + 2 * gj * r - LAM * (xi0(r, big_r) - psi(r, big_r) * e)
            - (xi2_0(j, r, big_r) - phi * e))


def chain(depth, j, r):
    q, big_r, m = 2 ** j, depth + 1, 2 * r
    assert big_r <= r and 2 * r <= 3 * big_r + 2
    x, top = 2 ** (depth + 1) - 1, 2 ** m - 1
    spf = smallest_factor(top)
    den = lcm(*range(1, top + 1))
    weight = {p: (p ** q - 1).bit_length() for p in range(2, x + 1) if spf[p] == p}
    value, smooth, largest = [0] * (top + 1), [False] * (top + 1), [1] * (top + 1)
    smooth[1] = True
    hist = [0] * (q * m)
    hist[0] = den
    harmonic, smooth_sum, at = [0] * (m + 1), [0] * (m + 1), 1   # prefix sums at 2^t - 1
    prime_block = [0] * m
    by_size = [[0] * (m + 1) for _ in range(m)]   # by_size[g][b]: 2^g <= e < 2^(g+1), largest prime factor of b bits
    by_size[0][1] = den
    run_h = run_s = den
    for d in range(2, top + 1):
        if d == 2 ** at:
            harmonic[at], smooth_sum[at] = run_h, run_s
            at += 1
        p, inv = spf[d], den // d
        run_h += inv
        largest[d] = max(p, largest[d // p])
        by_size[d.bit_length() - 1][largest[d].bit_length()] += inv
        if p == d and d > x:
            prime_block[d.bit_length() - 1] += inv
        if p <= x and smooth[d // p]:
            smooth[d] = True
            value[d] = value[d // p] + weight[p]
            run_s += inv
            if value[d] < q * m:
                hist[value[d]] += inv
    harmonic[m], smooth_sum[m] = run_h, run_s
    total = partial = 0
    for t in range(q * m):
        partial += hist[t]
        total += partial
    p_s, mu = F(1), F(0)
    for p, mp in weight.items():
        p_s *= F(p, p - 1)
        mu += F(mp, q * (p - 1))
    all_h = F(sum(harmonic[1:]), den)
    w = [F(v, den) for v in prime_block]
    hsum = [F(v, den) for v in harmonic]                 # hsum[g] = H(2^g - 1)
    ks = range(big_r, m - 1)

    def rough_free(n, k):                                # E(tau, k) with n = tau - k
        return F(sum(by_size[g][b] for g in range(n) for b in range(1, k + 1)), den)

    def gain(n, k):                                      # G(n, k)
        if n <= k:
            return F(0)
        return hsum[n] - hsum[k] - sum(w[kk] * hsum[n - kk] for kk in range(k, n))

    def s_of(k):                                         # S(k)
        return sum(max(gamma(j, big_r, d), F(0)) for d in range(1, m - 2 * k))

    steps = [p_s * (m - mu), F(total, q * den), F(sum(smooth_sum[1:]), den)]
    steps.append(all_h - sum(w[k] * rough_free(t - k, k) for k in ks for t in range(k + 1, m)))
    steps.append(all_h - sum(w[k] * (hsum[min(t - k, k)] + max(gain(t - k, k), F(0)))
                             for k in ks for t in range(k + 1, m)))
    steps.append(all_h - sum(w[k] * (LAM * inner(m, k) + s_of(k)) for k in ks))
    xi = sum(F(inner(m, k), k + 1) for k in ks)
    xi2 = sum(s_of(k) / (k + 1) for k in range(big_r, r))
    phi = s_of(big_r) / (big_r + 1)
    e = C + F(depth, q)
    assert psi(r, big_r) == F(inner(m, big_r), big_r + 1) and xi > xi0(r, big_r) and xi2 >= xi2_0(j, r, big_r)
    steps.append(all_h - LAM * (xi - psi(r, big_r) * e) - (xi2 - phi * e))
    steps.append(closed(j, r, big_r, phi))
    ok = all(a <= b for a, b in zip(steps, steps[1:]))
    print("  L = %d, q = %d, M = %d: %s  %s" % (depth, q, m, " <= ".join("%.3f" % s for s in steps), ok))
    return ok, min((float(b / a), n) for n, (a, b) in enumerate(zip(steps, steps[1:])))


def second_layer_on_primes(j=9, first=16, last=20, shift=96):
    """G(n, k) > gamma with R replaced by k, for first <= k < n <= last, rounding against the claim."""
    top = 2 ** last
    sieve = bytearray([1]) * top
    sieve[0:2] = b"\x00\x00"
    for p in range(2, int(top ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    one = 1 << shift
    low, high, w_high = [0] * last, [0] * last, [0] * last   # block sums of 1/d below and above; W_k above
    for i in range(last):
        for d in range(2 ** i, 2 ** (i + 1)):
            floor = one // d
            low[i] += floor
            high[i] += floor + 1
            if sieve[d]:
                w_high[i] += floor + 1
    ok, least = True, None
    for k in range(first, last):
        for n in range(k + 1, last + 1):
            removed = sum(w_high[kk] * sum(high[:n - kk]) for kk in range(k, n))
            g_low = F(sum(low[k:n]), one) - F(removed, one * one)
            gap = g_low - gamma(j, k, n - k)
            ok = ok and gap > 0
            least = min(least, (gap, k, n)) if least else (gap, k, n)
    print("  second layer on the primes below 2^%d: G(n, k) above its lower bound for %d <= k < n <= %d: %s"
          % (last, first, last, ok))
    print("  smallest gap %.4f at k = %d, n = %d; lower bound there %.4f"
          % (float(least[0]), least[1], least[2], float(gamma(j, least[1], least[2] - least[1]))))
    return ok


def constants(j=9, a=F(5, 4), b0=F(9), b=F(11), first=16):
    q = 2 ** j
    al, al0, th2, _, _ = second_layer(j)

    def length(big_r):
        """2r - mubar for r = ceil(3R/2); linear in s on each parity class."""
        r = -(-3 * big_r // 2)
        assert big_r <= r and 2 * r <= 3 * big_r + 2 and 2 * (r - big_r) - 1 <= big_r
        return r, 2 * r - (1 + F(1, q)) * (big_r - 1) - F(9, 2) - F(3, 8 * q)

    def excess(big_r):
        r, den = length(big_r)
        phi = cubic(j, big_r, 2 * (r - big_r) - 1) / (big_r + 1)
        return big_r * (big_r + 1) * (big_r + r + 1) * ((a * (big_r - 1) + b0) * den - closed(j, r, big_r, phi))

    # gamma is concave in d; R gamma(1) and gamma(R) increase with R because alpha > alpha_0, theta_2
    sign = al > al0 and al > th2 and gamma(j, first, 1) > 0 and gamma(j, first, first) > 0
    ok, worst = True, None
    for start in (first, first + 1):
        diffs = [[excess(start + 2 * n) for n in range(8)]]
        for _ in range(7):
            diffs.append([y - x for x, y in zip(diffs[-1], diffs[-1][1:])])
        ok = ok and all(row[0] >= 0 for row in diffs[:6]) and diffs[6] == [0, 0] and diffs[7] == [0]
        (r, den0), den1 = length(start), length(start + 2)[1]
        ok = ok and 0 < den0 < den1
        slack = diffs[0][0] / (start * (start + 1) * (start + r + 1) * den0)
        worst = min(worst, (slack, start)) if worst else (slack, start)
    print("Part 3: gamma(d) > 0 for 1 <= d <= R and all R >= %d: %s" % (first, sign))
    print("  U_2 <= (a (R-1) + b0)(2r - mubar) for all R >= %d with a = %s, b0 = %s: %s" % (first, a, b0, ok))
    print("  smallest slack in b0 at the two starting values: %.4f at R = %d" % (float(worst[0]), worst[1]))
    depth0 = first - 1
    tail = (b - b0 - a) * depth0 >= b
    spf = smallest_factor(2 ** depth0)
    product, direct, margin = F(1), True, None
    for depth in range(1, depth0):
        for p in range(2 ** depth, 2 ** (depth + 1)):
            if spf[p] == p:
                product *= F(p, p - 1)
        if depth >= 2:
            gap = a * depth + b - product * F(depth, depth - 1)
            direct = direct and gap > 0
            margin = min(margin, (gap, depth)) if margin else (gap, depth)
    print("  (a L + b0) L/(L-1) <= a L + %s for L >= %d: %s" % (b, depth0, tail))
    print("  direct products for 2 <= L <= %d below a L + %s: %s, smallest margin %.4f at L = %d"
          % (depth0 - 1, b, direct, float(margin[0]), margin[1]))
    return sign and ok and tail and direct


def lower_side(j=9, a=F(7, 6), b=F(13), first=3, shift=96):
    """Part 4: k = 3m, D = 8m, n_m the product of p^(a_p) over p < 2^k with p^(a_p) < 2^D <= p^(a_p + 1)."""
    q, hj = 2 ** j, H_BLOCK[j]
    gj = sum(H_BLOCK[i] - hj for i in range(j))
    chord = sum(F(i + 1, i) - F(i, i + 1) for i in range(3, 8)) / 2
    lead = 8 * LAM - (1 + F(1, q)) * (8 * chord - 5) * hj - 5 * hj / q

    def rest(m):
        return ((1 + F(1, q)) * (F(5, 6) * hj + chord * gj + F(5, 48 * m) * gj)
                + (C - F(1, q)) * (F(5, 3) * hj + gj / (3 * m)) + gj / q)

    def weight(k, n, kk):
        return F((n - kk) * hj + gj, kk)                 # F(k') of the appendix

    def before(m):
        """lambda D - (1 + 1/q) sum F - (C + (k-1)/q) F(k), with the chord bound for the harmonic sum."""
        k, n = 3 * m, 8 * m
        total = (n * hj + gj) * (chord + F(5, 48 * m)) - (n - k) * hj
        return LAM * n - (1 + F(1, q)) * total - (C + F(k - 1, q)) * weight(k, n, k)

    # sizes: prime counts per block, s_k = sum of 2^(i+1)/i, and c(c(n_m))
    top = 24
    sieve = bytearray([1]) * 2 ** top
    sieve[0:2] = b"\x00\x00"
    for p in range(2, 2 ** (top // 2) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    count = [sum(sieve[2 ** i:2 ** (i + 1)]) for i in range(top)]
    counts = count[1] == 2 and all(count[i] * i < 2 ** (i + 1) for i in range(2, top))
    s, sizes = F(0), True
    for k in range(2, 201):
        s += F(2 ** k, k - 1)                             # s is now s_k
        if k >= 6:
            sizes = sizes and s * (k - 3) <= 2 ** (k + 1)
        if k >= 9 and k % 3 == 0:
            sizes = sizes and F(8 * k, 3) * s <= 2 ** (k + 3)
    depths = []
    for m in range(1, 5):
        k, n, number = 3 * m, 8 * m, 1
        for p in range(2, 2 ** k):
            if sieve[p]:
                power = p
                while power * p < 2 ** n:
                    power *= p
                number *= power
        depths.append(((number.bit_length() - 1).bit_length() - 1, k + 2))
    sizes = sizes and all(deep <= cap for deep, cap in depths)
    print("Part 4: fewer than 2^(i+1)/i primes in [2^i, 2^(i+1)) for 2 <= i < %d: %s" % (top, counts))
    print("  s_k <= 2^(k+1)/(k-3) for 6 <= k <= 200, (8k/3) s_k <= 2^(k+3) for 9 <= k = 3m <= 200,")
    print("  and c(c(n_m)) = %s <= 3m + 2 for m = 1..4: %s" % (", ".join(str(deep) for deep, _ in depths), sizes))

    # chord bound for the harmonic sum over [3m, 8m)
    harmonic = all(sum(F(1, x) for x in range(3 * m, 8 * m)) <= chord + F(5, 48 * m) for m in range(1, 121))
    print("  sum of 1/k' over 3m <= k' < 8m at most %s + 5/(48m) for m <= 120: %s" % (chord, harmonic))

    # the chain on actual primes, rounding against each claim
    one = 1 << shift
    w_low, w_high = [0] * top, [0] * top
    for i in range(1, top):
        for p in range(2 ** i, 2 ** (i + 1)):
            if sieve[p]:
                w_low[i] += one // p
                w_high[i] += one // p + 1
    spf = smallest_factor(2 ** 16)
    largest = [1] * 2 ** 16
    chain_ok = True
    for m in (1, 2, 3):
        k, n = 3 * m, 8 * m
        removed_high = sum(F(w_high[kk], one) * weight(k, n, kk) * kk for kk in range(k, n))
        abel = LAM * n - removed_high                     # lambda D - sum W_k' ((D-k') h_j + g_j), from below
        steps = [abel, before(m), lead * m - rest(m)]
        chain_ok = chain_ok and steps[0] > steps[1] == steps[2]
        text = "%.4f > %.4f" % (steps[0], steps[1])
        if m <= 2:
            psi_low = psi_high = 0
            h_low, h_high = [0] * (n + 1), [0] * (n + 1)  # H(2^g - 1) from below and above
            for d in range(1, 2 ** n):
                if d > 1:
                    largest[d] = max(spf[d], largest[d // spf[d]])
                g = d.bit_length()
                h_low[g] += one // d
                h_high[g] += one // d + 1
                if largest[d] < 2 ** k:
                    psi_low += one // d
                    psi_high += one // d + 1
            for g in range(1, n + 1):
                h_low[g] += h_low[g - 1]
                h_high[g] += h_high[g - 1]
            layer_high = F(h_high[n], one) - sum(F(w_low[kk] * h_low[n - kk], one * one) for kk in range(k, n))
            layer_low = F(h_low[n], one) - sum(F(w_high[kk] * h_high[n - kk], one * one) for kk in range(k, n))
            ratio, number = F(1), 1
            for p in range(2, 2 ** k):
                if sieve[p]:
                    power = p
                    while power * p < 2 ** n:
                        power *= p
                    ratio *= F(power * p - 1, power * (p - 1))
            chain_ok = chain_ok and ratio * one >= psi_high and F(psi_low, one) >= layer_high and layer_low >= abel
            text = "%.4f >= %.4f >= %.4f >= %s" % (ratio, psi_low / one, layer_high, text)
        print("  m = %d: %s" % (m, text))
    print("  sigma_1(n_m)/n_m >= Psi(8m, 3m) >= one layer >= Abel step > chord form = closed form: %s" % chain_ok)

    # constants
    final = (lead >= 3 * a and rest(first) <= F(15, 2) and F(15, 2) + 4 * a <= b
             and a * 12 - b <= 1 and 3 * first + 2 <= 13)
    print("  leading coefficient per m: %.5f >= %s; rest(%d) = %.4f <= 15/2; so sigma_1(n_m)/n_m > 7m/2 - 15/2 for m >= %d"
          % (lead, 3 * a, first, rest(first), first))
    print("  (7/6)(L-4) - 15/2 >= %s L - %s, and %s L - %s <= 1 for L <= 12: %s" % (a, b, a, b, final))
    return counts and sizes and harmonic and chain_ok and final


def two_sums(j=9, a=F(6, 5), c0=F(12), b=F(18), first=3, shift=96):
    """Part 5: k = 4s, D = 3k; one more sum is added back."""
    q, hj = 2 ** j, H_BLOCK[j]
    gj = sum(H_BLOCK[i] - hj for i in range(j))
    chord = sum(F(i + 1, i) - F(i, i + 1) for i in range(4, 12)) / 2

    def delta(k):
        return C + F(k - 1, q)

    def double_sum(k, n):
        """Delta = sum of (n+1-a-b)/(ab) over k < a < b <= n - a."""
        return sum(F(n + 1 - x - y, x * y) for x in range(k + 1, (n - 1) // 2 + 1) for y in range(x + 1, n - x + 1))

    def cells(s):
        """Tangent form of Delta: a in [is, (i+1)s), b in (is, (i+1)s], midpoints (i + 1/2)s."""
        k, n, total, valid = 4 * s, 12 * s, F(0), True
        for x in range(k + 1, (n - 1) // 2 + 1):
            cx = F((2 * (x // s) + 1) * s, 2)
            for y in range(x + 1, n - x + 1):
                cy = F((2 * ((y - 1) // s) + 1) * s, 2)
                tangent = (2 * cx - x) * (2 * cy - y) / (cx * cx * cy * cy)
                valid = valid and 2 * cx > x and 2 * cy > y and tangent * x * y <= 1
                total += (n + 1 - x - y) * tangent
        return total, valid

    def pieces(s):
        k, n = 4 * s, 12 * s
        top = (n - 3) // 2                                    # K_2
        star = C + F(top, q)
        j_up = F((k - 2) * (k - 1), 2 * (k + 2))
        b_sum_up = star * (hj * F(k * (k - 2), 4) + gj * F(k - 2, 2)) / (k * (k + 2))
        b_first = star * ((k - 2) * hj + gj) / (k + 2)
        return k, n, top, star, j_up, b_sum_up, b_first

    def closed(s, form):
        k, n, _, _, j_up, b_sum_up, b_first = pieces(s)
        single = ((1 + F(1, q)) * ((n * hj + gj) * (chord + F(1, 12 * s)) - (n - k) * hj)
                  + delta(k) * ((n - k) * hj + gj) / k)
        return (LAM * n - single + LAM * (form - delta(k) * j_up / (k + 1))
                - (1 + F(1, q)) * b_sum_up - delta(k) * b_first / k)

    # envelopes, exact, without primes
    envelopes = True
    for s in range(1, 13):
        k, n, top, star, j_up, b_sum_up, _ = pieces(s)
        form, valid = cells(s)
        j_first = sum(F(n - k - x, x) for x in range(k + 2, n - k))
        b_sum = sum(star * ((n - 2 * kk - 2) * hj + gj) / ((kk + 2) * kk) for kk in range(k, top + 1))
        envelopes = (envelopes and valid and form <= double_sum(k, n) and j_first <= j_up and b_sum <= b_sum_up
                     and sum(F(1, x) for x in range(k, n)) <= chord + F(1, 12 * s))
    print("Part 5: chord %s + 1/(12s), tangent cells, J(k) and the sum of B(k')/k' for s <= 12: %s" % (chord, envelopes))

    # sizes
    s_k, sizes = F(0), True
    for k in range(2, 201):
        s_k += F(2 ** k, k - 1)
        if k >= 12 and k % 4 == 0:
            sizes = sizes and 3 * k * s_k <= 2 ** (k + 3)
    print("  3k s_k <= 2^(k+3) for 12 <= k = 4s <= 200: %s" % sizes)

    # the expansion and the two summations by parts on actual primes
    top_bits = 24
    sieve = bytearray([1]) * 2 ** top_bits
    sieve[0:2] = b"\x00\x00"
    for p in range(2, 2 ** (top_bits // 2) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    one = 1 << shift
    w_low, w_high = [0] * top_bits, [0] * top_bits
    for i in range(1, top_bits):
        for p in range(2 ** i, 2 ** (i + 1)):
            if sieve[p]:
                w_low[i] += one // p
                w_high[i] += one // p + 1
    wl = [F(v, one) for v in w_low]
    wh = [F(v, one) for v in w_high]
    spf = smallest_factor(2 ** 15)
    largest = [1] * 2 ** 15
    h_low, h_high = [0] * 16, [0] * 16                    # H(2^g - 1) from below and above
    for d in range(1, 2 ** 15):
        if d > 1:
            largest[d] = max(spf[d], largest[d // spf[d]])
        g = d.bit_length()
        h_low[g] += one // d
        h_high[g] += one // d + 1
    for g in range(1, 16):
        h_low[g] += h_low[g - 1]
        h_high[g] += h_high[g - 1]
    expansion, shown = True, []
    for k, n in ((3, 9), (3, 12), (4, 12), (4, 15), (5, 15)):
        psi_low = sum(one // d for d in range(1, 2 ** n) if largest[d] < 2 ** k)
        x1_low = sum(wl[kk] * F(h_low[n - kk], one) for kk in range(k, n))
        x2_high = sum(wh[kk] * sum(wh[ka] * F(h_high[n - kk - ka - 1], one) for ka in range(kk + 1, n - kk - 1))
                      for kk in range(k, (n - 3) // 2 + 1))
        upper = F(h_high[n], one) - x1_low + x2_high
        expansion = expansion and F(psi_low, one) >= upper
        shown.append("%.4f >= %.4f" % (psi_low / one, upper))
    print("  Psi(n, k) >= S(n) - single sum + double sum for (k, n) = (3,9), (3,12), (4,12), (4,15), (5,15): %s" % expansion)
    print("    " + ", ".join(shown))
    parts_ok = True
    for s in (1, 2):
        k, n, top, star, j_up, b_sum_up, b_first = pieces(s)
        single_high = sum(wh[kk] * ((n - kk) * hj + gj) for kk in range(k, n))
        single_bound = ((1 + F(1, q)) * ((n * hj + gj) * (chord + F(1, 12 * s)) - (n - k) * hj)
                        + delta(k) * ((n - k) * hj + gj) / k)
        double_low = sum(wl[kk] * sum(wl[ka] * LAM * (n - kk - ka - 1) for ka in range(kk + 1, n - kk - 1))
                         for kk in range(k, top + 1))
        double_bound = (LAM * (cells(s)[0] - delta(k) * j_up / (k + 1))
                        - (1 + F(1, q)) * b_sum_up - delta(k) * b_first / k)
        parts_ok = parts_ok and single_high < single_bound and double_low > double_bound
        print("  s = %d: single sum %.4f < %.4f, double sum %.4f > %.4f" % (s, single_high, single_bound, double_low, double_bound))

    # the polynomial s^4 (4s+1)(4s+2) (LB(s) - a 4s + c0) has degree at most 7
    values = []
    for s in range(first, first + 10):
        values.append(s ** 4 * (4 * s + 1) * (4 * s + 2) * (closed(s, cells(s)[0]) - a * 4 * s + c0))
    diffs = [values]
    for _ in range(9):
        diffs.append([y - x for x, y in zip(diffs[-1], diffs[-1][1:])])
    positive = all(row[0] >= 0 for row in diffs[:8]) and diffs[0][0] > 0 and diffs[8] == [0, 0] and diffs[9] == [0]
    slope = (closed(400, cells(400)[0]) - closed(399, cells(399)[0])) / 4
    least = min(closed(s, cells(s)[0]) - a * 4 * s for s in range(first, first + 10))
    print("  Lambda(s) > %s (4s) - %s for every s >= %d: %s" % (a, c0, first, positive))
    print("    slope of Lambda per k near k = 1600: %.5f; least Lambda(s) - %s (4s) for %d <= s <= %d: %.4f"
          % (slope, a, first, first + 9, least))
    final = a * 5 + c0 <= b and a * 15 - b <= 1 and 4 * first + 2 <= 16
    print("  (6/5)(L-5) - %s >= %s L - %s, and %s L - %s <= 1 for L <= 15: %s" % (c0, a, b, a, b, final))
    return envelopes and sizes and expansion and parts_ok and positive and final


def truncated_exp(s, top):
    acc = term = F(1)
    for m in range(1, top + 1):
        term = term * s / m
        acc += term
    return acc


def harmonic_exponential(j=20, depth=20, theta=F(17, 2), first=512, top=96, shift=256,
                         a_low=F(2469, 2000), b_low=F(33), a_high=F(6173, 5000), b_high=F(57),
                         family=range(8, 17)):
    one = 1 << shift

    def down(v):
        return F((v.numerator << shift) // v.denominator, one)

    def up(v):
        return F(-((-v.numerator << shift) // v.denominator), one)

    def reciprocal_sum(a, b, high):
        if high:
            return F(sum(-((-one) // d) for d in range(a, b)), one)
        return F(sum(one // d for d in range(a, b)), one)

    def constants(big_j, n1):
        h_low = reciprocal_sum(2 ** big_j, 2 ** (big_j + 1), False)
        h_high = reciprocal_sum(2 ** big_j, 2 ** (big_j + 1), True)
        g_high = reciprocal_sum(1, 2 ** big_j, True) - big_j * h_low
        lam = h_low - F(1, 2 ** (big_j + 1))
        low = reciprocal_sum(1, n1 + 1, False)
        high = reciprocal_sum(1, n1 + 1, True)
        acc = term = F(1)
        for m in range(1, top + 1):
            term = down(term * low / m)
            acc += term
        gamma_low = down(acc / (n1 + 1))
        acc = term = F(1)
        for m in range(1, top + 1):
            term = up(term * high / m)
            acc += term
        term = up(term * high / (top + 1))
        gamma_high = up((acc + up(term * (top + 2) / (top + 2 - high))) / n1)
        return h_high, g_high, lam, gamma_low, gamma_high

    def slopes(big_q, th, k0, h, g, lam, gamma_low, gamma_high):
        base = F(k0) / (k0 + th)
        kappa = base ** k0
        rho = base ** (k0 - 1) / th
        a = th / big_q
        c1 = C_SUM * th / (1 - a)
        c2 = c1 * k0 / (k0 - c1)
        pref = gamma_high / ((1 - rho) * (1 - a))
        upper = (pref * h, pref * (g * th + h * c2 + g * th * c2 / k0))
        tau = (1 + F(1, big_q)) * rho + kappa / big_q
        ratio = F(big_q, big_q + 1)
        brackets = (ratio - th / k0, 1 - tau - C * kappa / k0, 1 - C_SQUARE * th ** 2 / (2 * k0 * k0), 1 - 2 * th / k0)
        lead = ratio * (1 - tau)
        rest = th * (1 - tau) + ratio * C * kappa + lead * (C_SQUARE * th ** 2 / (2 * k0) + 2 * th)
        lower = (lam * gamma_low * lead, lam * gamma_low * rest)
        valid = 0 < a < 1 and 0 < rho < 1 and c1 < k0 and k0 >= 3 and all(v > 0 for v in brackets)
        return upper, lower, valid, rho, kappa

    # finite facts about the truncated exponential E_M
    facts = True
    for a, b in ((F(0), F(3)), (F(1, 3), F(5, 2)), (F(7, 4), F(7, 4)), (F(4), F(1, 9))):
        for m in range(0, 7):
            for n in range(0, 7):
                facts = facts and truncated_exp(a, m) * truncated_exp(b, n) <= truncated_exp(a + b, m + n)
            facts = facts and truncated_exp(a + b, m) <= truncated_exp(a, m) * truncated_exp(b, m)
    for n in range(1, 7):
        series = [F(0)] + [F(1, k) for k in range(1, n + 1)]
        for m in range(0, 8):
            total = [F(1)] + [F(0)] * (n * m)
            power = [F(1)]
            fact = 1
            for i in range(1, m + 1):
                nxt = [F(0)] * (len(power) + n)
                for d, cf in enumerate(power):
                    for k in range(1, n + 1):
                        nxt[d + k] += cf * series[k]
                power = nxt
                fact *= i
                for d, cf in enumerate(power):
                    total[d] += cf / fact
            facts = facts and all(0 <= cf <= 1 for cf in total) and all(total[d] == 1 for d in range(min(m, n) + 1))
    harmonic = [F(0)]
    for k in range(1, 34):
        harmonic.append(harmonic[-1] + F(1, k))
    for n in range(1, 32):
        for m in range(0, 12):
            facts = facts and truncated_exp(F(1, n + 1), m) <= F(n + 1, n)
            facts = facts and truncated_exp(harmonic[n + 1], m) * n <= truncated_exp(harmonic[n], m) * (n + 1)
            facts = facts and truncated_exp(harmonic[n + 1], m + 1) * (n + 1) >= truncated_exp(harmonic[n], m) * (n + 2)
    print("Part 6: E_M(a) E_N(b) <= E_(M+N)(a+b), E_M(a+b) <= E_M(a) E_M(b), the coefficients of E_M(l_n(x)),")
    print("  and the two monotone ratios of E_M(H_n), on small exact cases: %s" % facts)

    # the sum of (c(d)+1)^2/(d-1)^2 over all integers d >= 2, by dyadic blocks; blocks i >= 10 telescope
    square = 4 * (1 + F(1, 4)) + sum((i + 1) ** 2 * sum(F(1, (d - 1) ** 2) for d in range(2 ** i, 2 ** (i + 1)))
                                     for i in range(2, 10))
    square_ok = (square + F(9 * 9 + 6 * 9 + 11, 2 ** 9) < C_SQUARE
                 and all(F((i + 1) ** 2, 2 ** i) == F((i - 1) ** 2 + 6 * (i - 1) + 11, 2 ** (i - 1)) - F(i * i + 6 * i + 11, 2 ** i)
                         and 3 * 2 ** i <= 2 ** (2 * i - 1) + 2 for i in range(10, 60)))
    print("  sum of (c(d)+1)^2/(d-1)^2 over all integers d >= 2 is below %s: %s (at most %.4f)"
          % (C_SQUARE, square_ok, square + F(146, 512)))

    # the chain on actual primes, small q and K, exact rationals
    limit = 2 ** 11
    spf = smallest_factor(limit)
    primes = [p for p in range(2, limit) if spf[p] == p]
    chain_ok = True
    for small_j in (1, 2):
        q = 2 ** small_j
        hs, gs, lams, gl, gh = constants(small_j, q)
        weight = {p: (p ** q - 1).bit_length() for p in primes}
        for k in range(1, 10):
            big_b = sum(F(weight[p], q * (p - 1)) for p in primes if p < 2 ** (k + 1))
            chain_ok = chain_ok and k - 1 < big_b < (1 + F(1, q)) * k + C_SUM
        for k in (3, 5, 8):
            small = [p for p in primes if p < 2 ** k]
            product = F(1)
            for p in small:
                product *= F(p, p - 1)
            for th in (F(3, 4), F(1), F(5, 2)):
                y = 1 - th / (q * k)
                x = y ** q
                x1 = y ** (q + 1)
                z = F(1)
                for p in small:
                    z /= 1 - y ** weight[p] / p
                ys = [(1 - y ** weight[p]) / (p - 1) for p in small]
                s1 = sum(ys)
                s2 = sum(v * v for v in ys)
                euler = F(1)
                for v in ys:
                    euler *= 1 + v
                t_up = sum((1 - x ** i) / i for i in range(1, k))
                t_low = sum((1 - x ** i) / i for i in range(3, k + 1))
                rho = x ** k / (k * (1 - x))
                v = (1 - x) + (1 - x * x) / 2
                tau = (1 + F(1, q)) * rho + (C + F(k - 1, q)) * x ** k / k
                tail = sum(y ** ((p ** q - 1).bit_length()) / p for p in primes if p >= 2 ** k)
                count = len(small)
                e_u = truncated_exp(t_up, count)
                e_l = truncated_exp(sum(x ** i / i for i in range(1, k + 1)), k)
                e_h = truncated_exp(harmonic[k - 1] + rho, count + k)
                steps = [th / (k + th) <= 1 - x <= th / k,
                         e_u * (1 - x ** (k + 1)) / (1 - x) <= e_u * e_l <= e_h,
                         rho >= 1 or e_h <= gh * k / (1 - rho),
                         product == z * euler,
                         z <= gs + hs / (1 - x),
                         t_low <= s1 <= (1 + F(1, q)) * t_up + C_SUM * (1 - x),
                         s2 <= C_SQUARE * (1 - x) ** 2,
                         (1 - s2 / 2) * truncated_exp(s1, 30) <= euler <= up(truncated_exp(up(s1), count)),
                         t_up <= th,
                         truncated_exp(up(t_up), count) * (1 - rho) <= gh * k * (1 - x),
                         truncated_exp(down(t_low), 30) >= truncated_exp(harmonic[k], 30) * (1 - x) * (1 - v),
                         truncated_exp(harmonic[k], top) >= gl * k,
                         tail <= tau,
                         tau >= 1 or z >= lams * x1 / (1 - x1) * (1 - tau),
                         (1 - x) * x1 / (1 - x1) >= F(q, q + 1) - th / k]
                den = (1 - rho) * (1 - th / q - C_SUM * th / k)
                if den > 0:
                    steps.append(product <= gh * (hs * k + gs * th) / den)
                if tau < 1 and v < 1 and s2 < 2:
                    steps.append(product >= lams * gl * k * ((1 - x) * x1 / (1 - x1)) * (1 - tau)
                                 * (1 - C_SQUARE * (1 - x) ** 2 / 2) * (1 - v))
                brackets = (F(q, q + 1) - th / k, 1 - tau, 1 - C_SQUARE * th ** 2 / (2 * k * k), 1 - 2 * th / k)
                if all(b > 0 for b in brackets):
                    steps.append(product >= lams * gl * k * brackets[0] * brackets[1] * brackets[2] * brackets[3])
                chain_ok = chain_ok and all(steps)
    print("  k - 1 < mu_k < (1 + 1/q) k + %s for k <= 9 and every step of both chains on actual primes" % C_SUM)
    print("    for q = 2, 4, K = 3, 5, 8, theta = 3/4, 1, 5/2: %s" % chain_ok)

    # the stated parameters
    q = 2 ** j
    h, g, lam, gamma_low, gamma_high = constants(depth, 2 ** depth)
    (au, bu), (al, bl), valid, rho0, kappa0 = slopes(q, theta, first, h, g, lam, gamma_low, gamma_high)
    stated = (valid and a_low <= al and bl <= b_low and au <= a_high and bu <= b_high
              and F(1781071, 10 ** 6) < gamma_low and gamma_high < F(1781074, 10 ** 6)
              and F(123451, 10 ** 5) < al and bl < F(326, 10) and au < F(123459, 10 ** 5) and bu < F(566, 10))
    print("  q = 2^%d, theta = %s, K >= %d: %.7f K - %.2f < P_K < %.7f K + %.2f" % (j, theta, first, al, bl, au, bu))
    print("    Gamma- = %.9f, Gamma+ = %.9f, lambda_J = %.9f, h_J = %.9f; within %s K - %s and %s K + %s: %s"
          % (gamma_low, gamma_high, lam, h, a_low, b_low, a_high, b_high, stated))

    # the closed forms against the K-dependent bounds, directed rounding
    uniform = True
    for k in (first, first + 1, first + 37, 2 * first, 5 * first + 3, 40 * first, 300 * first + 11):
        y = 1 - theta / (q * k)
        x_low = x_high = y
        for _ in range(j):
            x_low = down(x_low * x_low)
            x_high = up(x_high * x_high)
        p_low = p_high = F(1)
        t_high = F(0)
        for i in range(1, k):
            p_low = down(p_low * x_low)
            p_high = up(p_high * x_high)
            t_high += up((1 - p_low) / i)
        p_low = down(p_low * x_low)
        p_high = up(p_high * x_high)                      # x^K
        rho = up(p_high / (k * (1 - x_high)))
        den = (1 - rho) * (1 - theta / q - C_SUM * theta / k)
        upper_k = gamma_high * (h * k + g * theta) / den
        tau = up((1 + F(1, q)) * rho + (C + F(k - 1, q)) * p_high / k)
        brackets = (F(q, q + 1) - theta / k, 1 - tau, 1 - C_SQUARE * theta ** 2 / (2 * k * k), 1 - 2 * theta / k)
        lower_k = lam * gamma_low * k * brackets[0] * brackets[1] * brackets[2] * brackets[3]
        uniform = (uniform and den > 0 and t_high <= theta and rho <= rho0 and p_high <= kappa0
                   and theta / (k + theta) <= 1 - x_high and 1 - x_low <= theta / k
                   and upper_k <= au * k + bu and all(b > 0 for b in brackets) and lower_k >= al * k - bl)
    print("  the final bounds of the upper-side and lower-side steps lie inside the stated lines for seven K >= %d: %s"
          % (first, uniform))

    # the same closed forms with theta = 2 and K >= 16, against the actual P_K for 16 <= K <= 22
    (eu, ebu), (el, ebl), ok, _, _ = slopes(q, F(2), 16, h, g, lam, gamma_low, gamma_high)
    sieve = bytearray([1]) * 2 ** 22
    sieve[0] = sieve[1] = 0
    for p in range(2, 2 ** 11):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    low = high = one
    actual = ok
    for k in range(1, 23):
        for p in range(2 ** (k - 1) if k > 1 else 2, 2 ** k):
            if sieve[p]:
                low = low * p // (p - 1)
                high = -((-high * p) // (p - 1))
        if k >= 16:
            actual = actual and el * k - ebl < F(low, one) and F(high, one) < eu * k + ebu
    print("  theta = 2, K >= 16: %.4f K - %.2f < P_K < %.4f K + %.2f holds for the actual P_K, 16 <= K <= 22: %s (P_22 = %.4f)"
          % (el, ebl, eu, ebu, actual, low / one))

    # the family q = n_1 = K_0 = 2^j, J = theta = j
    fam = True
    rows = []
    for jj in family:
        qq = 2 ** jj
        consts = constants(jj, qq)
        (fu, fbu), (fl, fbl), ok, _, _ = slopes(qq, F(jj), qq, *consts)
        fam = fam and ok and fl < fu and fu - fl < F(2 * (jj + 3), qq)
        rows.append("%d: %.6f, %.6f" % (jj, fl, fu))
    print("  family q = n_1 = K_0 = 2^j, J = theta = j for %d <= j <= %d: the conditions hold and a+ - a- < 2 (j+3)/2^j: %s"
          % (family[0], family[-1], fam))
    print("    j: a-, a+   " + "; ".join(rows[::4]))
    return facts and square_ok and chain_ok and stated and uniform and actual and fam

def ratio_transfer(top_k=22, exact_k=10, shift=128, a_low=F(2469, 2000), a_high=F(6173, 5000), b_low=F(8), b_high=F(9),
                   c_low=F(11), c_high=F(12), first=29, modulus=F(10), modulus_from=50, slope_cap=F(67, 50),
                   family_high=F(10), class_from=40, far=2000, split_k=12, split_top=40):
    one = 1 << shift
    sieve = bytearray([1]) * 2 ** top_k
    sieve[0] = sieve[1] = 0
    for p in range(2, 2 ** ((top_k + 1) // 2)):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(sieve[p * p::p]))
    # per block [2^k, 2^(k+1)): sums of 1/(p-1), of 1/(p-1)^2 and products of p/(p-1), rounded both ways
    sum_low, sum_high, square_high, prod_low, prod_high = {}, {}, {}, {}, {}
    for k in range(1, top_k):
        sl = sh = s2 = 0
        pl = ph = one
        for p in range(2 ** k, 2 ** (k + 1)):
            if sieve[p]:
                sl += one // (p - 1)
                sh -= (-one) // (p - 1)
                s2 -= (-one) // ((p - 1) ** 2)
                pl = pl * p // (p - 1)
                ph = -((-ph * p) // (p - 1))
        sum_low[k], sum_high[k], square_high[k] = F(sl, one), F(sh, one), F(s2, one)
        prod_low[k], prod_high[k] = F(pl, one), F(ph, one)
    harmonic = [F(0)]
    for k in range(1, far + 3):
        harmonic.append(harmonic[-1] + F(1, k))
    width = 1 + C

    def eps(k):
        return F(1, 2 ** k)

    def reach(k):                                        # Theta_K
        return F((k + 1) ** 2) / ((k + 1 - C) * (1 - eps(k)))

    # the two displayed two-sided bounds on the actual primes
    sums = prods = True
    slack = [F(99), F(99), F(99), F(99)]
    for k in range(2, top_k):
        s_low = s_high = square = F(0)
        d_low = d_high = F(1)
        for kk in range(k + 1, top_k + 1):
            s_low += sum_low[kk - 1]
            s_high += sum_high[kk - 1]
            square += square_high[kk - 1]
            d_low *= prod_low[kk - 1]
            d_high *= prod_high[kk - 1]
            left = harmonic[kk] - harmonic[k] - C / (k + 1)
            right = harmonic[kk - 1] - harmonic[k - 1] + C / k
            sums = sums and left <= s_low and s_high <= right and square < F(1, 2 ** k - 2) <= 2 * eps(k)
            slack[0], slack[1] = min(slack[0], (s_low - left) * (k + 1)), min(slack[1], (right - s_high) * k)
            if k >= 6:
                left = F(kk + 1, k + 1) * (1 - C / (k + 1)) * (1 - eps(k))
                right = F(kk - 1, k - 1) / (1 - C / k)
                prods = prods and left <= d_low and d_high <= right
                slack[2], slack[3] = min(slack[2], d_low / left), min(slack[3], right / d_high)
    print("Part 7: H_K' - H_K - c/(K+1) <= T <= H_(K'-1) - H_(K-1) + c/K on the primes below 2^%d, 2 <= K < K' <= %d: %s"
          % (top_k, top_k, sums))
    narrow = min(slack[0], slack[1]) >= C - F(3, 10)
    print("    (least slack, as a multiple of 1/(K+1) and of 1/K: %.3f, %.3f, against c = %.3f; with c replaced by 3/10: %s)"
          % (slack[0], slack[1], C, narrow))
    print("  (K'+1)/(K+1) (1 - c/(K+1)) (1 - 2^(-K)) <= P_K'/P_K <= (K'-1)/(K-1) / (1 - c/K), 6 <= K < K' <= %d: %s"
          % (top_k, prods))
    print("    (least quotient of the two sides of each: %.4f, %.4f)" % (slack[2], slack[3]))

    # every intermediate inequality in exact rationals
    primes = [p for p in range(2, 2 ** exact_k) if sieve[p]]
    steps = True
    for q in (2, 4):
        weight = {p: F((p ** q - 1).bit_length(), q) for p in primes}
        mu = [F(0)]
        for k in range(1, exact_k):
            here = [p for p in primes if 2 ** k <= p < 2 ** (k + 1)]
            mu.append(mu[-1] + sum(weight[p] / (p - 1) for p in here))
            steps = steps and k - 1 < mu[k] < (1 + F(1, q)) * k + C_SUM and all(k <= weight[p] <= k + 1 for p in here)
        for k in range(2, exact_k):
            delta = C + F(k - 1, q)
            for kk in range(k + 1, exact_k + 1):
                total = sum(F(1, p - 1) for p in primes if 2 ** k <= p < 2 ** kk)
                above = sum((mu[i] - mu[i - 1]) / i for i in range(k, kk))
                below = sum((mu[i] - mu[i - 1]) / (i + 1) for i in range(k, kk))
                steps = (steps and below <= total <= above
                         and above < (1 + F(1, q)) * (harmonic[kk - 1] - harmonic[k - 1]) + delta / k
                         and below > harmonic[kk] - harmonic[k] - delta / (k + 1))
    for k in range(2, exact_k):
        for kk in range(k + 1, exact_k + 1):
            part = [p for p in primes if 2 ** k <= p < 2 ** kk]
            total = sum(F(1, p - 1) for p in part)
            square = sum(F(1, (p - 1) ** 2) for p in part)
            quotient = F(1)
            for p in part:
                quotient *= F(p, p - 1)
            m = kk - k
            span = harmonic[kk] - harmonic[k]
            steps = (steps and square < F(1, 2 ** k - 2)
                     and (1 - square / 2) * truncated_exp(total, m) <= quotient <= truncated_exp(total, len(part))
                     and F(kk + 1, k + 1) <= truncated_exp(span, m))
            if k >= 6:
                c_up, c_down = C / k, C / (k + 1)
                steps = steps and (truncated_exp(harmonic[kk - 1] - harmonic[k - 1] + c_up, len(part))
                                   <= F(kk - 1, k - 1) / (1 - c_up))
                if span >= c_down:
                    steps = steps and truncated_exp(span - c_down, m) >= (1 - c_down) * truncated_exp(span, m)
                else:
                    steps = steps and F(kk + 1, k + 1) * (1 - c_down) < 1
    # the splitting of E_M(G) on the lower side involves no primes; both of its cases must occur
    cases = set()
    for k in range(6, split_k + 1):
        c_down = C / (k + 1)
        for kk in range(k + 1, split_top + 1):
            m, span = kk - k, harmonic[kk] - harmonic[k]
            cases.add(span >= c_down)
            if span >= c_down:
                steps = steps and (truncated_exp(span, m) <= truncated_exp(span - c_down, m) * truncated_exp(c_down, m)
                                   and truncated_exp(c_down, m) * (1 - c_down) <= 1
                                   and truncated_exp(span - c_down, m) >= (1 - c_down) * truncated_exp(span, m))
            else:
                steps = steps and F(kk + 1, k + 1) <= truncated_exp(span, m) and truncated_exp(span, m) * (1 - span) <= 1
    steps = steps and cases == {True, False}
    print("  each intermediate inequality in exact rationals, q = 2, 4, primes below 2^%d; the splitting of E_M(G)"
          " for 6 <= K <= %d, K' <= %d, both cases met: %s" % (exact_k, split_k, split_top, steps))

    # every K: a- (K-1)(1 - c/K) <= P_K <= a+ R_K, and the two lines
    p_low, p_high = {1: F(1)}, {1: F(1)}
    for k in range(2, top_k + 1):
        p_low[k], p_high[k] = p_low[k - 1] * prod_low[k - 1], p_high[k - 1] * prod_high[k - 1]
    actual = all(a_low * k - b_low < p_low[k] and p_high[k] < a_high * k + b_high for k in range(1, top_k + 1))
    actual = actual and all(a_low * (k - 1) * (1 - C / k) <= p_low[k] and p_high[k] <= a_high * reach(k)
                            for k in range(6, top_k + 1))
    lines = (a_low * width <= b_low and a_low * 6 < b_low + 1 and top_k >= 15
             and a_high * reach(first) < a_high * first + b_high
             and not a_high * reach(first - 1) < a_high * (first - 1) + b_high
             and all(reach(k) - k == (width + C * C / (k + 1 - C) + k * eps(k)) / (1 - eps(k)) for k in range(5, far))
             and all(reach(k + 1) - (k + 1) < reach(k) - k for k in range(5, far))
             and all(F(5, 4) * k + 8 <= a_high * k + b_high for k in range(16, first)))
    print("  %s (K-1)(1 - c/K) <= P_K <= %s Theta_K for 6 <= K <= %d, and %s K - %s < P_K < %s K + %s for K <= %d,"
          % (a_low, a_high, top_k, a_low, b_low, a_high, b_high, top_k))
    print("    on the actual primes: %s; the closed forms give the two lines from K = %d on: %s (P_%d = %.4f)"
          % (actual, first, lines, top_k, p_low[top_k]))

    # from P_K to sigma_1(n)/n
    spare = 2 * a_high + b_high
    upper_from = next((l for l in range(3, far) if spare + spare / (l - 1) < c_high), far)
    upper_l = (all((a_high * (l + 1) + b_high) * F(l, l - 1) < a_high * l + c_high for l in range(upper_from, far))
               and all(F(5, 4) * l + 11 <= a_high * l + c_high for l in range(2, upper_from)))
    lower_from = 10
    lower_l = (all(a_high * (l - 2) + b_high <= 2 * l for l in (lower_from, far))
               and 2 * a_low + b_low + F(2 * lower_from, 2 ** (lower_from - 1)) < c_low
               and all(F(2 * (l + 1), 2 ** l) < F(2 * l, 2 ** (l - 1)) for l in range(2, far))
               and all(a_low * l - c_low < 1 for l in range(2, lower_from)))
    for k in (6, 7, 8, 9):
        small = [p for p in primes if p < 2 ** k]
        n = 1
        ratio = product = F(1)
        for p in small:
            e = 0
            while p ** (e + 1) < 2 ** (2 * k):
                e += 1
            n *= p ** e
            ratio *= F(p ** (e + 1) - 1, p ** e * (p - 1))
            product *= F(p, p - 1)
        depth_n = (n.bit_length() - 1).bit_length() - 1
        lower_l = (lower_l and depth_n <= k + 2 and ratio >= product * (1 - F(1, 2 ** (k + 1)))
                   and len(small) <= 2 ** (k - 1) and 4 * k <= 8 * (k - 3))
    cross = next((l for l in range(2, far) if a_high * l + c_high < F(5, 4) * l + 11), far)
    above = all(a_low * l - c_low > max(F(6, 5) * l - 18, F(7, 6) * l - 13) for l in (0, far))
    print("  sigma_1(n)/n < %s L + %s for n >= 16 (directly for L >= %d), and some n on every L with sigma_1(n)/n > %s L - %s: %s"
          % (a_high, c_high, upper_from, a_low, c_low, upper_l and lower_l))
    print("    the upper line is below (5/4) L + 11 from L = %d on; the lower line is above (6/5) L - 18 and (7/6) L - 13: %s"
          % (cross, above))

    # the quotients P_K/K
    def rho_up(k):
        return F(k * k) / ((k - 1) * (k - C))

    def rho_down(k):
        return F(k * (k + 1 - C)) * (1 - eps(k)) / (k + 1) ** 2

    cauchy = (all(max(rho_up(k) - 1, 1 - rho_down(k)) < width / (k - width) for k in range(7, far))
              and a_high * width < modulus and (b_high + modulus) * width < (modulus - a_high * width) * modulus_from
              and not (a_high + b_high / (modulus_from - 1)) * width / (modulus_from - 1 - width) < modulus / (modulus_from - 1))
    largest = F(0)
    for k in range(7, top_k):
        for kk in range(k + 1, top_k + 1):
            cauchy = (cauchy and rho_down(k) <= p_low[kk] * k / (p_high[k] * kk)
                      and p_high[kk] * k / (p_low[k] * kk) <= rho_up(k))
            gap = max(p_high[kk] / kk - p_low[k] / k, p_high[k] / k - p_low[kk] / kk)
            cauchy = cauchy and gap < p_low[k] / k * width / (k - width)
            largest = max(largest, gap * k)
    print("  |P_K'/K' - P_K/K| < (P_K/K) (1+c)/(K-1-c) for K' > K >= 7, hence below %s/K for K >= %d: %s"
          % (modulus, modulus_from, cauchy))
    print("    (largest K |P_K'/K' - P_K/K| for 7 <= K < K' <= %d: %.3f)" % (top_k, largest))

    # every slope pair, and the description of the admissible slopes
    # (1+x)^2 (1+x/100) <= (1 + 3.41 x)(1-x)(1-11x/64)(1-x/5) for 0 <= x <= 1/256: coefficients of the difference
    def times(u, v):
        out = [F(0)] * (len(u) + len(v) - 1)
        for i, cu in enumerate(u):
            for k, cv in enumerate(v):
                out[i + k] += cu * cv
        return out

    top_poly = times(times([F(1), F(1)], [F(1), F(1)]), [F(1), F(1, 100)])
    low_poly = times(times(times([F(1), F(341, 100)], [F(1), F(-1)]), [F(1), F(-11, 64)]), [F(1), F(-1, 5)])
    diff = [low_poly[i] - (top_poly[i] if i < len(top_poly) else 0) for i in range(len(low_poly))]
    fam = (diff[0] == 0 and diff[1] > sum(abs(cf) * F(1, 256) ** (i - 1) for i, cf in enumerate(diff) if i >= 2)
           and F(341, 100) * (1 + F(32, 31) * F(1, 32)) <= F(36, 10) and F(32, 31) <= F(104, 100)
           and F(5, 4) * (1 + (F(104, 100) * 8 + F(36, 10)) / 256) < slope_cap
           and F(5, 4) * width <= b_low and slope_cap * reach(first) < slope_cap * first + family_high)
    spread = [reach(l + 1) * F(l, l - 1) - l for l in range(class_from, far)]
    cls = (F(5, 4) * spread[0] <= c_high and all(spread[i + 1] < spread[i] for i in range(len(spread) - 1))
           and (F(5, 4) - a_low) * (class_from - 1) + 11 <= c_high and 11 < c_high)
    print("  a- K - %s < P_K < a+ K + %s for K >= %d whenever a- <= 5/4 and a+ <= %s: %s"
          % (b_low, family_high, first, slope_cap, fam))
    print("  a slope a < 5/4 with P_K <= a Theta_K for every K >= 6 has sigma_1(n)/n < a L + %s for n >= 16: %s" % (c_high, cls))
    return (sums and narrow and prods and steps and actual and lines and upper_l and lower_l and above and cauchy
            and fam and cls)


if __name__ == "__main__":
    first = mertens()
    print("Part 2: the eight quantities of the chain, left to right")
    runs = [chain(*args) for args in ((3, 2, 4), (3, 2, 5), (3, 3, 6), (4, 2, 5), (4, 3, 7), (5, 2, 6), (5, 3, 8))]
    second = all(ok for ok, _ in runs)
    ratio, where = min(tight for _, tight in runs)
    print("  smallest ratio between neighbours: %.5f at step %d" % (ratio, where + 1))
    second = second_layer_on_primes() and second
    third = constants()
    fourth = lower_side()
    fifth = two_sums()
    sixth = harmonic_exponential()
    seventh = ratio_transfer()
    print("RESULT:", "as stated" if first and second and third and fourth and fifth and sixth and seventh
          else "NOT as stated")
