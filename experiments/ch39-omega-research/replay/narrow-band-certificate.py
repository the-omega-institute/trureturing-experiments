"""Checks for the narrow band and the fine-depth ratio of Appendix C.13.4.

Notation of the text.  q is a positive integer; for a prime p, m_p is the least integer with
p^q <= 2^(m_p), w(p) = m_p / q, and Upsilon_M is the sum of w(p)/(p-1) over the primes with
p^q <= 2^M.  The text proves, for every q >= 1 and every integer M >= 7 q,
    M/q - 261/250  <=  Upsilon_M  <=  (1 + 1/q) M/q - 283/500,
by reducing it to  log2(N+1) - 261/250 <= S(N) <= log2(N) - 283/500  for every integer N >= 2^7,
S(N) = sum of log2(p)/(p-1) over the primes p <= N.  The proof uses a staircase
H(z) = sum_m rho_m floor(m z) with 36 coefficients rho_m = R_m / 2^34; the integers R_m of the
lower and of the upper staircase are listed below.  varsigma = 239/500 is the width of the band.

Part 1 (staircase, exact).  For both coefficient lists: sum_m m rho_m = 36; at every reduced
fraction z_i = a/m in [1/36, 1) with m <= 36 (there are 395), H(z_i) <= 36 z_i for the lower list
and H(z_i) >= 36 z_(i+1) for the upper list, where z_(i+1) is the next such fraction or 1.

Part 2 (constants and the tail N >= 2^26).  B+ = sum_(i<=16) 1/i! + 18/(17 17!) and
B- = sum_(i<=16) (1/i!) prod_(j<i) (1 - j/10^7); it checks log2(B+) <= varpi+ = 189097/131072 and
log2(B-) >= varpi- = 756387/524288.  With a_m = m/36, N = -sum of the negative rho_m a_m and
C = sum |rho_m| it forms
    eta- = sum rho_m a_m log2 a_m - varpi+ - (varpi+ - varpi-) N          (lower list),
    eta+ = sum rho_m a_m log2 a_m - varpi- + (varpi+ - varpi-) N          (upper list),
    E- = (27 C + 2 varpi+ C + varpi+) / 2^26,
    E+ = (27 C + 2 varpi+ C) / 2^26 + 27 / (2^13 6) + 8 / 2^13 + 2 / (2^26 - 1),
and checks -261/250 <= eta- - E- and -283/500 >= eta+ + 2/36 + E+.

Part 3 (finite range 2^7 <= N < 2^26).  S is constant between consecutive primes, so on each
stretch the largest S(N) - log2(N) is at its left end and the least S(N) - log2(N+1) at its right
end.  It checks both inequalities on every stretch and counts the stretches.

Part 4 (the ratio at fine depth).  With P_K = prod_(p < 2^K) p/(p-1),
T = sum of 1/(p-1) over 2^K <= p < 2^K', G = H_(qK') - H_(qK) (harmonic numbers) and
s = (q varsigma + K)/(q K + 1), on the real primes it checks, for q = 1, 2, 3, 4, 8 and
7 <= K < K' <= 11, the two steps at finite q:
    G - s <= T <= (1 + 1/q) G + s                                              (exact),
    (1 - 2^-K)(1 - s)(q K' + 1)/(q K + 1) <= P_K'/P_K <= (1/(1 - s)) prod_m m/(m - 1 - 1/q),
the product over m = qK + 1, ..., qK'; and, for 7 <= K < K' <= 22, the two ends
    (1 - varsigma/K)(1 - 2^-K) <= K P_K' / (K' P_K) <= 1/(1 - varsigma/K).
Each of the three families is counted.  It checks that
f(K) = ((6173/5000) K + 9)(varsigma/(K - varsigma) + 2^-K) satisfies f(12) <= 1 and f(466) <= 3/5,
that f(11) > 1 and f(465) > 3/5, and compares consecutive values of f up to K = 2000 (the text
shows that f decreases).  It evaluates Upsilon_M directly for q = 1, 2, 3, 8 and 7 q <= M <= 20 q
and checks the band there.  It also checks, exactly, that the upper side of the band fails at
q = 474, M = 2934, where 6 q <= M < 7 q.

Every quantity of Part 1 is an exact rational.  Elsewhere real numbers are Arb balls and
comparisons use only certain outcomes.  Run with Python and python-flint 0.9.0:
    python narrow-band-certificate.py"""
from fractions import Fraction as F
from itertools import compress
from math import factorial, floor, isqrt

from flint import arb, ctx

L = 36
DEN = 1 << 34
LOWER = [
    7117635347, 7216053133, -1577033791, 3259640390, -243857654, 2541116183, -3849501876,
    -9380112905, 1703794589, -58291610, -279813864, -12449623829, 1091496154, 1472560216,
    961914334, 647380392, -675445664, -12869302767, 1711780771, 1388345999, 2245278844, 739168655,
    696953041, 1361108659, 621183939, 881018933, 818089009, 761669077, 710891139, 665027194,
    950038849, 523974325, 1102451498, 1714899934, 1624391005, 14035025856,
]
UPPER = [
    -15701512160, -2532537764, -2260309035, 1081784897, -14616105186, 2422594159, -1822185463,
    787460494, 822838799, 899517620, 1227858538, -16162378437, 1763474464, 1666221540, 1186208381,
    948990629, 1464130340, -16169323004, 1808407283, 1627566554, 1472560216, 1024984369,
    1535989920, 570097553, 1581120850, 619989883, 943790533, 788203810, 1060293240, 687959166,
    687959166, 623462995, 585677359, 551225749, 519727135, 17670756949,
]
C_MINUS, C_PLUS, VARSIGMA = F(-261, 250), F(-283, 500), F(239, 500)
VARPI_PLUS, VARPI_MINUS = F(189097, 131072), F(756387, 524288)
K0, KT = 7, 26


def ball(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def log2(x):
    return arb(x).log() / arb(2).log()


def staircase():
    lower = {m: F(c, DEN) for m, c in enumerate(LOWER, 1)}
    upper = {m: F(c, DEN) for m, c in enumerate(UPPER, 1)}
    slopes = all(sum(m * c for m, c in cs.items()) == L for cs in (lower, upper))
    points = sorted({F(a, m) for m in range(1, L + 1) for a in range(1, m)})
    following = points[1:] + [F(1)]

    def height(cs, z):
        return sum(c * floor(m * z) for m, c in cs.items())

    below = all(height(lower, z) <= L * z for z in points)
    above = all(height(upper, z) >= L * nxt for z, nxt in zip(points, following))
    slack = min(
        min(L * z - height(lower, z) for z in points),
        min(height(upper, z) - L * nxt for z, nxt in zip(points, following)),
    )
    good = slopes and below and above and len(points) == 395 and points[0] == F(1, L)
    print("Part 1. breakpoints %d, slopes %s, lower staircase %s, upper staircase %s, least slack %.2e" % (len(points), slopes, below, above, slack))
    return good, lower, upper


def tail(lower, upper):
    b_plus = sum(F(1, factorial(i)) for i in range(17)) + F(18, 17 * factorial(17))
    b_minus, term = F(0), F(1)
    for i in range(17):
        b_minus += term
        term = term * (1 - F(i, 10**7)) / (i + 1)
    ells = bool(log2(ball(b_plus)) < ball(VARPI_PLUS)) and bool(log2(ball(b_minus)) > ball(VARPI_MINUS))
    gap = VARPI_PLUS - VARPI_MINUS

    def main(cs):
        return sum(ball(c * F(m, L)) * log2(ball(F(m, L))) for m, c in cs.items())

    def negative(cs):
        return -sum(c * F(m, L) for m, c in cs.items() if c < 0)

    c_lo, c_up = sum(abs(c) for c in lower.values()), sum(abs(c) for c in upper.values())
    eta_minus = main(lower) - ball(VARPI_PLUS) - ball(gap * negative(lower))
    eta_plus = main(upper) - ball(VARPI_MINUS) + ball(gap * negative(upper))
    e_lo = ball((c_lo * (KT + 1) + 2 * VARPI_PLUS * c_lo + VARPI_PLUS) / 2**KT)
    e_up = ball((c_up * (KT + 1) + 2 * VARPI_PLUS * c_up) / 2**KT + F(KT + 1, 2 ** (KT // 2) * isqrt(L)) + F(8, 2 ** (KT // 2)) + F(2, 2**KT - 1))
    margin_lo = eta_minus - e_lo - ball(C_MINUS)
    margin_up = ball(C_PLUS) - eta_plus - ball(F(2, L)) - e_up
    good = ells and bool(margin_lo > 0) and bool(margin_up > 0) and 2**KT > L and KT % 2 == 0 and VARSIGMA == C_PLUS - C_MINUS
    print("Part 2. varpi+ and varpi- as stated: %s  eta- = %s  eta+ = %s" % (ells, eta_minus.str(8), eta_plus.str(8)))
    print("  tail conditions: margins %s and %s: %s" % (margin_lo.str(3), margin_up.str(3), good))
    return good


def primes_below(top):
    sieve = bytearray([1]) * top
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(top) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytes(len(range(i * i, top, i)))
    return list(compress(range(top), sieve))


def finite(primes):
    top = 1 << KT
    c_minus, c_plus = ball(C_MINUS), ball(C_PLUS)
    total, good, count, highest, lowest = arb(0), True, 0, None, None
    for i, p in enumerate(primes):
        total += log2(p) / (p - 1)
        nxt = primes[i + 1] if i + 1 < len(primes) else top
        first, last = max(p, 1 << K0), min(nxt - 1, top - 1)
        if first > last:
            continue
        over, under = total - log2(first), total - log2(last + 1)
        good = good and bool(over < c_plus) and bool(under > c_minus)
        count += 1
        if highest is None or bool(over > highest):
            highest = over
        if lowest is None or bool(under < lowest):
            lowest = under
    expected = sum(1 for p in primes if p >= 1 << K0) + 1
    good = good and count == expected and len(primes) == 3957809
    if highest is None:
        print("Part 3. no stretch was checked")
        return False
    print("Part 3. stretches %d (primes below 2^%d: %d): %s  largest S - log2 N = %s  least S - log2(N+1) = %s" % (count, KT, len(primes), good, highest.str(8), lowest.str(8)))
    return good


def ratio(primes):
    qs, top = (1, 2, 3, 4, 8), 11
    harmonic = [F(0)]
    for n in range(1, max(qs) * top + 1):
        harmonic.append(harmonic[-1] + F(1, n))
    p_k, prod, k = {}, arb(1), 1
    for p in primes:
        while p >= 1 << k:
            p_k[k] = prod
            k += 1
        if k > 22:
            break
        prod = prod * p / (p - 1)
    sums, steps, n_sums, n_steps = True, True, 0, 0
    for k in range(7, top):
        for kk in range(k + 1, top + 1):
            t = sum(F(1, p - 1) for p in primes if (1 << k) <= p < (1 << kk))
            quotient = p_k[kk] / p_k[k]
            for q in qs:
                g, s = harmonic[q * kk] - harmonic[q * k], (q * VARSIGMA + k) / (q * k + 1)
                sums = sums and g - s <= t <= (1 + F(1, q)) * g + s
                n_sums += 1
                upper = 1 / (1 - s)
                for m in range(q * k + 1, q * kk + 1):
                    upper *= F(m * q, (m - 1) * q - 1)
                lower = (1 - F(1, 2**k)) * (1 - s) * F(q * kk + 1, q * k + 1)
                steps = steps and s < 1 and bool(ball(lower) < quotient) and bool(quotient < ball(upper))
                n_steps += 1
    pairs = (top - 7) * (top - 6) // 2
    sums, steps = sums and n_sums == pairs * len(qs), steps and n_steps == pairs * len(qs)
    width, ends, n_ends = ball(VARSIGMA), True, 0
    for k in range(7, 22):
        for kk in range(k + 1, 23):
            middle = k * p_k[kk] / (kk * p_k[k])
            ends = ends and bool((1 - width / k) * (1 - arb(2) ** (-k)) < middle) and bool(middle < 1 / (1 - width / k))
            n_ends += 1
    ends = ends and n_ends == 120

    def f(k):
        return (F(6173, 5000) * k + 9) * (VARSIGMA / (k - VARSIGMA) + F(1, 2**k))

    sentence = f(12) <= 1 and f(466) <= F(3, 5) and f(11) > 1 and f(465) > F(3, 5) and all(f(k) > f(k + 1) for k in range(7, 2000))
    band, cases = True, 0
    for q in (1, 2, 3, 8):
        depth = [(p**q - 1).bit_length() for p in primes if p <= 1 << 20]
        order, total, j = sorted(zip(depth, (p for p in primes if p <= 1 << 20))), arb(0), 0
        for m in range(1, 20 * q + 1):
            while j < len(order) and order[j][0] <= m:
                total += arb(order[j][0]) / q / (order[j][1] - 1)
                j += 1
            if m >= 7 * q:
                band = band and bool(total > ball(F(m, q) + C_MINUS)) and bool(total < ball((1 + F(1, q)) * F(m, q) + C_PLUS))
                cases += 1
    band = band and cases == sum(13 * q + 1 for q in (1, 2, 3, 8))
    q, m = 474, 2934
    below = [(p, (p**q - 1).bit_length()) for p in primes[:40]]
    upsilon = sum(F(mp, q) / (p - 1) for p, mp in below if mp <= m)
    six = 6 * q <= m < 7 * q and below[-1][1] > m and upsilon > (1 + F(1, q)) * F(m, q) + C_PLUS
    print("Part 4. finite q: sums %s (%d), quotients %s (%d)  ends for 7 <= K < K' <= 22: %s (%d)" % (sums, n_sums, steps, n_steps, ends, n_ends))
    print("  f(12) <= 1, f(466) <= 3/5, f decreasing: %s  band for q = 1, 2, 3, 8 (%d depths): %s  upper side fails at q = 474, M = 2934: %s" % (sentence, cases, band, six))
    return sums and steps and ends and sentence and band and six


def main():
    ctx.prec = 160
    good1, lower, upper = staircase()
    good2 = tail(lower, upper)
    ctx.prec = 100
    primes = primes_below(1 << KT)
    good3 = finite(primes)
    good4 = ratio(primes)
    print("RESULT:", "as stated" if good1 and good2 and good3 and good4 else "NOT as stated")


if __name__ == "__main__":
    main()
