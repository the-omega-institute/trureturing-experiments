"""Interval checks for the Dirichlet GRH sentence of Appendix C.13.2 and the bound of C.13.3.

Part 1 (finite range, no hypothesis).  For 1 <= m <= 65280 let D1 = isqrt(m) * bits(m)^2.
The run checks D1 >= m in integers and psi(m) <= D1 with an upper bound of
psi(m) = log lcm(1..m), and lists the m with D1 = m and the first m with D1 < m.

Part 2 (constants of the explicit bound).  With lambda2 = sum Lambda(n)/n^2 it evaluates
    c_n = (5/3) (lambda2 - log(pi)/2 + (1 - gamma - log 2)/2 + 1),
    I   = int_0^9 log(1+v)/v dv = -Li_2(-9),
the coefficients c1..c5 of
    |psi(x;q,a) - x/phi(q)| <= sqrt(x) (c1 X^2 + c2 X Q + c3 X + c4 Q + c5),  X = log x, Q = log q,
valid for x >= 65280, and the three numbers whose positivity gives
    c1 X^2 + c2 X Q + c3 X + c4 Q + c5 <= C (X + Q)^2   for X >= log 65280, Q >= 0, C = 19/25.
It also checks (1 - 65280^(-1/2)) / log(2)^2 > 2.07, the budget of the sentence.

Part 3 (constants at s = 0).  With psi the digamma function it checks that
psi(u) + 1/u - log u <= 1 - gamma for u = 1, 3/2, 2, and evaluates
    odd characters:   lambda2 + 1 + 4 (lambda2 - log(pi)/2 + psi(3/2)/2) <= 1.6334,
    even characters:  lambda2 + 4 (lambda2 - log(pi)/2 + psi(1)/2)       <= 0,
the constants next to 2 log k in the bounds for L'/L(0, chi) and for the Laurent constant b_0.
It then checks, for x >= 2, the three cases of |R'(x)| <= log x + 2 log k + 1.64.

Every real number is an Arb ball; comparisons use only certain outcomes.
Run with Python and python-flint 0.9.0:
    python dirichlet-grh-sentence-certificate.py"""
from math import isqrt

from flint import acb, arb, ctx

ctx.prec = 200
M0 = 65280


def mangoldt_table(limit):
    """For every prime power p^j <= limit the prime p, else 0."""
    base = [0] * (limit + 1)
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, limit + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytearray(len(sieve[p * p :: p]))
            pk = p
            while pk <= limit:
                base[pk] = p
                pk *= p
    return base


def finite_range():
    base = mangoldt_table(M0 + 1)
    psi = arb(0)
    equal, margin, ok = [], None, True
    for m in range(1, M0 + 1):
        if base[m]:
            psi += arb(base[m]).log()
        d1 = isqrt(m) * m.bit_length() ** 2
        ok = ok and d1 >= m and bool(psi <= d1)
        if d1 == m:
            equal.append(m)
        gap = d1 - psi
        if margin is None or bool(gap < margin[0]):
            margin = (gap, m)
    nxt = M0 + 1
    fails_next = isqrt(nxt) * nxt.bit_length() ** 2 < nxt
    print("Part 1: 1 <= m <= %d: D1 >= m and psi(m) <= D1: %s" % (M0, ok))
    print("  D1 = m at m =", equal, "; D1 < m first at m = %d: %s" % (nxt, fails_next))
    print("  smallest D1 - psi(m) >= %s at m = %d" % (margin[0].lower().str(8, radius=False), margin[1]))
    return ok and fails_next


def lambda2_upper(limit=10**6):
    base = mangoldt_table(limit)
    total = arb(0)
    for n in range(2, limit + 1):
        if base[n]:
            total += arb(base[n]).log() / (arb(n) * n)
    tail = (arb(limit).log() + 1) / limit  # sum_{n>N} log(n)/n^2 <= int_N^oo log(t)/t^2 dt
    return total + tail


def constants():
    lam2 = lambda2_upper()
    gamma, pi, l2 = arb.const_euler(), arb.pi(), arb(2).log()
    cn = arb(5) / 3 * (lam2 - pi.log() / 2 + (1 - gamma - l2) / 2 + 1)
    integral = (-acb(-9).polylog(2)).real
    x0 = arb(M0).log()
    eps = 1 / arb(M0).sqrt()
    s1, s3, d = (1 + eps).sqrt(), (1 + eps) ** arb(1.5), l2 + eps
    f = arb(5) / 6
    cy = (x0 + eps) * eps  # log(x + sqrt x)/sqrt x for x >= 65280
    c1 = s1 * arb(5) / 24
    c2 = s1 * f
    c3 = s1 * (cn + f * d) + 2 * s3 * arb(5) / 12
    c4 = s1 * (arb(10) / 3 + arb(5) / 3 * (2 * l2 + eps)) + 2 * s3 * f + 2 * eps + cy / l2
    c5 = (s1 * (4 * (f * arb(5).log() + cn) + 2 * cn * (2 * l2 + eps) + f * (d * d - l2 * l2)
                + arb(5) / 3 * integral)
          + 2 * s3 * (cn + f * (l2 + 1) + arb(15) / 16 * eps) + arb(1) / 2 + cy + arb(41) / 25 * eps)
    big = arb(19) / 25
    value = (big - c1) * x0 * x0 - c3 * x0 - c5
    slope = 2 * (big - c1) * x0 - c3
    linear = (2 * big - c2) * x0 - c4
    budget = (1 - eps) / (l2 * l2)
    up = lambda t: t.upper().str(8, radius=False)
    low = lambda t: t.lower().str(8, radius=False)
    print("Part 2: lambda2 <= %s, c_n <= %s, I <= %s" % (up(lam2), up(cn), up(integral)))
    print("  c1..c5 <=", ", ".join(up(c) for c in (c1, c2, c3, c4, c5)))
    print("  at X = log 65280 with C = 19/25: value >= %s, slope >= %s, coefficient of Q >= %s"
          % (low(value), low(slope), low(linear)))
    print("  (1 - 65280^(-1/2)) / log(2)^2 >= %s" % low(budget))
    ok = bool(value > 0) and bool(slope > 0) and bool(linear > 0) and bool(budget > arb("2.07"))

    digamma = [arb(u).digamma() + 1 / arb(u) - arb(u).log() for u in ("1", "1.5", "2")]
    odd = lam2 + 1 + 4 * (lam2 - pi.log() / 2 + arb("1.5").digamma() / 2)
    even = lam2 + 4 * (lam2 - pi.log() / 2 + arb(1).digamma() / 2)
    tail_even, tail_odd = arb(1) / 6, arb(1) / 18  # sums over r >= 1 of x^(-2r)/(2r), x^(-2r-1)/(2r+1) at x = 2
    rest = arb("1.64")
    cases = [arb("1.6334") + arb(1) / 2 + tail_odd <= l2 + rest,  # odd: the term 1/x is at most 1/2
             tail_even <= rest,                                   # even: log x appears on both sides
             (2 * pi).log() + tail_even <= l2 + rest]             # zeta
    print("Part 3: psi(u) + 1/u - log u <= %s for u = 1, 3/2, 2; 1 - gamma >= %s"
          % (", ".join(up(t) for t in digamma), low(1 - gamma)))
    print("  odd constant <= %s, even constant <= %s, derivative bound in the three cases: %s"
          % (up(odd), up(even), all(bool(c) for c in cases)))
    ok = ok and all(bool(t <= 1 - gamma + arb("1e-50")) for t in digamma)
    ok = ok and bool(odd <= arb("1.6334")) and bool(even <= 0) and all(bool(c) for c in cases)
    return ok


if __name__ == "__main__":
    first = finite_range()
    second = constants()
    print("RESULT:", "as stated" if first and second else "NOT as stated")
