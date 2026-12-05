"""Generate and check the §22.4 depth-three Robin ray dictionaries.

The inner dictionary certifies a strictly negative raw margin. The outer
dictionary must contain the parent of every nonpositive zero-gate endpoint.
Two identified readers can match either dictionary using their unordered slots.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from flint import arb, ctx, fmpz


from robin_binary_register import check_membership_registers


DEPTH = 3
X = 64**DEPTH
LOWER = Fraction(4495175, 1000000)
UPPER = Fraction(459149, 100000)


def as_ball(x):
    return arb(x.numerator) / x.denominator


def reference_term(n):
    return arb.const_euler().exp() * arb(n).log().log()


def candidates():
    # For m=2q and any k, D(64**k*q) < m/phi(m).
    # A nonpositive ray must therefore pass m/phi(m) >= LOWER.
    primes = [2, 3, 5, 7, 11, 13]
    P = prod(primes)
    assert P <= X < P * 17
    prime_logs = [arb(p).log() for p in primes]
    gains = [-(arb(1) - arb(1) / p).log() for p in primes]
    epsilon = gains[-1] / prime_logs[-1]
    beta = (arb(P) / int(fmpz(P).euler_phi()) / as_ball(LOWER)).log()
    beta += epsilon * (arb(4 * X) / P).log()
    costs = [gain - epsilon * lp for gain, lp in zip(gains, prime_logs)]

    # v=P/gcd(P,m) consists of missing primes. Their nonnegative costs
    # sum to at most beta. For each lambda >= 0 this bounds log(v) by
    # lambda*beta + sum(max(0, log(p)-lambda*cost[p])).
    multipliers = [arb(0)] + [lp / c for lp, c in zip(prime_logs, costs) if c > 0]
    caps = []
    for weight in multipliers:
        bound = weight * beta + sum(
            (lp - weight * c).max(arb(0)) for lp, c in zip(prime_logs, costs)
        )
        caps.append(int(bound.exp().upper().ceil().unique_fmpz()))
    cap = min(caps)
    assert cap == 3868

    result = set()
    tested = 0
    for v in range(1, cap + 1):
        if P % v:
            continue
        scale = P // v
        # m/P = u/v in lowest terms, with 2X <= m < 4X.
        for u in range((2 * X + scale - 1) // scale, (4 * X + scale - 1) // scale):
            m = scale * u
            if m % 2 or gcd(u, v) != 1:
                continue
            tested += 1
            if m * LOWER.denominator >= LOWER.numerator * int(fmpz(m).euler_phi()):
                result.add(m // 2)
    assert tested == 111301
    print("Missing-prime denominator bound, reduced pairs, candidates:", cap, tested, len(result))
    return result


def frame_views(gate):
    slots = []
    for _ in range(3):
        slots.append(tuple(sorted(divmod(gate, 8))))
        digits = [(gate >> shift) & 3 for shift in (4, 2, 0)]
        a, b, c = [3 if d == 3 else (d + 1) % 3 for d in digits]
        gate = 16 * a + 4 * b + c
    return tuple(slots)


def check_dictionary(addresses, frames):
    words = []
    for q in addresses:
        # X is the sentinel. Its leading bit lies above all three frame digits.
        gates = [frames[(q >> shift) & 63] for shift in (12, 6, 0)]
        words.append(tuple(zip(*gates)))
    sizes = tuple(len({word[i] for word in words}) for i in range(3))
    for i, j in combinations(range(3), 2):
        assert len({(word[i], word[j]) for word in words}) == len(addresses)
    # A dictionary with s entries needs s+1 message values, including a miss.
    return sizes, max(sizes).bit_length()


def main():
    ctx.prec = 192
    assert 0 <= reference_term(X) - as_ball(LOWER) < arb(1) / DEPTH**3
    assert 0 <= as_ball(UPPER) - reference_term(2 * X) < arb(2)**-DEPTH
    eligible = candidates()

    # Independently sieve phi on the full interval and compare the actual sets.
    phi = list(range(4 * X))
    for p in range(2, len(phi)):
        if phi[p] == p:
            for m in range(p, len(phi), p):
                phi[m] -= phi[m] // p
    direct = {q for q in range(X, 2 * X)
              if 2 * q * LOWER.denominator >= LOWER.numerator * phi[2 * q]}
    assert eligible == direct and len(eligible) == 1024

    inner, outer = set(), set()
    refined = 0
    for q in eligible:
        odd = q // (q & -q)
        sat = Fraction(2 * int(fmpz(odd).divisor_sigma(1)), odd)
        if Fraction(int(fmpz(q).divisor_sigma(1)), q) > UPPER:
            inner.add(q)
        if sat >= LOWER:
            outer.add(q)
        if reference_term(q) > as_ball(sat):
            continue
        refined += 1
        # D(64**k*q) stays below sat. Once L(n) > sat every later
        # endpoint is positive as well. Certify all preceding margins.
        n = q
        while not reference_term(n) > as_ball(sat):
            assert reference_term(n) > arb(int(fmpz(n).divisor_sigma(1))) / n
            n *= 64
    assert inner <= outer and (len(inner), len(outer), refined) == (0, 54, 38)
    check_membership_registers(outer, eligible)
    print("Inner, outer, requiring individual ray checks:", len(inner), len(outer), refined)

    frames = [frame_views(gate) for gate in range(64)]
    for i, j in combinations(range(3), 2):
        assert len({(row[i], row[j]) for row in frames}) == 64
    for name, table, expected in [("inner", inner, ((0, 0, 0), 0)),
                                  ("outer", outer, ((52, 54, 54), 6))]:
        counts, bits = check_dictionary(table, frames)
        assert (counts, bits) == expected
        print(f"{name}: projections {counts}, maximum message width {bits} bits")


if __name__ == "__main__":
    main()
