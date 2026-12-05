"""Generate and check the §22.4 depth-three Robin ray dictionaries.

The inner dictionary certifies a strictly negative raw margin. The outer
dictionary must contain the parent of every nonpositive zero-gate endpoint.
Two identified readers can match either dictionary using their unordered slots.
"""

from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from flint import arb, ctx, fmpz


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


def check_reading_gaps(addresses, expected_pair, bits):
    # F = alpha*R(0) - R(1) + (1-alpha)*R(9). A per-reading error
    # delta moves F by at most 2*delta, hence the quarter-gap radius.
    ordered = sorted(addresses)
    alpha = (64**8 - 1) / arb(64**9 - 1)
    h = arb(64).log()
    c = arb.const_euler().exp()
    values = []
    for q in ordered:
        x = arb(q).log() / h
        values.append(c * (alpha * (x / (x + 9)).log() - ((x + 1) / (x + 9)).log()))
    gaps = [left - right for left, right in zip(values, values[1:])]
    i = ordered.index(expected_pair[0])
    assert tuple(ordered[i:i + 2]) == expected_pair
    assert all(gap > gaps[i] for j, gap in enumerate(gaps) if i != j)
    radius = gaps[i] / 4
    assert arb(2)**-bits < radius < arb(2)**(1 - bits)
    print(f"{len(ordered)} candidates: closest pair {expected_pair}, "
          f"quarter-gap {radius.str(18)}, {bits} fractional bits suffice")


def check_register(addresses):
    n = len(addresses)
    states = set(range(n))
    gates = [{} for _ in range(64)]
    words = [tuple((q >> shift) & 63 for shift in (12, 6, 0)) for q in sorted(addresses)]
    # Fix the first two transitions. Reading the same digit at different
    # times must always use the same permutation.
    requests = []
    for first, second, third in words:
        a = gates[first].setdefault(0, first % n)
        b = (5 * a + second) % n
        assert gates[second].setdefault(a, b) == b
        requests.append((third, b))
    assert len(set(requests)) == n
    forbidden = [set(gate.values()) for gate in gates]
    assert all(len(image) == len(gate) for image, gate in zip(forbidden, gates))
    forced = [gates[d][s] for d, s in requests if s in gates[d]]
    assert len(set(forced)) == len(forced)

    # Match the remaining third transitions to distinct final states.
    # If no free target is allowed, displace one earlier match to a free
    # target. The finite check below constructs the matching itself.
    free = states.difference(forced)
    owner = {}
    for digit, src in requests:
        if src in gates[digit]:
            continue
        available = free - forbidden[digit]
        if available:
            target = min(available)
            free.remove(target)
        else:
            reserve = min(free)
            target = next(target for target, (other, _) in owner.items()
                          if target not in forbidden[digit] and reserve not in forbidden[other])
            owner[reserve] = owner.pop(target)
            free.remove(reserve)
        owner[target] = (digit, src)
    for target, (digit, src) in owner.items():
        gates[digit][src] = target
    for gate in gates:
        assert len(set(gate.values())) == len(gate)
        gate.update(zip(sorted(states - gate.keys()), sorted(states.difference(gate.values()))))
        assert set(gate.keys()) == set(gate.values()) == states
    results = {gates[c][gates[b][gates[a][0]]] for a, b, c in words}
    assert results == states
    print(f"{n} distinct final states, {len(gates)} fixed permutations, "
          f"{len(forced)} third transitions fixed by the first two frames")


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
    print("Inner, outer, requiring individual ray checks:", len(inner), len(outer), refined)

    frames = [frame_views(gate) for gate in range(64)]
    for i, j in combinations(range(3), 2):
        assert len({(row[i], row[j]) for row in frames}) == 64
    for name, table, expected in [("inner", inner, ((0, 0, 0), 0)),
                                  ("outer", outer, ((52, 54, 54), 6))]:
        counts, bits = check_dictionary(table, frames)
        assert (counts, bits) == expected
        print(f"{name}: projections {counts}, maximum message width {bits} bits")

    for table, pair, bits in [(outer, (470925, 471240), 17),
                              (eligible, (485925, 485940), 21)]:
        check_reading_gaps(table, pair, bits)
        check_register(table)


if __name__ == "__main__":
    main()
