"""Generate and check the §22.4 depth-three Robin ray dictionaries.

The inner dictionary certifies a strictly negative raw margin. The outer
dictionary must contain the parent of every nonpositive zero-gate endpoint.
Two identified readers can match either dictionary using their unordered slots.
"""

from collections import Counter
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


def word(q):
    return tuple((q >> shift) & 63 for shift in (12, 6, 0))


def assign_terminals(requests, targets, forbidden):
    # Each request is a (last digit, state before it). Match it to a unique
    # target not used earlier by that digit. For these two dense graphs,
    # moving at most one previous match can free a target for a new request.
    free = set(targets)
    owner = {}
    for digit, src in requests:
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
    assert not free
    return owner


def complete_permutations(gates, states):
    for gate in gates:
        assert len(set(gate.values())) == len(gate)
        gate.update(zip(sorted(states - gate.keys()), sorted(states.difference(gate.values()))))
        assert set(gate.keys()) == set(gate.values()) == states


def check_register(addresses):
    n = len(addresses)
    states = set(range(n))
    gates = [{} for _ in range(64)]
    words = [word(q) for q in sorted(addresses)]
    # The same digit always selects the same permutation, including when
    # the first two steps already prescribe a requested third transition.
    requests = []
    for first, second, third in words:
        a = gates[first].setdefault(0, first % n)
        b = (5 * a + second) % n
        assert gates[second].setdefault(a, b) == b
        requests.append((third, b))
    assert len(set(requests)) == n
    forbidden = [set(gate.values()) for gate in gates]
    forced = [gates[d][s] for d, s in requests if s in gates[d]]
    assert len(set(forced)) == len(forced)
    pending = [(d, s) for d, s in requests if s not in gates[d]]
    for target, (digit, src) in assign_terminals(pending, states.difference(forced), forbidden).items():
        gates[digit][src] = target
    complete_permutations(gates, states)
    assert {gates[c][gates[b][gates[a][0]]] for a, b, c in words} == states
    print(f"{n} distinct final states, 64 fixed permutations, "
          f"{len(forced)} third transitions fixed by the first two frames")


def trie_register(layers, address_by_word):
    nodes = set.union(*layers)
    gates = []
    for digit in range(64):
        edges = {v: v + (digit,) for v in nodes if v + (digit,) in nodes}
        # Close each disjoint directed path into a cycle.
        for root in nodes.difference(edges.values()):
            tip = root
            while tip in edges:
                tip = edges[tip]
            edges[tip] = root
        assert set(edges) == set(edges.values()) == nodes
        gates.append(edges)
    return (), gates, address_by_word


def totient_register(layers, address_by_word, dimension, minimum_counts):
    first_end = 1 + len(layers[1])
    live = {pair: first_end + i for i, pair in enumerate(sorted(layers[2]))}
    dead_count = len(layers[1]) - minimum_counts[1]
    dead_start = first_end + len(live)
    dead = list(range(dead_start, dead_start + dead_count))
    gates = [{0: d + 1} for d in range(64)]
    for d, gate in enumerate(gates):
        offset = d % len(dead)
        pool = dead[offset:] + dead[:offset]
        for a in range(64):
            gate[a + 1] = live[a, d] if (a, d) in live else pool.pop()

    used = [set(gate.values()) for gate in gates]
    historical = set.union(*used)
    discard = len(historical) - len(address_by_word)
    end_counts = Counter(c for a, b, c in address_by_word)
    reserved = set()
    for d in range(64):
        exclusive = {d + 1} | {state for (a, b), state in live.items() if b == d}
        quota = min(discard - len(reserved), end_counts[d] - minimum_counts[2])
        reserved.update(sorted(exclusive)[:quota])
    assert len(reserved) == discard
    accepts = historical - reserved
    requests = {(c, live[a, b]): q for (a, b, c), q in address_by_word.items()}
    labels = {}
    for target, request in assign_terminals(requests, accepts, used).items():
        d, src = request
        gates[d][src] = target
        labels[target] = requests[request]
    # Every remaining reachable two-step state must reject this last digit.
    states = set(range(dimension))
    after_two = set(live.values()).union(dead)
    for gate in gates:
        sources = sorted(after_two - gate.keys())
        targets = sorted((states - accepts).difference(gate.values()))
        assert len(targets) >= len(sources)
        gate.update(zip(sources, targets))
    complete_permutations(gates, states)
    return 0, gates, labels


def check_all_words(addresses, expected_dimension):
    address_by_word = {word(q): q for q in sorted(addresses)}
    layers = [{w[:k] for w in address_by_word} for k in range(4)]
    minimum_counts = [min(sum(w + (d,) in layers[k+1] for w in layers[k]) for d in range(64))
                      for k in range(3)]
    # A reversible gate preserves the dead subspace and adds a separate
    # dimension for every live prefix that it kills at that step.
    dimension = sum(len(layer) for layer in layers) - sum(minimum_counts)
    assert dimension == expected_dimension
    if dimension == sum(map(len, layers)):
        start, gates, labels = trie_register(layers, address_by_word)
    else:
        start, gates, labels = totient_register(layers, address_by_word, dimension, minimum_counts)
    assert all(len(gate) == dimension for gate in gates)
    for q in range(X, 2 * X):
        a, b, c = word(q)
        terminal = gates[c][gates[b][gates[a][start]]]
        assert labels.get(terminal) == (q if q in addresses else None)
    print(f"{len(addresses)} candidates with rejection: {dimension} states, all {X} words checked")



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

    for table, pair, bits, dimension in [(outer, (470925, 471240), 17, 150),
                                         (eligible, (485925, 485940), 21, 2078)]:
        check_reading_gaps(table, pair, bits)
        check_register(table)
        check_all_words(table, dimension)


if __name__ == "__main__":
    main()
