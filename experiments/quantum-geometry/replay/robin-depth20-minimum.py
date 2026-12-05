"""Certify the unique least Robin margin among all depth-20 zero extensions.

For 64**20 <= q < 2*64**20, examine every endpoint n = 64**k*q with
k >= 0. A prime-by-prime divisor-ratio bound handles all k >= 2.
Integer loss budgets cover k = 0,1. Arb separates the surviving margins.
"""

from fractions import Fraction
from itertools import count
from math import isqrt, prod

from flint import arb, ctx


LAYER = 64**20
EPSILON = Fraction(9, 3125)
THRESHOLD = Fraction(156, 1000)


def primes():
    for p in count(2):
        if all(p % d for d in range(2, isqrt(p) + 1)):
            yield p


def prime_sigma(p, exponent):
    return (p**(exponent + 1) - 1) // (p - 1)


def ratio(p, exponent):
    return Fraction(prime_sigma(p, exponent), p**exponent)


def as_ball(x):
    return arb(x.numerator) / x.denominator


def reference_term(n):
    return arb.const_euler().exp() * arb(n).log().log()


def optimal_exponents():
    """Maximize D(n)/n**epsilon, where D(n) = sigma(n)/n."""
    optimum = {}
    for p in primes():
        exponent = 0
        # The successive ratio D(p**(e+1))/D(p**e) decreases in e.
        while True:
            power = p**(exponent + 2)
            if (power - 1)**3125 <= p**9 * (power - p)**3125:
                break
            exponent += 1
        if exponent == 0:
            # Even the first gain (1 + 1/p)/p**epsilon decreases in p.
            assert p == 79
            return optimum
        optimum[p] = exponent


def log_budget(divisor_ratio, size_ratio):
    """Exact floor(log2(divisor_ratio**3125 * size_ratio**9))."""
    num = divisor_ratio.numerator**3125 * size_ratio.numerator**9
    den = divisor_ratio.denominator**3125 * size_ratio.denominator**9
    shift = num.bit_length() - den.bit_length()
    if shift >= 0:
        return shift - (num < (den << shift))
    return shift - ((num << -shift) < den)


def enumerate_layer(k, minimum_ratio, optimum):
    low = 64**k * LAYER
    high = 2 * low
    # R(n) <= threshold forces D(n) >= L(low) - threshold > minimum_ratio.
    assert reference_term(low) - as_ball(THRESHOLD) > as_ball(minimum_ratio)
    pivot = prod(p**e for p, e in optimum.items())
    pivot_ratio = prod(ratio(p, e) for p, e in optimum.items())
    budget = log_budget(pivot_ratio / minimum_ratio, Fraction(high, pivot))

    # For any eligible n, sum of its floored nonnegative local losses is at
    # most its exact log loss, which is less than log2 of the budget argument.
    # A node holds total floored loss, partial integer and partial divisor sum.
    nodes = [(0, 1, 1)]
    for p in primes():
        best = optimum.get(p, 0)

        def loss(e):
            return log_budget(ratio(p, best) / ratio(p, e), Fraction(p)**(e - best))

        # Beyond the optimal support the first loss increases with p.
        if best == 0 and loss(1) > budget:
            break
        choices = []
        for e in count():
            power = p**e
            if power >= high:
                break
            cost = loss(e)
            assert cost >= 0
            if e >= best and cost > budget:
                break  # All subsequent exponent increments decrease the objective.
            if cost <= budget and (p != 2 or e >= 6 * k):
                choices.append((cost, power, prime_sigma(p, e)))
        nodes = [
            (spent + cost, value * power, sigma * local_sigma)
            for spent, value, sigma in nodes
            for cost, power, local_sigma in choices
            if spent + cost <= budget and value * power < high
        ]

    in_layer = [(n, sigma) for _, n, sigma in nodes if low <= n]
    below = []
    for n, sigma in in_layer:
        margin = reference_term(n) - arb(sigma) / n
        if margin > as_ball(THRESHOLD):
            continue
        assert margin < as_ball(THRESHOLD)
        below.append((k, n, margin))
    summary = (budget, p, len(nodes), len(in_layer), len(below))
    print(f"k={k}, budget, first excluded prime, complete nodes, in layer, below cutoff:", summary)
    assert summary == ((12, 97, 120, 13, 1), (15, 103, 369, 21, 2))[k]
    return below


def main():
    ctx.prec = 256
    optimum = optimal_exponents()
    assert [optimum[p] for p in (2, 3, 5, 7, 11)] == [7, 4, 3, 2, 2]
    assert all(e == 1 for p, e in optimum.items() if p > 11)
    print("Maximizing prime exponents:", sorted(optimum.items()))

    # For odd m dividing q with q = 2**a*m, the maximizing odd product M
    # gives D(m) <= D(M)*(m/M)**epsilon. For every k >= 2 the new 2-factor
    # in D is < 2, m < 2*LAYER, and the reference term is increasing.
    odd = prod(p**e for p, e in optimum.items() if p > 2)
    odd_ratio = prod(ratio(p, e) for p, e in optimum.items() if p > 2)
    max_ratio = 2 * as_ball(odd_ratio) * (arb(2 * LAYER) / odd)**as_ball(EPSILON)
    tail_bound = reference_term(64**2 * LAYER) - max_ratio
    assert tail_bound > arb(1655) / 10000 > as_ball(THRESHOLD)
    print("All k >= 2 have margin above", tail_bound.lower())

    below = enumerate_layer(0, Fraction(7718, 1000), optimum)
    below += enumerate_layer(1, Fraction(78049, 10000), optimum)
    # Each comparison is strict on the complete 256-bit balls.
    best, = [entry for entry in below if all(
        entry[1] == other[1] or entry[2] < other[2] for other in below
    )]
    k, n, minimum = best
    parent = n // 64**k
    assert k == 1 and parent == 2523759673263656795310646970031865500
    assert n == 64**k * parent and LAYER <= parent < 2 * LAYER
    assert arb("0.15452890200859768179003") < minimum < arb("0.15452890200859768179005")
    for depth, endpoint, margin in sorted(below, key=lambda entry: entry[1]):
        print(f"k={depth}, n={endpoint}, R(n)={margin.str(26)}")
    print(f"Unique minimum at q={parent}, k={k}, n={n}")


if __name__ == "__main__":
    main()
