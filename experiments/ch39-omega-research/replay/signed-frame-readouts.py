# /// script
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify the Bernoulli error exponents and two-quadrature radial spacing."""

from fractions import Fraction
from itertools import combinations, product

from flint import acb, arb, ctx

SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def scores(matrix):
    return [
        sum(signs[i] * matrix[i][(i + shift) % 3] for i in range(3))
        for shift, signs in product(range(3), SIGNS)
    ]


def bernoulli_chernoff(p, q):
    a = (q / p).log()
    b = ((1 - p) / (1 - q)).log()
    r = b / (a + b)
    return r * (r / p).log() + (1 - r) * ((1 - r) / (1 - p)).log()


def least_information(matrix, offset, scale):
    def probability(score):
        value = Fraction(score)
        return offset + scale * value.numerator / value.denominator

    pairs = {
        (x, y): bernoulli_chernoff(probability(x), probability(y))
        for x, y in combinations(sorted(scores(matrix)), 2)
    }
    assert len(pairs) == 66
    # The midpoint ordering only proposes a candidate; disjoint balls prove it.
    winner = min(pairs, key=lambda pair: float(pairs[pair]))
    assert all(pairs[winner] < value for pair, value in pairs.items() if pair != winner)
    return winner, pairs[winner]


def main():
    ctx.prec = 160
    ordinates = [zero.imag for zero in acb.zeta_zeros(1, 129)]
    assert all(x < y for x, y in zip(ordinates, ordinates[1:]))
    assert ordinates[127] < 284 < ordinates[128]
    log7 = arb(7).log()
    cosine = sum((gamma * log7).cos() for gamma in ordinates[:128]) / 128
    offset = arb(3) / 8
    h = -2 * cosine / (69 * arb.pi()**2)
    matrix = [[-10, -3, 1], [0, 0, 0], [-4, 4, -1]]
    old_pair, old = least_information(matrix, offset, h)
    assert old_pair == (9, 11)
    old_scores = sorted(scores(matrix))
    assert min(y - x for x, y in zip(old_scores, old_scores[1:])) == 2
    matrix[0][0] += Fraction(1, 2000)
    matrix[2][2] -= Fraction(1, 2000)
    new_pair, new = least_information(matrix, offset, h)
    assert new_pair == (7, Fraction(8999, 1000))
    new_scores = sorted(scores(matrix))
    assert min(y - x for x, y in zip(new_scores, new_scores[1:])) == Fraction(1999, 1000)
    assert Fraction(403619, 23400) + Fraction(1, 1000) < Fraction(69, 4)
    endpoint = h * 17250 / 17247
    ceiling = bernoulli_chernoff(offset + 9 * endpoint, offset + 11 * endpoint)
    assert old < ceiling < new
    for value, lower, upper in ((old, "1.21291473", "1.21291475"),
                                (ceiling, "1.21333514", "1.21333515"),
                                (new, "1.21354110", "1.21354111")):
        assert arb(lower) < value * 10**6 < arb(upper)
    print("Original, equal-grid ceiling, perturbed (nats per draw):", old, ceiling, new)

    real = sum((gamma * log7).cos() for gamma in ordinates[:2]) / 2
    imag = sum((gamma * log7).sin() for gamma in ordinates[:2]) / 2
    modulus = (real**2 + imag**2).sqrt()
    gap = modulus / (45 * arb.pi()**2)
    assert arb("0.9139") < modulus < arb("0.9140")
    assert gap / 2 > arb("0.00102")
    right_axis_rows = ((4, 2, 1), (12, 2, 1), (20, 2, 1))
    assert sorted(map(abs, scores(list(zip(*right_axis_rows))))) == list(range(1, 24, 2))
    print("Moment modulus and radial gap:", modulus, gap)


if __name__ == "__main__":
    main()
