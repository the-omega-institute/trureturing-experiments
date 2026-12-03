"""Certify Blackwell comparison of parity with every deterministic native tag."""
from functools import lru_cache
from math import comb, lcm
import sys

from noisy_binary_tag_all_noise import NoiseExperiment


def probability_polynomials(experiment, counts, distances):
    """Ascending powers of x = eta / (1 - eta), with a common denominator."""
    clean = experiment.clean_masses(*counts)
    rows = []
    for word_distances in distances:
        row = [0] * (experiment.k + 1)
        for mass, distance in zip(clean, word_distances):
            row[distance] += mass
        rows.append(tuple(row))
    return rows


def bisect(coefficients):
    """Two halves of a Bernstein polynomial in the same positive integer scale."""
    degree = len(coefficients) - 1
    layers = [coefficients]
    while len(layers[-1]) > 1:
        last = layers[-1]
        layers.append(tuple(a + b for a, b in zip(last, last[1:])))
    left = tuple(row[0] << (degree - i) for i, row in enumerate(layers))
    right = tuple(layers[degree - i][-1] << i for i in range(degree + 1))
    return left, right


def certify(parity, competitor, budget):
    """Enclose both positive-part sums on an interval, subdividing if necessary."""
    degree = len(parity[0]) - 1
    weights = [comb(degree, i) for i in range(degree + 1)]
    selected = [row for row in parity if sum(a*b for a, b in zip(row, weights)) > 0]
    for i in range(degree + 1):
        lower = sum(row[i] for row in selected)
        upper = sum(max(0, row[i]) for row in competitor)
        if lower < upper:
            break
    else:
        return 0
    if budget == 0:
        raise ArithmeticError("insufficient certificate depth")
    left_p, right_p = zip(*(bisect(row) for row in parity))
    left_c, right_c = zip(*(bisect(row) for row in competitor))
    return 1 + max(certify(left_p, left_c, budget - 1),
                   certify(right_p, right_c, budget - 1))


class LikelihoodKnots:
    """Scaled coefficients of the cross product at the parity likelihood knots."""

    def __init__(self, experiment, parity):
        self.reverse = experiment.reverse
        self.degree = 2 * experiment.k - 1
        denominator = lcm(*(comb(self.degree, j) for j in range(self.degree + 1)))
        self.change_basis = [
            tuple(denominator // comb(self.degree, j) * comb(i, j) for j in range(i + 1))
            for i in range(self.degree + 1)
        ]
        self.knots = sorted({(row, parity[self.reverse[i]]) for i, row in enumerate(parity)})
        self.parity = [self.cross_rows(knot, parity) for knot in self.knots]
        self.transform.cache_clear()

    @lru_cache(maxsize=None)
    def transform(self, a, b):
        # Subtraction cancels the product's value at x=1. Partial sums up to the
        # penultimate degree compute the quotient by 1-x after subtraction.
        product = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                product[i + j] += x * y
        partial = []
        total = 0
        for c in product[:-1]:
            total += c
            partial.append(total)
        return tuple(sum(w * c for w, c in zip(weights, partial))
                     for weights in self.change_basis)

    def cross_rows(self, knot, tag):
        numerator, denominator = knot
        result = []
        for word, row in enumerate(tag):
            positive = self.transform(denominator, row)
            negative = self.transform(numerator, tag[self.reverse[word]])
            result.append(tuple(a - b for a, b in zip(positive, negative)))
        return result


def main(draws):
    experiment = NoiseExperiment(draws)
    words = range(experiment.words)
    distances = [tuple((y ^ clean).bit_count() for clean in words) for y in words]
    parity = probability_polynomials(experiment, (0, 26, 6), distances)
    knots = LikelihoodKnots(experiment, parity)
    alternatives = 0
    maximum_depth = 0
    for a in range(33):
        for b in range(27):
            for c in range(7):
                counts = (a, b, c)
                complement = (32 - a, 26 - b, 6 - c)
                if counts > complement or counts == (0, 26, 6):
                    continue
                tag = probability_polynomials(experiment, counts, distances)
                for knot, parity_rows in zip(knots.knots, knots.parity):
                    competitor = knots.cross_rows(knot, tag)
                    try:
                        depth = certify(parity_rows, competitor, 12)
                    except ArithmeticError as exc:
                        raise ArithmeticError(f"inconclusive: k={draws}, tag={counts}, knot={knot}") from exc
                    maximum_depth = max(maximum_depth, depth)
                alternatives += 1
                knots.transform.cache_clear()
    if alternatives != 3118:
        raise ArithmeticError("incomplete count-class enumeration")
    print(f"k={draws} alternatives={alternatives} knots={len(knots.knots)} "
          f"comparisons={alternatives * len(knots.knots)} max_depth={maximum_depth}")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in {"4", "6"}:
        raise SystemExit("usage: python3 noisy_rank_all_priors.py {4|6}")
    main(int(sys.argv[1]))
