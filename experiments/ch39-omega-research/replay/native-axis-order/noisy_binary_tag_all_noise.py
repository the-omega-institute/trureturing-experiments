"""Certify noisy binary-tag optimality for all flip probabilities at fixed k."""
from fractions import Fraction
from functools import lru_cache
from math import comb, lcm
import sys


class NoiseExperiment:
    def __init__(self, draws):
        self.k = draws
        self.n = draws - 1
        self.words = 1 << draws
        self.reverse = [int(f"{y:0{draws}b}"[::-1], 2) for y in range(self.words)]
        self.mirrors = [y for y in range(self.words) if y < self.reverse[y]]
        self.frequencies = [
            [s for s in range(self.words) if s.bit_count() == j + 1]
            for j in range(draws)
        ]
        self.partitions = []
        for i in range(draws + 1):
            for j in range(draws - i + 1):
                h = draws - i - j
                coefficient = comb(draws, i) * comb(draws - i, j)
                self.partitions.append((i, j, h, coefficient))
        self.scale = lcm(*(comb(self.n, j) for j in range(draws)))
        self.bernstein = [
            [comb(i, j) * (self.scale // comb(self.n, j)) for j in range(i + 1)]
            for i in range(draws)
        ]

    @staticmethod
    @lru_cache(None)
    def blocks(total, marked, size):
        return tuple(marked**word.bit_count() * (total - marked)**(size - word.bit_count())
                     for word in range(1 << size))

    def clean_masses(self, a, b, c):
        """Sum multinomial weights for the three consecutive sorted groups."""
        mass = [0] * self.words
        for i, j, h, coefficient in self.partitions:
            low = self.blocks(32, a, i)
            mid = self.blocks(26, b, j)
            high = self.blocks(6, c, h)
            for lm, m in enumerate(mid):
                if not m:
                    continue
                for hm, w in enumerate(high):
                    weight = coefficient * m * w
                    if not weight:
                        continue
                    offset = (hm << (i + j)) + (lm << i)
                    for y, v in enumerate(low, offset):
                        mass[y] += weight * v
        assert sum(mass) == 64**self.k
        return mass

    def walsh(self, values):
        step = 1
        while step < self.words:
            for base in range(0, self.words, step * 2):
                for i in range(base, base + step):
                    a, b = values[i], values[i + step]
                    values[i], values[i + step] = a + b, a - b
            step *= 2

    def certificate_rows(self, a, b, c):
        """Compute Bernstein coefficients of each orientation difference divided by λ."""
        mass = self.clean_masses(a, b, c)
        diff = [v - mass[self.reverse[y]] for y, v in enumerate(mass)]
        self.walsh(diff)
        powers = []
        for frequency in self.frequencies:
            values = [0] * self.words
            for mask in frequency:
                values[mask] = diff[mask]
            self.walsh(values)
            powers.append(values)
        return [
            tuple(sum(weight * powers[j][y] for j, weight in enumerate(weights))
                  for weights in self.bernstein)
            for y in self.mirrors
        ]


def signed_parity_rows(parity):
    """One decision per reversal pair, chosen by its exact midpoint value."""
    degree = len(parity[0]) - 1
    signs = []
    for row in parity:
        center = sum(comb(degree, j) * v for j, v in enumerate(row))
        signs.append((center > 0) - (center < 0))
    return [sum(sign * row[j] for sign, row in zip(signs, parity)) for j in range(degree + 1)]


def parity_error_at_one_tenth(experiment, parity):
    # λ = 4/5. Each mirror representative contributes once to total variation.
    degree = experiment.n
    absolute_sum = sum(abs(sum(comb(degree, j) * 4**j * value
                               for j, value in enumerate(row))) for row in parity)
    normalization = 5**degree * experiment.words * 64**experiment.k * experiment.scale
    total_variation = Fraction(4 * absolute_sum, 5 * normalization)
    return (1 - total_variation) / 2


def main(draws):
    experiment = NoiseExperiment(draws)
    parity = experiment.certificate_rows(0, 26, 6)
    checked = 0
    decision = signed_parity_rows(parity)
    smallest_gap = None
    for a in range(33):
        for b in range(27):
            for c in range(7):
                counts = (a, b, c)
                complement = (32 - a, 26 - b, 6 - c)
                if counts > complement or counts == (0, 26, 6):
                    continue
                rows = experiment.certificate_rows(a, b, c)
                gap = min(bound - sum(abs(row[j]) for row in rows)
                          for j, bound in enumerate(decision))
                if gap <= 0:
                    raise ArithmeticError(f"Bernstein comparison inconclusive at {counts}")
                smallest_gap = gap if smallest_gap is None else min(smallest_gap, gap)
                checked += 1
    if checked != 3118:
        raise AssertionError(checked)
    error = parity_error_at_one_tenth(experiment, parity)
    print(f"k={draws} alternatives={checked} integer_gap={smallest_gap} error_at_1_10={error}")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in {str(k) for k in range(2, 10)}:
        raise SystemExit("usage: python3 noisy_binary_tag_all_noise.py k    (2 <= k <= 9)")
    main(int(sys.argv[1]))
