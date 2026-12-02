"""Check degree-ten moment separation of six-clock mixtures under changes of frame.

The frame is one fixed unknown native Hurwitz ray. Two possible positive
amplitudes in [eta, 2 eta] have ratio in [1/2, 2]. Coordinates omit the common
nonzero height factor for each setting and use a common factor of one million.
The accompanying JSON stores separating polynomials on closed ratio intervals.
Run beside repeated-orthogonality-partition-law.py with python-flint 0.9.0.
"""

from collections import defaultdict
from fractions import Fraction
from importlib import import_module
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat

model = import_module("repeated-orthogonality-partition-law")
modes = model.three
gate = modes.gate


def frame_clouds():
    partitions = modes.partitions(6)
    arrays, _ = model.partition_coordinates(partitions)
    carriers = list(zip(*arrays, strict=True))
    cells = [(cell, gate.side_word(*cell)) for cell in product(range(gate.CELLS), repeat=3)]
    endpoints = sorted({word for _, word in cells})
    words = [(cell, endpoints.index(word)) for cell, word in cells]
    accepts = [[(i, j) for i, left in enumerate(endpoints) for j, right in enumerate(endpoints)
                if gate.accepts(frame, left, right)] for frame in gate.FRAMES]
    columns = []
    for mode in modes.MODES:
        left = modes.side_measure(mode[:3], words)
        right = modes.side_measure(mode[3:], words)
        columns.append([sum(left[i] * right[j] for i, j in pairs) for pairs in accepts])
    coefficients = list(zip(*columns, strict=True))
    assert len(partitions) == 203 and len(coefficients) == 12
    assert all(row[2] > 0 for row in carriers)
    assert all(not x.contains(0) for row in coefficients for x in row)
    signs = [row[2] > 0 for row in coefficients]
    assert signs.count(True) == 6
    # The exceptional proportional pair is handled by the existing radial
    # certificate. Opposite third-coordinate signs already separate in degree one.
    unit = gate.FRAMES.index((1, 0, 0, 0))
    cyclic = gate.FRAMES.index((1, 1, 1, 1))
    pairs = {(i, j) for i, j in combinations(range(12), 2)
             if signs[i] == signs[j] and (i, j) != (unit, cyclic)}
    assert len(pairs) == 29
    clouds = [[tuple(c * z * 10**6 for c, z in zip(coefficient, carrier, strict=True))
               for carrier in carriers] for coefficient in coefficients]
    return pairs, clouds


def univariate(left, right, lo, hi, axis):
    assert 0 <= axis < 3
    intervals = [(row[axis].lower(), row[axis].upper(), 0) for row in left]
    for row in right:
        value = (row[axis] * lo).union(row[axis] * hi)
        intervals.append((value.lower(), value.upper(), 1))
    intervals.sort()
    _, edge, label = intervals[0]
    changes = 0
    for lower, upper, next_label in intervals[1:]:
        if label == next_label:
            edge = max(edge, upper)
        else:
            assert edge < lower
            edge, label = upper, next_label
            changes += 1
    # Choose one root in each strict gap between successive sign classes.
    assert 1 <= changes <= 10


def chebyshev(value, degree):
    terms = [arb(1), value]
    for _ in range(2, degree + 1):
        terms.append(2 * value * terms[-1] - terms[-2])
    return terms


def multivariate(left, right, lo, hi, bounds_lo, bounds_hi, degree, nums, denom, inverse):
    assert len(bounds_lo) == len(bounds_hi) == 3
    assert all(a < b for a, b in zip(bounds_lo, bounds_hi, strict=True))
    assert 1 <= degree <= 10 and denom > 0
    powers = [m for m in product(range(degree + 1), repeat=3) if sum(m) <= degree]
    terms = [(exponents, arb(fmpq(num, denom)))
             for exponents, num in zip(powers, nums, strict=True) if num]

    def evaluate(row, scale):
        coords = [chebyshev((32 * scale * z - (a + b)) / (b - a), degree)
                  for z, a, b in zip(row, bounds_lo, bounds_hi, strict=True)]
        return sum(c * coords[0][i] * coords[1][j] * coords[2][k] for (i, j, k), c in terms)

    assert all(evaluate(row, 1) > 0 for row in left)
    # The restriction to each radial line has degree at most ten. Exactly
    # invert the degree-ten collocation matrix before enclosing the product.
    samples = arb_mat([[evaluate(row, lo + (hi - lo) * fmpq(k, 10)) for row in right]
                       for k in range(11)])
    assert all(x < 0 for x in (inverse * samples).entries())


def main():
    ctx.prec = 192
    pairs, clouds = frame_clouds()
    mesh = [fmpq(k, 10) for k in range(11)]
    inverse = arb_mat(fmpq_mat([[comb(10, k) * t**k * (1 - t)**(10 - k)
                                 for k in range(11)] for t in mesh]).inv())
    witnesses = json.loads(Path(__file__).with_name("unknown-frame-separators.json").read_text())
    coverage = defaultdict(list)
    for i, j, a, b, *certificate in witnesses:
        assert (i, j) in pairs
        a, b = Fraction(a), Fraction(b)
        assert Fraction(1, 2) <= a < b <= 2
        lo, hi = (arb(fmpq(x.numerator, x.denominator)) for x in (a, b))
        if len(certificate) == 1:
            univariate(clouds[i], clouds[j], lo, hi, *certificate)
        else:
            multivariate(clouds[i], clouds[j], lo, hi, *certificate, inverse)
        coverage[i, j].append((a, b))
    assert set(coverage) == pairs
    for segments in coverage.values():
        end = Fraction(1, 2)
        for left, right in sorted(segments):
            assert left <= end
            end = max(end, right)
        assert end == 2
    print(len(witnesses), "closed separator intervals cover all", len(pairs), "frame pairs")


if __name__ == "__main__":
    main()
