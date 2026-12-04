"""Bound the ordered Robin minimizer's posterior given its unordered slot record.

Run python3 robin-unordered-posterior.py [--window 8|12] with python-flint 0.9.0.
Weights use a 768-bit dyadic grid. Spherical effects use 1536-bit Arb balls.
"""

import argparse
from fractions import Fraction
from itertools import product
from math import ceil, floor, isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

geometry = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))
effect, norm, minimum = (geometry[name] for name in ("effect", "norm", "minimum"))
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
GRID = 1 << 768
MINIMIZER = 1131030711431745008418630563632992218308836111439341684982478423897082866369334134007616743082177118428586153280000


def compatible(gate):
    transposed = 8 * (gate % 8) + gate // 8
    return (gate,) if gate == transposed else (gate, transposed)


def append_gate(row, gate):
    a, b, c = row
    for shift in (4, 2, 0):
        quadrant = (gate >> shift) & 3
        if quadrant == 0:
            a, b, c = a, a + b, c + a
        elif quadrant == 1:
            a, b, c = a + b, b, b + c
        elif quadrant == 2:
            a, b, c = c + a, b + c, c
        else:
            a, b, c = a + b, b + c, c + a
    return a, b, c


def matrix(word):
    rows = ROOT
    for gate in word:
        rows = tuple(append_gate(row, gate) for row in rows)
    return rows


def determinant(gate):
    return 1 << sum(((gate >> shift) & 3) == 3 for shift in (4, 2, 0))


def initial_box(word):
    """Bound each density on the entire initial cell, times its planar area."""
    rows = matrix(word)
    sums = tuple(map(sum, zip(*rows)))
    area = Fraction(prod(map(determinant, word)), prod(sums))
    coordinates = [[Fraction(x, total) for x, total in zip(row, sums)] for row in rows]
    low = tuple(map(min, coordinates))
    high = tuple(map(max, coordinates))

    def lower_sqrt(q):
        return Fraction(isqrt(q.numerator * GRID**2 // q.denominator), GRID)

    # Every point on the simplex has norm >= 1/sqrt(3), including boundary cells.
    norm_min = lower_sqrt(max(Fraction(1, 3), sum(x*x for x in low)))
    norm_max = lower_sqrt(sum(x*x for x in high)) + Fraction(1, GRID)
    lower = [area / (2 * norm_max**3)] + [area * x / (2 * norm_max**4) for x in low]
    upper = [area / (2 * norm_min**3)] + [area * x / (2 * norm_min**4) for x in high]
    return tuple(floor(x * GRID) for x in lower) + tuple(ceil(x * GRID) for x in upper)


def area_ratio(rows, gate, earlier_frames):
    """Bound the child/parent planar area ratio for any earlier prefix."""
    child = [append_gate(row, gate) for row in rows]
    if any(0 in row for row in child):
        # The earlier column sums lie in [1, 8**earlier_frames]. For a ratio
        # of linear forms with positive denominator, the box corners suffice.
        rows = corner_rows(rows, earlier_frames)
        child = [append_gate(row, gate) for row in rows]
    lower = upper = determinant(gate)
    for parent_col, child_col in zip(zip(*rows), zip(*child)):
        ratios = [Fraction(a, b) for a, b in zip(parent_col, child_col)]
        lower *= min(ratios)
        upper *= max(ratios)
    return lower, upper


def corner_rows(rows, earlier_frames):
    columns = tuple(zip(*rows))
    corners = product((1, 8**earlier_frames), repeat=3)
    return [tuple(sum(a * b for a, b in zip(corner, column)) for column in columns)
            for corner in corners]


def scaled_box(box, lower, upper):
    lo = tuple(x * lower.numerator // lower.denominator for x in box[:4])
    hi = tuple(-(-x * upper.numerator // upper.denominator) for x in box[4:])
    return lo + hi


def state_layers(word, window, depths):
    """Sum compatible cells, retaining just their ordered window of recent gates."""
    choices = [compatible(gate) for gate in word]
    states = {w: initial_box(w) for w in product(*choices[:window])}
    for depth in range(window, len(word) + 1):
        if depth in depths:
            yield depth, states
        if depth == len(word):
            break
        following = {}
        for suffix, box in states.items():
            rows = matrix(suffix)
            for gate in choices[depth]:
                lo, hi = area_ratio(rows, gate, depth - window)
                key = suffix[1:] + (gate,)
                values = scaled_box(box, lo, hi)
                if key in following:
                    values = tuple(a + b for a, b in zip(following[key], values))
                following[key] = values
        states = following


def future_bounds(word, states, window):
    """Uniform upper bounds after any common measurable continuation of positive mass."""
    target = tuple(map(sum, zip(*matrix(word))))
    scaled = [0] * 8
    for suffix, box in states.items():
        rows = matrix(suffix)
        if any(0 in row for row in rows):
            rows = corner_rows(rows, len(word) - window)
        # For a simplex vertex k, bound prod_i [(c_i/a_i)/(c_k/a_k)].
        # Here c is an unknown compatible row and a is the target row.
        factors = []
        for k in range(3):
            factor = Fraction(1)
            for i in range(3):
                factor *= min(Fraction(row[i] * target[k], row[k] * target[i])
                              for row in rows)
            factors.append(factor)
        weight = min(factors)
        assert weight > 0
        # The same lower factor scales the entire positive effect. Its vector
        # has to be enclosed on both sides with that single factor.
        scaled = [a + b for a, b in zip(scaled, scaled_box(box, weight, weight))]
    denominator, _, area_lower, _ = effect_bounds(scaled)
    _, numerator, _, area_upper = effect_bounds(initial_box(word))
    assert denominator[0] > norm(denominator[1]) and numerator[0] > norm(numerator[1])
    return area_upper / area_lower, 1 / minimum(denominator, numerator, 1)


def ordered_effect(word):
    return effect(tuple(zip(*matrix(word))))


def effect_bounds(box):
    values = [arb(x) / GRID for x in box]
    lower_area, *lower_vector = values[:4]
    upper_area, *upper_vector = values[4:]
    middle = [(a + b) / 2 for a, b in zip(lower_vector, upper_vector)]
    radius = norm([(b - a) / 2 for a, b in zip(lower_vector, upper_vector)])
    lower = lower_area - radius, middle
    upper = upper_area + radius, middle
    return lower, upper, lower_area, upper_area


def describe(label, lower, upper):
    print(f"{label}: {lower.str(13)} .. {upper.str(13)}")


def calibrate():
    # Include zeros in the coordinate boxes and descendant matrices, diagonal
    # slots and merging histories. Compare against direct spherical integration.
    for word in ((0, 0, 0), (0, 1, 8, 1), (12, 33, 0, 17)):
        _, states = next(state_layers(word, 1, {len(word)}))
        box = tuple(map(sum, zip(*states.values())))
        entries = []
        for ordered in product(*(compatible(gate) for gate in word)):
            vertices = ROOT
            for gate in ordered:
                for shift in (4, 2, 0):
                    vertices = geometry["children"](vertices)[(gate >> shift) & 3]
            area, vector = effect(vertices)
            entries.append([area, *vector])
        for i, total in enumerate(map(sum, zip(*entries))):
            assert arb(box[i]) / GRID <= total <= arb(box[i + 4]) / GRID


def certify(window):
    ctx.prec = 1536
    calibrate()
    address = MINIMIZER
    digits = []
    while address > 1:
        address, gate = divmod(address, 64)
        digits.append(gate)
    word = tuple(reversed(digits))
    assert address == 1 and len(word) == 63 and word[-1] == 0
    unions = {}
    for depth, states in state_layers(word, window, {62, 63}):
        box = tuple(map(sum, zip(*states.values())))
        ordered = ordered_effect(word[:depth])
        lower, upper, area_lo, area_hi = unions[depth] = effect_bounds(box)
        assert lower[0] > norm(lower[1])
        count = prod(len(compatible(g)) for g in word[:depth])
        print(f"depth={depth}  window={window}  fair_posterior=1/{count}")
        describe("union solid angle", area_lo, area_hi)
        describe("mixed-state posterior", ordered[0] / area_hi, ordered[0] / area_lo)
        describe("minimum posterior", minimum(ordered, upper, 1), minimum(ordered, lower, 1))
        # The largest Rayleigh quotient is the reciprocal of the reverse minimum.
        describe("maximum posterior", 1 / minimum(upper, ordered, 1),
                 1 / minimum(lower, ordered, 1))
        neutral, any_state = future_bounds(word[:depth], states, window)
        if window == 12:
            assert neutral < arb(1313) / 10**22 and any_state < arb(2446) / 10**22
        print(f"any future suffix, mixed-state upper bound: {neutral.str(13)}")
        print(f"any future suffix, all-state upper bound: {any_state.str(13)}")
    parent_lo, parent_hi, parent_area_lo, parent_area_hi = unions[62]
    child_lo, child_hi, child_area_lo, child_area_hi = unions[63]
    describe("unordered zero given parent, mixed state", child_area_lo / parent_area_hi,
             child_area_hi / parent_area_lo)
    describe("unordered zero given parent, all states", minimum(child_lo, parent_hi, 1),
             1 / minimum(parent_lo, child_hi, 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--window", type=int, choices=(8, 12), default=12)
    certify(parser.parse_args().window)
