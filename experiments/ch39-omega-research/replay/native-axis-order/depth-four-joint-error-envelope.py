"""Certify the optimal joint height and absolute probability error thresholds.

Run with python-flint 0.9.0 beside depth-four-height-tolerance.py. For unit
amplitude the admissible error is strictly below half the minimum distance
between the twelve closed reachable intervals. Multiply that threshold by the
positive calibrated amplitude. Each possible frame has its own unknown error.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from importlib import import_module
from itertools import product

from flint import arb, ctx, fmpq

height_model = import_module("depth-four-height-tolerance")
model = height_model.model
WINNERS = (
    ((7, 5), (6, 3)), ((5, 6), (5, 2)), ((5, 6), (3, 2)),
    ((5, 3), (2, 1)), ((5, 3), (1, 2)),
)
SWITCH_BOXES = (
    ("0.0334", "0.0336"), ("0.0968", "0.0970"),
    ("0.3142", "0.3144"), ("0.4403", "0.4405"),
)


def ball(rational):
    return arb(fmpq(rational.numerator, rational.denominator))


def minimum(values):
    values = iter(values)
    result = next(values)
    for value in values:
        result = result.min(value)
    return result


@dataclass
class Mode:
    rate: arb
    lines: list
    coefficients: list

    def half_gap(self, h):
        phase = self.rate * h
        if phase > arb.pi() / 2:
            return arb(0)
        assert phase < arb.pi() / 2
        loss = 1 - phase.cos()
        return minimum(a - b * loss for a, b, _ in self.lines).max(arb(0)) / 2

    def derivative_on(self, left, right):
        phase = self.rate * ball(left).union(ball(right))
        assert phase > 0 and phase < arb.pi() / 2
        loss = 1 - phase.cos()
        intervals = [(a - b * loss, -b * self.rate * phase.sin() / 2)
                     for a, b, _ in self.lines]
        gap = minimum(value for value, _ in intervals)
        assert gap > 0
        active = [slope for value, slope in intervals if value.overlaps(gap)]
        result = active[0]
        for slope in active[1:]:
            result = result.union(slope)
        return result


def catalog():
    cells = range(model.CELLS)
    counts = {(i, j): Counter(model.side_word(i, j, k) for k in cells)
              for i, j in product(cells, repeat=2)}
    ends = sorted(set().union(*counts.values()))
    tables = [[(i, j) for i, left in enumerate(ends)
               for j, right in enumerate(ends) if model.accepts(frame, left, right)]
              for frame in model.FRAMES]
    measures = {o: model.side_measure(o, counts, ends) for o in model.ORDERS}
    has_tie = height_model.exact_tie_checker(counts, ends, tables)
    modes = {}
    ties = 0
    for setting in product(model.ORDERS, repeat=2):
        coefficients = height_model.normalized_coefficients(setting, measures, tables)
        order = sorted(range(len(coefficients)), key=lambda i: float(coefficients[i]))
        lines = []
        for i, j in zip(order, order[1:]):
            x, y = coefficients[i], coefficients[j]
            if not y > x:
                assert has_tie(setting), setting
                ties += 1
                break
            # Left-to-right separation of adjacent reachable intervals before contact.
            slope = y.max(arb(0)) + (-x).max(arb(0))
            assert slope > 0
            lines.append((y-x, slope, (i, j)))
        else:
            modes[setting] = Mode(height_model.frequency(setting), lines, coefficients)
    assert len(modes) + ties == 8**4
    return modes, ties


def certify_region(modes, expected, left, right, rivals, depth=0):
    # Every mode's gap decreases up to first contact and stays zero afterwards.
    # One winner's value at the right edge therefore excludes every rival whose
    # value at the left edge is smaller, over the whole closed cell.
    upper_h = ball(right)
    lower_bound = modes[expected[0]].half_gap(upper_h)
    for candidate in expected[1:]:
        lower_bound = lower_bound.max(modes[candidate].half_gap(upper_h))
    lower_h = ball(left)
    still_possible = [s for s in rivals if not lower_bound > modes[s].half_gap(lower_h)]
    if not still_possible:
        return 1
    assert depth < 80, (left, right, still_possible)
    mid = (left + right) / 2
    return (certify_region(modes, expected, left, mid, still_possible, depth+1)
            + certify_region(modes, expected, mid, right, still_possible, depth+1))


def locate_switch(first, second, left, right):
    def difference(h):
        return first.half_gap(ball(h)) - second.half_gap(ball(h))

    # Both lower envelopes are Lipschitz on this closed box. The derivative
    # inequality holds on each smooth branch and thus almost everywhere.
    assert first.derivative_on(left, right) < second.derivative_on(left, right)
    assert difference(left) > 0 and difference(right) < 0
    while right - left > Fraction(1, 10**24):
        middle = (left + right) / 2
        sign = difference(middle)
        if sign > 0:
            left = middle
        else:
            assert sign < 0
            right = middle
    return ball(left).union(ball(right)), first.half_gap(ball(left)).union(first.half_gap(ball(right)))


def main():
    ctx.prec = 192
    modes, ties = catalog()
    print("Distinct frames / settings with an exact tie:", len(modes), ties)
    # The two exact symmetry operations in model.symmetry_orbit permute the
    # twelve frame coefficients (conjugate the frame, or rotate the first two
    # axes and reflect the unused Haar coordinate). Within the H=0 winning
    # orbit, the smallest log-frequency is strictly best whenever H>0 and
    # the margin is positive, as every line has strictly positive slope.
    first = WINNERS[0]
    orbit = model.symmetry_orbit(*first)
    for setting in orbit - {first}:
        assert modes[first].rate < modes[setting].rate
        del modes[setting]
    print("At zero height error:", sorted(orbit), modes[first].half_gap(arb(0)))
    # The same adjacent pair supplies the entire first branch. Every other
    # affine gap is strictly larger at both ends of this loss interval.
    rate = modes[first].rate
    last_loss = 1 - (rate * ball(Fraction(SWITCH_BOXES[0][1]))).cos()
    a, b, pair = next(line for line in modes[first].lines if line[2] == (6, 7))
    for intercept, slope, other in modes[first].lines:
        if other != pair:
            assert intercept > a and intercept - slope * last_loss > a - b * last_loss
    print("First branch: half of a - b*(1-cos(rate*H))", a, b, rate, pair)
    left = Fraction(0)
    leaves = 0
    for i, (low, high) in enumerate(SWITCH_BOXES):
        low, high = Fraction(low), Fraction(high)
        winner, successor = WINNERS[i:i+2]
        leaves += certify_region(modes, [winner], left, low, set(modes)-{winner})
        leaves += certify_region(modes, [winner, successor], low, high,
                                 set(modes)-{winner, successor})
        h, margin = locate_switch(modes[winner], modes[successor], low, high)
        print("Switch", winner, "to", successor, "H", h, "eta / amplitude", margin)
        left = high
    winner = WINNERS[-1]
    end = Fraction(6)
    leaves += certify_region(modes, [winner], left, end, set(modes)-{winner})
    assert all(mode.half_gap(ball(end)) == 0 for s, mode in modes.items() if s != winner)
    # The three discarded copies of the initial optimum must also have collided.
    assert modes[first].half_gap(ball(end)) == 0
    final = modes[winner]
    radius, pairs = height_model.radii_at_distinct_frames(final.coefficients, final.rate)
    assert radius > ball(end) and pairs == [(3, 6)]
    print("Terminal contact", radius, "frames", [model.FRAMES[i] for i in pairs[0]])
    print("Certified closed subintervals up to H=6:", leaves)


if __name__ == "__main__":
    main()
