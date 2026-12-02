#!/usr/bin/env python3
"""Replay exact A4 character moments and enclose the relative four-dimensional terms."""

from collections import Counter
from itertools import product
from math import comb, factorial

from flint import arb, ctx


N = 5
M_KK = 2 * 10**16
# Ordinal, signed difference-clock bounds in turns. Source: 32a07d2270399ed20447eff0fbadfecd4c3d6b36.
ANGLE_BOXES = (
    (1665780304, "-9.33795355399e-8", "-9.33795355397e-8"),
    (2852211511, "9.34152325953e-8", "9.34152325955e-8"),
)
# Charge 6Y, weak dimension, color dimension, copies, bare mass in GeV.
FIELDS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
# Ascending powers of a=h+10 for the angle-independent normalized moments at c=1.
POLYNOMIALS = ((1,), (0, 1), (10, 0, 1), (0, 30, 0, 1), (270, 0, 60, 0, 1))
ZERO = (0,) * N
STEPS = tuple(tuple(direction if j == i else 0 for j in range(N))
              for i in range(N) for direction in (-1, 1))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def characters(period):
    return tuple((*head, -sum(head) % period) for head in product(range(period), repeat=N - 1))


def check_character_moments(period, modes):
    """Enumerate walks and check the annihilator against the direct label set."""
    walks = Counter({ZERO: 1})
    for moving in range(period + 1):
        projected = Counter()
        for frequency, count in walks.items():
            in_annihilator = all((value - frequency[-1]) % period == 0 for value in frequency)
            trivial = all(sum(x * y for x, y in zip(mode, frequency)) % period == 0
                          for mode in modes)
            require(in_annihilator == trivial, "direct character kernel")
            if in_annihilator:
                projected[frequency] = count
        expected = Counter({ZERO: POLYNOMIALS[moving][0]}) if moving % 2 == 0 else Counter()
        if moving == period:
            expected.update({tuple(period * value for value in step): 1 for step in STEPS})
        require(projected == expected, f"character counts for L={period}, steps={moving}")
        for order in range(moving, period + 1):
            coefficient = comb(order, moving) * (-1)**moving * projected[ZERO]
            require(coefficient == POLYNOMIALS[order][order - moving], "moment polynomial coefficient")
        if moving < period:
            following = Counter()
            for frequency, count in walks.items():
                for step in STEPS:
                    following[tuple(x + y for x, y in zip(frequency, step))] += count
            walks = following


def spectrum(period, modes, h, angle, pi):
    """Return eigenvalues and their derivatives with respect to the charged angle in turns."""
    rate = 2 * pi / period
    offsets = (angle, -angle, arb(0), arb(0), arb(0))
    bands = []
    for coordinate, offset in enumerate(offsets):
        phases = [rate * (label + offset) for label in range(period)]
        values = [4 * (phase / 2).sin()**2 for phase in phases]
        direction = (1, -1, 0, 0, 0)[coordinate]
        slopes = [direction * 2 * rate * phase.sin() for phase in phases]
        bands.append(tuple(zip(values, slopes)))
    levels = []
    for mode in modes:
        values, slopes = zip(*(band[label] for band, label in zip(bands, mode)))
        levels.append((h + sum(values), sum(slopes)))
    return tuple(levels)


def check_spectral_moments(period, h, angle, pi, levels):
    a = h + 2 * N
    for order in range(period + 1):
        predicted = sum(coefficient * a**power
                        for power, coefficient in enumerate(POLYNOMIALS[order]))
        if order == period:
            predicted += 2 * (-1)**order * (N - 2 + 2 * (2 * pi * angle).cos())
        observed = sum(level**order for level, _ in levels)
        require((observed - period**(N - 1) * predicted).contains(0),
                f"direct spectral moment for L={period}, k={order}")


def log_sum(power, center, interval, displacement):
    """Enclose the sum by evaluating its derivative over the whole input box."""
    value = sum(level**power * level.log() for level, _ in center)
    derivative = sum(slope * level**(power - 1) * (1 + power * level.log())
                     for level, slope in interval)
    return value + displacement * derivative


def report(label, value, bounds):
    lower, upper = map(arb, bounds)
    require(lower < value < upper, f"{label}: {value.str(30)}")
    print(f"{label} in ({bounds[0]}, {bounds[1]})")


def main():
    ctx.prec, ctx.threads = 256, 1
    pi = arb.pi()
    input_boxes = []
    for ordinal, lower, upper in ANGLE_BOXES:
        left, right = arb(lower), arb(upper)
        require(left < right and (right < 0 or left > 0), "signed input box")
        input_boxes.append(left.union(right))
        print(f"n={ordinal}, d in ({lower}, {upper}) turns")
    first, second = map(abs, input_boxes)
    require(0 < first < second and 6 * second < arb(1) / 2, "folded angle ordering for every charge")
    require(sum(w * color * copies for _, w, color, copies, _ in FIELDS) == 168,
            "complex component count")
    # These bounds are on normalized quantities with c=M_KK^2 in physical units.
    heat_bounds = (("5.2817076e-12", "5.2817078e-12"),
                   ("8.9128816e-12", "8.9128820e-12"),
                   ("7.0422768e-12", "7.0422771e-12"))
    newton_bounds = (("-2.711639e-13", "-2.711638e-13"),
                     ("-1.139832e-13", "-1.139831e-13"),
                     ("-6.241144e-14", "-6.241142e-14"))
    vacuum_bounds = {3: ("7.203265e-15", "7.203266e-15"),
                     4: ("9.915100e-16", "9.915103e-16")}
    for period, heat_box, newton_box in zip((2, 3, 4), heat_bounds, newton_bounds):
        modes = characters(period)
        require(len(set(modes)) == period**(N - 1), "mode count")
        check_character_moments(period, modes)
        heat_coefficient = arb(0)
        logarithmic_sums = [arb(0)] * 3
        powers = (0, 1) if period == 2 else (1, 2)
        for charge, weak, color, copies, mass in FIELDS:
            h = (arb(mass) / M_KK)**2
            multiplicity = weak * color * copies
            x, y = abs(charge) * first, abs(charge) * second
            # Two twisted coordinates contribute the same cosine difference.
            cosine_difference = 2 * (pi * (x + y)).sin() * (pi * (y - x)).sin()
            heat_coefficient += multiplicity * 4 * len(modes) * cosine_difference / factorial(period)
            row_sums = []
            for angle in (x, y):
                midpoint = angle.mid()
                center = spectrum(period, modes, h, midpoint, pi)
                interval = spectrum(period, modes, h, angle, pi)
                require(all(level > 0 for level, _ in interval), "strict spectral mass gap")
                check_spectral_moments(period, h, midpoint, pi, center)
                row_sums.append([log_sum(power, center, interval, angle - midpoint)
                                 for power in powers])
            for power, first_sum, second_sum in zip(powers, *row_sums):
                logarithmic_sums[power] += multiplicity * (second_sum - first_sum)
        print(f"L={period}, {len(modes)} modes per component, exact character moments k=0,...,{period}")
        report("  [t^L](K1-K2)/c^L", heat_coefficient, heat_box)
        report("  delta H/c", logarithmic_sums[1] / (6 * pi), newton_box)
        if period == 2:
            report("  log UV coefficient/c^2", heat_coefficient / (16 * pi**2),
                   ("3.3446802e-14", "3.3446806e-14"))
            report("  finite internal determinant ratio", logarithmic_sums[0].exp(),
                   ("1.13613461", "1.13613463"))
        else:
            report("  delta V/c^2", logarithmic_sums[2] / (32 * pi**2), vacuum_bounds[period])


if __name__ == "__main__":
    main()
