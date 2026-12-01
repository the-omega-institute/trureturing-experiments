#!/usr/bin/env python3
"""Exact finite arithmetic for the five coupled j=1 endpoint floors."""

from fractions import Fraction as F
from itertools import combinations, product


CHARGES = (1, -4, 2, -3, 6)
SPIN = (0, 0, F(1, 2), 0)
SHORT = (0, 0, 1, -1)
QUARTER = F(1, 4)
HALF = F(1, 2)
BASE = F(7, 40)
CUTOFF = F(39, 200)
RADIUS = F(1, 10)


def distance(charge, d):
    return abs((charge * d) % HALF - QUARTER)


def mass_squared(radius):
    return BASE + 2 * radius**2


def check_lattice_reduction():
    shift = tuple(F(1, 5) + component for component in SPIN)
    u, v = shift[:2]
    w = shift[2] + shift[3] - 1
    trial = mass_squared(QUARTER)
    assert trial == F(3, 10)
    # A nonzero offset of u or v, or any other offset of w, already exceeds trial.
    assert (1 - u)**2 > trial and (1 - v)**2 > trial
    assert abs(w) < HALF and (1 - abs(w))**2 / 2 > trial
    assert u*u + v*v + w*w/2 + (u + v + w)**2 == BASE
    # On n3+n4=-1, the half difference is n3+3/4. Reflection gives the other coset.
    half_difference = (shift[2] - shift[3] + 1) / 2
    assert (-half_difference) % 1 == QUARTER and half_difference % 1 == 3*QUARTER
    assert mass_squared(RADIUS) == CUTOFF


def lattice_floor(charge, d):
    # Balance each shifted coordinate. Outside [-1,1]^4 an individual square
    # exceeds 3/10, the known trial bound. This directly checks rational samples.
    values = []
    for sign in (-1, 1):
        shift = tuple((s + charge*d*e + F(sign, 5) + HALF) % 1 - HALF
                      for s, e in zip(SPIN, SHORT))
        for n in product(range(-1, 2), repeat=4):
            momentum = tuple(a + b for a, b in zip(n, shift))
            values.append(sum(a*a for a in momentum) + sum(momentum)**2)
    return min(values)


def order_statistic_arrangement():
    # Period 1/2 and reflection reduce the full circle to [0,1/4].
    magnitudes = tuple(map(abs, CHARGES))
    knots = sorted({F(j, 4*a) for a in magnitudes for j in range(a + 1)})
    points = set(knots)
    for left, right in zip(knots, knots[1:]):
        for a, b in combinations(magnitudes, 2):
            at_left = distance(a, left) - distance(b, left)
            at_right = distance(a, right) - distance(b, right)
            if at_left * at_right < 0:
                points.add((at_right*left - at_left*right) / (at_right - at_left))

    # On each refined cell each sorted distance is affine. Endpoints exhaust minima.
    rows = {d: sorted(distance(q, d) for q in CHARGES) for d in sorted(points)}
    assert len(knots) == 9 and len(rows) == 19
    witnesses = (F(1, 24), F(1, 8), F(1, 5), F(3, 14), F(1, 10))
    min_radii = tuple(min(column) for column in zip(*rows.values()))
    assert min_radii == (0, 0, F(1, 20), F(3, 28), F(3, 20))
    minima = tuple(map(mass_squared, min_radii))
    assert minima == (BASE, BASE, F(9, 50), F(97, 490), F(11, 50))
    for i, d in enumerate(witnesses):
        assert rows[d][i] == min_radii[i]
        assert all(lattice_floor(q, d) == mass_squared(distance(q, d)) for q in CHARGES)
        print(f"k={i+1} distance={min_radii[i]} squared_mass={minima[i]} d={d}")
    return minima


def cutoff_arrangement():
    windows = []
    for q in CHARGES:
        a = abs(q)
        for j in range(2*a):
            center = F(2*j + 1, 4*a)
            left, right = center - RADIUS/a, center + RADIUS/a
            assert 0 < left < right < 1
            windows.append((q, left, right))

    def passes_at(d):
        passed = [q for q, left, right in windows if left <= d <= right]
        assert len(passed) == len(set(passed))
        assert set(passed) == {q for q in CHARGES if distance(q, d) <= RADIUS}
        return len(passed)

    endpoints = sorted({F(0), F(1)} | {d for _, left, right in windows for d in (left, right)})
    assert len(windows) == 32 and len(endpoints) == 66
    closed_endpoint_max = max(passes_at(d) for d in endpoints)
    assert closed_endpoint_max == 3
    fractions = [F(0)] * 6
    for left, right in zip(endpoints, endpoints[1:]):
        fractions[passes_at((left + right) / 2)] += right - left
    assert fractions == [F(1, 10), F(1, 12), F(8, 15), F(17, 60), 0, 0]
    print("cutoff fractions k=0..5 =", ", ".join(map(str, fractions)))
    print(f"closed windows={len(windows)} open cells={len(endpoints)-1} "
          f"max at breakpoints={closed_endpoint_max}")


def main():
    if not __debug__:
        raise SystemExit("Run without Python optimization to verify the certificate.")
    check_lattice_reduction()
    minima = order_statistic_arrangement()
    cutoff_arrangement()
    margin = minima[3] - CUTOFF
    assert margin == F(29, 9800) > 0
    print(f"uniform fourth-floor margin = {margin}")


if __name__ == "__main__":
    main()
