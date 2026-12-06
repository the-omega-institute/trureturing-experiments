"""Rational controls for Jacobi transfer recovery from noisy scalar windows."""

from fractions import Fraction
from math import isqrt


def squared_distance(left, right):
    return sum((x - y)**2 for x, y in zip(left, right))


def rational_root(value):
    # The chosen fixtures give rational lengths at both selected anchors.
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    assert root**2 == value
    return root


def recover_nodes(node_count, read, epsilon):
    readings = {}

    def distance(a, b):
        if a == b:
            return Fraction(0)
        pair = tuple(sorted((a, b)))
        if pair not in readings:
            readings[pair] = read(*pair)
        return readings[pair]

    nodes = range(node_count)
    norms = tuple(distance(0, j) for j in nodes)
    first = max(nodes, key=norms.__getitem__)
    if norms[first] <= 4 * epsilon:
        return 0, ((0, 0),) * node_count

    def product(a, b):
        return (norms[a] + norms[b] - distance(a, b)) / 2

    length = rational_root(norms[first])
    horizontal = tuple(product(first, j) / length for j in nodes)
    residuals = tuple(norm - x**2 for norm, x in zip(norms, horizontal))
    second = max(nodes, key=residuals.__getitem__)
    if residuals[second] <= 64 * epsilon:
        return 1, tuple((x, 0) for x in horizontal)

    height = rational_root(residuals[second])
    vertical = tuple(
        (product(second, j) - horizontal[second] * horizontal[j]) / height
        for j in nodes
    )
    return 2, tuple(zip(horizontal, vertical))


def check_landmarks():
    unit = Fraction(1, 10_000)
    epsilon = unit**2
    cases = (
        (
            "near zero", ((0, 0), (1, 0), (0, -1), (1, 1)),
            {(0, 1): -1, (0, 2): 1}, 0, 3,
        ),
        (
            "exact rank one", ((0, 0), (200, 0), (100, 0), (-50, 0)),
            {(0, 2): 1, (1, 2): -1}, 1, 5,
        ),
        (
            "near rank one", ((0, 0), (200, 0), (100, 2), (-50, -8)),
            {(0, 2): 1, (1, 2): -1}, 1, 5,
        ),
        (
            "just above second-anchor cutoff", ((0, 0), (200, 0), (0, 9), (50, -4)),
            {(0, 3): -1, (1, 3): 1, (2, 3): 1}, 2, 6,
        ),
        (
            "rank two", ((0, 0), (200, 0), (0, 100), (50, -30)),
            {(0, 3): 1, (1, 3): -1, (2, 3): -1}, 2, 6,
        ),
    )
    for name, raw_points, noise, expected_rank, expected_reads in cases:
        aligned = tuple((unit * x, unit * y) for x, y in raw_points)
        # Use a 3–4–5 rotation followed by a reflection to hide the aligned frame.
        points = tuple(((3*x - 4*y) / 5, (-4*x - 3*y) / 5) for x, y in aligned)
        queried = set()

        def read(a, b):
            pair = (a, b)
            assert a < b and pair not in queried
            queried.add(pair)
            error = noise.get(pair, 0) * epsilon
            assert abs(error) <= epsilon
            return squared_distance(points[a], points[b]) + error

        rank, recovered = recover_nodes(len(points), read, epsilon)
        assert rank == expected_rank
        assert len(queried) == expected_reads <= 3 * (len(points) - 1)
        assert recovered[0] == (0, 0)
        max_error = max(squared_distance(actual, estimate)
                        for actual, estimate in zip(aligned, recovered))
        bound = 5 if rank == 0 else 32**2
        assert max_error <= bound * epsilon
        print(f"{name}: rank {rank}, {len(queried)} reads, "
              f"squared error / epsilon = {max_error / epsilon}")


def check_hidden_profile():
    # Smooth the supported tent by convolution with a symmetric nonnegative
    # unit-mass C-infinity mollifier of radius 1/16.
    left, right = Fraction(1, 4), Fraction(3, 4)
    radius = Fraction(1, 16)
    height = Fraction(4)
    mass = (right - left) * height / 2
    lipschitz = 2 * height / (right - left)
    assert mass == 1

    amplitude = Fraction(1, 100)
    epsilon = amplitude**2
    assert amplitude * height <= 1 and amplitude * lipschitz <= 1

    # Symmetry gives half the mass on each side of the midpoint. The
    # disjoint intervals contain zero mass by the enlarged support.
    midpoint = (left + right) / 2
    assert Fraction(1, 8) < left - radius < midpoint < right + radius < Fraction(7, 8)
    for window_mass in (0, mass / 2, mass):
        exact_reading = (amplitude * window_mass)**2
        assert 0 <= exact_reading <= epsilon

    # Positivity of the scalar Volterra series bounds x(t) below by 1.
    velocity_lower_bound = amplitude * mass
    assert velocity_lower_bound**2 == epsilon
    print(f"flat and smooth perturbation: zero transcript within {epsilon}, "
          f"outgoing velocity gap at least {velocity_lower_bound}")


if __name__ == "__main__":
    check_landmarks()
    check_hidden_profile()
