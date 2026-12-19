"""Replay coherent-state mean and spectral-floor comparisons."""

import cmath
import math
from pathlib import Path
import sys


def inner(first, second):
    return sum(left.conjugate() * right for left, right in zip(first, second, strict=True))


def distance_squared(first, second):
    return sum(abs(left - right) ** 2 for left, right in zip(first, second, strict=True))


def simpson(function, stop, intervals=128):
    spacing = stop / intervals
    odd = math.fsum(function(index * spacing) for index in range(1, intervals, 2))
    even = math.fsum(function(index * spacing) for index in range(2, intervals, 2))
    return (spacing / 3) * (function(0.0) + function(stop) + 4 * odd + 2 * even)


def soft_overlap(q):
    """Top singular value between span {|0>, |1>} and its Weyl image."""
    displacement = math.sqrt(q)
    entries = ((1, -displacement), (displacement, 1 - q))
    gram = [
        [sum(entries[row][left] * entries[row][right] for row in range(2))
         for right in range(2)] for left in range(2)
    ]
    eigenvalue = (
        gram[0][0] + gram[1][1]
        + math.hypot(gram[0][0] - gram[1][1], 2 * gram[0][1])
    ) / 2
    return math.exp(-q / 2) * math.sqrt(eigenvalue)


def verify_means():
    first = (0.1 + 0.32j, -0.35j)
    second = (0.9 - 0.21j, 0.16)
    difference = tuple(right - left for left, right in zip(first, second, strict=True))
    delta = math.sqrt(inner(difference, difference).real)
    tangent = tuple(value / delta for value in difference)
    normal = tuple(1j * value for value in tangent)
    for first_radius, second_radius in ((0, delta), (delta / 2, delta / 2), (delta, 0),
                                        (delta, delta), (2 * delta, delta), (1.5 * delta, 1.3 * delta)):
        axial = (first_radius**2 - second_radius**2 + delta**2) / (2 * delta)
        transverse = math.sqrt(max(0, first_radius**2 - axial**2))
        center = tuple(value + axial * direction + transverse * orthogonal
                       for value, direction, orthogonal in zip(first, tangent, normal, strict=True))
        assert math.isclose(distance_squared(center, first), first_radius**2, abs_tol=1e-12)
        assert math.isclose(distance_squared(center, second), second_radius**2, abs_tol=1e-12)
    for weight in (0.17, 0.5, 0.83):
        center = tuple(weight * left + (1 - weight) * right for left, right
                       in zip(first, second, strict=True))
        expected = weight * (1 - weight) * delta**2
        value = weight * distance_squared(center, first) + (1 - weight) * distance_squared(center, second)
        assert math.isclose(value, expected, abs_tol=1e-12)
        trial = (center[0] + 0.3j, center[1] - 0.13)
        value = weight * distance_squared(trial, first) + (1 - weight) * distance_squared(trial, second)
        assert math.isclose(value, expected + distance_squared(trial, center), abs_tol=1e-12)


def verify_projections():
    first = (0.1, -0.35j)
    second = (0.9 - 0.21j, 0.16)
    overlap = cmath.exp(
        -(inner(first, first).real + inner(second, second).real) / 2 + inner(first, second)
    )
    positive_overlap = math.exp(-distance_squared(first, second) / 2)
    assert math.isclose(abs(overlap), positive_overlap, abs_tol=1e-12)
    first_ground = (1, 0)
    second_ground = (positive_overlap, math.sqrt(1 - positive_overlap**2))
    norm = math.sqrt(2 + 2 * positive_overlap)
    state = tuple((left + right) / norm for left, right in zip(first_ground, second_ground, strict=True))
    for ground in (first_ground, second_ground):
        assert math.isclose(abs(inner(ground, state)) ** 2, (1 + positive_overlap) / 2, abs_tol=1e-12)

    for q in (0.002, 0.023, 0.17, 0.43):
        overlap = soft_overlap(q)
        closed_form = math.exp(math.asinh(q / 2) - q / 2)
        assert math.isclose(overlap, closed_form, abs_tol=1e-14)
        upper_overlap = soft_overlap(q * (1 - 2**-3))
        assert overlap < upper_overlap < 1
        if q < 0.025:
            assert math.isclose(-math.log(overlap) / q**3, 1 / 48, rel_tol=0.001)
        assert 1 - q**2 / 8 <= overlap <= 1 + 1e-14
        full_distance_sq = 0.83
        hard_overlap = math.exp(-(full_distance_sq - q) / 2)
        full_overlap = hard_overlap * overlap
        assert math.exp(-full_distance_sq / 2) <= full_overlap <= hard_overlap + 1e-14
        assert abs(math.log(full_overlap) + full_distance_sq / 2 - q / 2) < q**2 / 8


def compact_spectrum(momentum):
    if momentum == 0:
        return 1.0
    half = momentum / 2
    return (math.sin(half) / half) ** 8


def verify_moments():
    # Differences of translates of the unit-integral cubic spline. The second uses
    # the equal mixture of translated copies at +a and -a, minus the centered copy.
    lag = 2.5
    for epsilon in (0.008, 0.013, 0.027):
        first = simpson(lambda k: compact_spectrum(k) * (2 * math.sin(lag * k / 2)) ** 2, epsilon)
        second = simpson(lambda k: compact_spectrum(k) * (2 * math.sin(lag * k / 2) ** 2) ** 2, epsilon)
        assert math.isclose(first / epsilon**3, lag**2 / 3, rel_tol=0.002)
        assert math.isclose(second / epsilon**5, lag**4 / 20, rel_tol=0.002)


def main():
    if len(sys.argv) == 2:
        pinned = Path(sys.argv[1]).read_text()
        for marker in (r"v_j=g_j/\lambda_j", r"W(-v_j)d\Gamma(\lambda_j)W(v_j)", r"d\nu(k)=c k^2"):
            assert marker in pinned, marker
    verify_means()
    verify_projections()
    verify_moments()
    print("32 mean-region, coherent-state, projection and soft-moment fixtures passed")


if __name__ == "__main__":
    main()
