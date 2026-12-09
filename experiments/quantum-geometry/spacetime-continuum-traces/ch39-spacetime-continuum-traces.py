"""Replay trace-translation identities and weighted Gaussian Fourier tails."""

from collections import Counter
from fractions import Fraction as F
from math import fsum, pi, sqrt


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def log_weight(coordinates, displacement, variances):
    return -sum(
        (2 * q * v + v**2) / (4 * variance)
        for q, v, variance in zip(coordinates, displacement, variances)
    )


def fiber_readout(coordinates):
    return sum(value * weight for value, weight in zip(coordinates, (F(3, 4), F(-1, 5), F(3, 7))))


def check_cocycle():
    variances = (F(1), F(1, 16), F(1, 81))
    point = (F(1, 3), F(-1, 2), F(3, 5))
    v = (F(1, 4), F(-2, 5), F(1, 7))
    w = (F(-1, 3), F(3, 8), F(-1, 10))
    nested = log_weight(point, v, variances) + log_weight(add(point, v), w, variances)
    assert nested == log_weight(point, add(v, w), variances)
    assert nested == log_weight(point, w, variances) + log_weight(add(point, w), v, variances)
    before, after = fiber_readout(point), fiber_readout(add(point, v))
    assert before - after == -fiber_readout(v)
    print(f"exact log cocycle={nested}, translated fiber difference={before - after}")


def captured_weight(radius):
    # For s0=7, E|q_k| times the order-three weight is sqrt(2/pi)/(1+|k|^2)^2.
    shells = Counter(
        i**2 + j**2 + k**2
        for i in range(-radius, radius + 1)
        for j in range(-radius, radius + 1)
        for k in range(-radius, radius + 1)
    )
    return sqrt(2 / pi) * fsum(count / (1 + square)**2 for square, count in shells.items())


def check_tail():
    initial = captured_weight(4)
    middle = captured_weight(8)
    later = captured_weight(16)
    assert 0 < later - middle < middle - initial
    for radius, increment in ((4, middle - initial), (8, later - middle)):
        analytic_tail_bound = sqrt(2 / pi) * (24 / radius + 2 / (3 * radius**3))
        assert increment < analytic_tail_bound
    print(f"weighted Gaussian tail increments={middle - initial:.8f}, {later - middle:.8f}")


if __name__ == "__main__":
    check_cocycle()
    check_tail()
