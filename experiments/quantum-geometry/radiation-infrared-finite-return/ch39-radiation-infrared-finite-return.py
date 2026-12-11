"""Replay normalized transfer, compact moments and the transmission phase."""

import cmath
from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def simpson(function, steps=12000):
    spacing = 1 / steps
    odd = math.fsum(function(index * spacing) for index in range(1, steps, 2))
    even = math.fsum(function(index * spacing) for index in range(2, steps, 2))
    return spacing * (function(0) + function(1) + 4 * odd + 2 * even) / 3


def bump(time):
    if 0 < time < 1:
        return math.exp(4 - 1 / (time * (1 - time)))
    return 0.0


def transfer(momentum, steps=12000):
    """Runge–Kutta in the free cosine/sine coefficient frame."""
    def flow(time, state):
        sine, cosine = math.sin(momentum * time), math.cos(momentum * time)
        scaled_potential = bump(time) / momentum
        first, second, third, fourth = state
        left = scaled_potential * (cosine * first + sine * third)
        right = scaled_potential * (cosine * second + sine * fourth)
        return (-sine * left, -sine * right, cosine * left, cosine * right)

    def step(state, slope, magnitude):
        return tuple(value + magnitude * derivative
                     for value, derivative in zip(state, slope, strict=True))

    state = (1.0, 0.0, 0.0, 1.0)
    spacing = 1 / steps
    for index in range(steps):
        time = spacing * index
        first = flow(time, state)
        second = flow(time + spacing / 2, step(state, first, spacing / 2))
        third = flow(time + spacing / 2, step(state, second, spacing / 2))
        fourth = flow(time + spacing, step(state, third, spacing))
        state = tuple(
            value + spacing * (one + 2 * two + 2 * three + four) / 6
            for value, one, two, three, four in zip(state, first, second, third, fourth, strict=True)
        )
    return state


def mode_amplitudes(matrix):
    first, second, third, fourth = matrix
    return ((first + fourth + 1j * (second - third)) / 2,
            (first - fourth + 1j * (second + third)) / 2)


def verify_phase():
    zeroth_integral = simpson(bump)
    square_integral = simpson(lambda time: bump(time)**2)
    for momentum in (17.0, 25.0, 33.0):
        first, second, third, fourth = transfer(momentum)
        assert math.isclose(first * fourth - second * third, 1, abs_tol=1e-13)
        forward, backward = mode_amplitudes((first, second, third, fourth))
        factor = 2j * momentum
        coefficient = (cmath.log(forward) - zeroth_integral / factor) * factor**3
        assert abs(coefficient + square_integral) < 0.045 * square_integral
        assert abs(backward) < 2e-5
    assert abs(mode_amplitudes(transfer(33))[1]) < abs(mode_amplitudes(transfer(17))[1]) / 50


def verify_resonant_algebra():
    h, gamma = 1.0, 1 / 360
    anisotropy = (h - 8 * gamma) / h
    for angle in (0.17, 0.79, -1.7, 2.2):
        diagonal = math.cos(angle)
        second = -math.sin(angle) / math.sqrt(anisotropy)
        third = math.sin(angle) * math.sqrt(anisotropy)
        p, q = diagonal - 1j * third, second - 1j * diagonal
        assert abs(h * p**2 + (h - 8 * gamma) * q**2 - 8 * gamma) < 1e-14
        assert math.isclose(diagonal**2 - second * third, 1, abs_tol=1e-14)
        _, reflected = mode_amplitudes((diagonal, second, third, diagonal))
        assert abs(reflected - 4j * gamma * second / h) < 1e-14


def verify_tail_moments():
    # The coefficient of x^(-j-2) is (j+1) times the j-th distribution moment.
    points, weights = (Fraction(-2), Fraction(1), Fraction(3)), (2, -5, 3)
    for radius in map(Fraction, (11, 28, 60)):
        exact = sum(weight / (radius - point)**2
                    for point, weight in zip(points, weights, strict=True))
        expansion = sum(
            (order + 1) * sum(weight * point**order
                              for point, weight in zip(points, weights, strict=True))
            / radius**(order + 2)
            for order in range(20)
        )
        assert abs(exact - expansion) < Fraction(1, 10**10)
    assert sum(weights) == 0
    assert sum(weight * point for point, weight in zip(points, weights, strict=True)) == 0
    assert sum(weight * point**2 for point, weight in zip(points, weights, strict=True)) > 0


def main():
    root = Path(__file__).resolve().parent.parent
    if len(sys.argv) == 3:
        infrared, vacuum = map(Path, sys.argv[1:])
    else:
        infrared = root / "radiation-infrared-anomaly-cancellation" / "README.md"
        vacuum = root / "radiation-conformal-pulse-memory" / "README.md"
    assert sha256(infrared.read_bytes()).hexdigest() == "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"
    assert sha256(vacuum.read_bytes()).hexdigest() == "33b411d10722268ae91d0cc25b98efa9cae47282e8dc18c9e60920acc5a30820"
    verify_resonant_algebra()
    verify_tail_moments()
    verify_phase()
    print("28 anisotropic transfer, compact moment and transmission checks passed")


if __name__ == "__main__":
    main()
