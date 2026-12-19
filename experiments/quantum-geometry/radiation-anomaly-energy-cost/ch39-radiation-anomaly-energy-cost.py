"""Replay the occupation optimizer and a compact moment-free test."""

from hashlib import sha256
import math
from pathlib import Path
import sys


def simpson(function, start, end, segments):
    spacing = (end - start) / segments
    odd = math.fsum(function(start + index * spacing) for index in range(1, segments, 2))
    even = math.fsum(function(start + index * spacing) for index in range(2, segments, 2))
    return spacing * (function(start) + function(end) + 4 * odd + 2 * even) / 3


def pair_magnitude(momentum):
    offset = 0.1 * momentum
    return (2 * momentum)**3 * (math.sin(offset) / offset)**8 if momentum else 0.0


def critical_ratio(momentum):
    return pair_magnitude(momentum) / momentum**2 if momentum else 0.0


def maximum_ratio():
    left, right = 0.5, 30.0
    for _ in range(100):
        lower = (2 * left + right) / 3
        upper = (left + 2 * right) / 3
        if critical_ratio(lower) < critical_ratio(upper):
            left = lower
        else:
            right = upper
    momentum = (left + right) / 2
    return momentum, critical_ratio(momentum)


def objective(energy_coefficient, pairing, occupation):
    return energy_coefficient * occupation - pairing * math.sqrt(occupation * (occupation + 1))


def optimum(energy_coefficient, pairing):
    radicand = math.sqrt((energy_coefficient - pairing) * (energy_coefficient + pairing))
    occupation = pairing**2 / (2 * radicand * (energy_coefficient + radicand))
    value = -pairing**2 / (2 * (energy_coefficient + radicand))
    return occupation, value


def verify_modes():
    for energy_coefficient, pairing in ((2, 0), (0.3, 0.1), (2, 1.98), (7.35, 5.1)):
        occupation, expected = optimum(energy_coefficient, pairing)
        assert math.isclose(objective(energy_coefficient, pairing, occupation), expected, abs_tol=1e-15)
        for trial in (occupation + 0.1, occupation * 2 + 0.05):
            assert objective(energy_coefficient, pairing, trial) > expected


def response(multiplier):
    def integrand(momentum):
        if momentum == 0:
            return 0
        pairing = pair_magnitude(momentum)
        energy_coefficient = multiplier * momentum**2
        radial_gap = math.sqrt((energy_coefficient - pairing) * (energy_coefficient + pairing))
        return momentum * pairing**2 / radial_gap

    return simpson(integrand, 0, 100, 16000)


def verify_compact_test():
    # The normalized bump is an eightfold convolution of uniforms on
    # [-0.05, 0.05] translated by 3/2. Its third derivative annihilates
    # all three polynomial moments. The inverse fifth moment is Laplace-positive.
    target = simpson(
        lambda x: x**4 * math.exp(-1.5 * x) * (math.sinh(0.05 * x) / (0.05 * x))**8
        if x else 0, 0, 60, 6000
    ) / 360
    assert 0 < target < 0.02
    momentum, critical = maximum_ratio()
    assert 5 < momentum < 7 and 29 < critical < 30
    assert response(1.001 * critical) > response(1.02 * critical) > response(2 * critical)
    assert response(2 * critical) > target
    multiplier = 2 * critical
    while response(multiplier) > target:
        multiplier *= 2
    lower, upper = multiplier / 2, multiplier
    for _ in range(27):
        middle = (lower + upper) / 2
        if response(middle) > target:
            lower = middle
        else:
            upper = middle
    multiplier = (lower + upper) / 2
    assert math.isclose(response(multiplier), target, rel_tol=1e-8)

    def excitation(momentum):
        return 2 * momentum**3 * optimum(multiplier * momentum**2, pair_magnitude(momentum))[0] if momentum else 0

    def deficit(momentum):
        return -2 * momentum * optimum(multiplier * momentum**2, pair_magnitude(momentum))[1] if momentum else 0

    energy = simpson(excitation, 0, 100, 16000)
    dual = simpson(deficit, 0, 100, 16000)
    assert math.isclose(energy, (response(multiplier) - dual) / multiplier, rel_tol=1e-11)
    square = simpson(lambda k: pair_magnitude(k)**2 / k if k else 0, 0, 100, 16000)
    assert critical * energy + math.sqrt(2 * energy * square) >= target * (1 - 1e-8)
    return target, critical, energy


def main():
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        Path(__file__).resolve().parent.parent / "radiation-infrared-anomaly-cancellation" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"
    verify_modes()
    target, critical, energy = verify_compact_test()
    print(f"Single-test replay passed with target {target:.8g}, critical multiplier {critical:.8g}, "
          f"and optimal dimensionless energy {energy:.8g}")


if __name__ == "__main__":
    main()
