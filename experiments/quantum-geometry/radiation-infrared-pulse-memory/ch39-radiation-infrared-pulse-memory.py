"""Replay the velocity-covariance response and outgoing trace."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def simpson(function, start, stop, steps=16384):
    spacing = (stop - start) / steps
    odd = math.fsum(function(start + index * spacing) for index in range(1, steps, 2))
    even = math.fsum(function(start + index * spacing) for index in range(2, steps, 2))
    return spacing * (function(start) + function(stop) + 4 * odd + 2 * even) / 3


def verify_velocity_kernel():
    for momentum in (0.025, 0.13, 0.7, 2.9):
        for time, source in ((4.1, 2.3), (7.3, 1.7), (2.4, 2.1)):
            def primitive(point):
                return point / (2 * momentum**2) - math.sin(2 * momentum * point) / (4 * momentum**3)

            left = 2 * math.sin(momentum * time) * math.sin(momentum * source)
            left *= math.sin(momentum * (time - source)) / momentum**3
            right = 2 * (primitive(time) - primitive(source) - primitive(time - source))
            assert math.isclose(left, right, abs_tol=2e-12)


def potential(time):
    offset = time - 2
    # u=[(t−2)(3−t)]⁴ on [2,3], with vanishing required boundary jets.
    shape = offset * (1 - offset)
    derivative = 4 * shape**3 * (1 - 2 * offset)
    second = 12 * shape**2 * (1 - 2 * offset)**2 - 8 * shape**3
    return second + 2 * derivative / time


def verify_pulse_integrals():
    gamma, slope, intercept = 1 / 360, 0.37, 0.12

    def primitive(time):
        return slope * time**2 / 2 + gamma / time + intercept

    moments = [simpson(lambda source: source**index * potential(source), 2, 3, steps=16384)
               for index in range(5)]
    assert abs(moments[1]) < 2e-14 and abs(moments[2]) < 2e-14
    constant = -2 * simpson(lambda source: (intercept + gamma / source) * potential(source), 2, 3)
    for time in (4.2, 8.1, 11.7, 100):
        primitive_response = 2 * simpson(
            lambda s: potential(s) * (primitive(time) - primitive(s) - primitive(time - s)), 2, 3,
            steps=16384,
        )
        stieltjes = simpson(lambda s: potential(s) / (time - s), 2, 3, steps=16384)
        assert math.isclose(primitive_response + stieltjes / 2,
                            constant + (0.5 - 2 * gamma) * stieltjes + 2 * gamma * moments[0] / time,
                            abs_tol=4e-13)
    energy = simpson(lambda s: potential(s) * (slope + 2 * gamma / s**3) / 2, 2, 3)
    assert math.isclose(energy, slope * moments[0] / 2
                        + gamma * simpson(lambda s: potential(s) / s**3, 2, 3), abs_tol=1e-12)


def verify_trace_terms():
    gamma = Fraction(1, 360)
    for order, coefficient in ((0, Fraction(2, 7)), (1, Fraction(1, 2)),
                               (4, Fraction(1, 2) - 2 * gamma)):
        time = Fraction(7)
        w = coefficient * time**-order
        first = -order * w / time
        second = order * (order + 1) * w / time**2
        trace = (second - 2 * first / time + 2 * w / time**2) / (2 * time**4)
        assert trace == coefficient * (order + 1) * (order + 2) / (2 * time**(order + 6))
        weighted_energy_derivative = -second / (2 * time) + first / time**2 - w / time**3
        assert weighted_energy_derivative == -time**3 * trace


def main():
    root = Path(__file__).resolve().parent.parent
    if len(sys.argv) == 3:
        infrared, retarded = [Path(path) for path in sys.argv[1:]]
    else:
        infrared = root / "radiation-infrared-anomaly-cancellation" / "README.md"
        retarded = root / "radiation-conformal-retarded-kernel" / "README.md"
    assert sha256(infrared.read_bytes()).hexdigest() == "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"
    assert sha256(retarded.read_bytes()).hexdigest() == "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
    verify_velocity_kernel()
    verify_pulse_integrals()
    verify_trace_terms()
    print("24 velocity-kernel, compact-pulse, stress and energy fixtures passed")


if __name__ == "__main__":
    main()
