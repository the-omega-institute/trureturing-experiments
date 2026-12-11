"""Replay the mode covariance, scalar tuning and radiation energy correction."""

from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import sys


def mode_covariance(momentum, spectrum):
    vacuum = momentum
    difference = spectrum / momentum**2
    trace = math.hypot(difference, 2 * vacuum)
    position = 2 * vacuum**2 / (trace + difference)
    return position, position + difference


def positive_test_spectrum(momentum, tuning):
    return (1 + tuning * momentum**2) * math.exp(-momentum**2)


def midpoint_integral(function):
    count = 16384
    step = 10 / count
    return step * math.fsum(function(step * (index + 0.5)) for index in range(count))


def verify_covariance():
    for momentum in (1e-5, 0.03, 0.3, 1, 3, 4):
        for tuning in (0, 2):
            spectrum = positive_test_spectrum(momentum, tuning)
            position, velocity = mode_covariance(momentum, spectrum)
            assert position > 0 and velocity > 0
            assert math.isclose(position * velocity, momentum**2, rel_tol=3e-15)
            assert math.isclose(velocity - position, spectrum / momentum**2, rel_tol=1e-8, abs_tol=2 * math.ulp(momentum))
            assert -1e-15 <= momentum - position <= min(momentum, spectrum / (2 * momentum**2)) + 1e-15


def verify_tuning():
    gaussian_half_mass = math.sqrt(math.pi) / 4
    intercept = 0.3

    def energy_adjustment(tuning):
        return midpoint_integral(
            lambda k: mode_covariance(k, positive_test_spectrum(k, tuning))[0] - k
        )

    def scalar(tuning):
        return tuning * gaussian_half_mass - intercept + energy_adjustment(tuning)

    def derivative(tuning):
        def integrand(k):
            difference = positive_test_spectrum(k, tuning) / k**2
            return 0.5 * math.exp(-k**2) * difference / math.hypot(difference, 2 * k)
        return midpoint_integral(integrand)

    for tuning in (0.25, 1, 2.3):
        step = 0.001
        difference_quotient = (scalar(tuning + step) - scalar(tuning - step)) / (2 * step)
        assert math.isclose(derivative(tuning), difference_quotient, rel_tol=2e-8)
        assert 0 < derivative(tuning) < gaussian_half_mass
    lower, upper = intercept / gaussian_half_mass, 4
    assert scalar(lower) < 0 < scalar(upper)
    for _ in range(36):
        midpoint = (lower + upper) / 2
        if scalar(midpoint) < 0:
            lower = midpoint
        else:
            upper = midpoint
    solution = (lower + upper) / 2
    assert math.isclose(scalar(solution), 0, abs_tol=1e-10)
    energy = midpoint_integral(
        lambda k: (math.hypot(positive_test_spectrum(k, solution), 2 * k**3) - 2 * k**3) / 2
    )
    assert 0 < energy < midpoint_integral(lambda k: positive_test_spectrum(k, solution)) / 2
    return solution


def verify_cancellation():
    gamma = Fraction(1, 360)
    for time in map(Fraction, (2, 3, 5)):
        square = 4 * time - gamma / time**2
        first = 4 + 2 * gamma / time**3
        second = -6 * gamma / time**4
        assert (second - 2 * first / time + 2 * square / time**2) / 2 + 1 / (60 * time**4) == 0
        assert -first / (2 * time) + square / (2 * time**2) + 1 / (240 * time**4) == 0


def main():
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else (
        Path(__file__).resolve().parent.parent / "radiation-infrared-anomaly-cancellation" / "README.md"
    )
    assert sha256(source.read_bytes()).hexdigest() == "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"
    verify_covariance()
    solution = verify_tuning()
    verify_cancellation()
    print(f"Mode covariance, unique scalar tuning ({solution:.8f}) and exact trace-energy checks passed")


if __name__ == "__main__":
    main()
