"""Replay nonlinear mode support and the transported covariance identity."""

from fractions import Fraction
from hashlib import sha256
import cmath
import math
from pathlib import Path
import sys


def verify_measure_recursion():
    for start, later in ((3, 4), (5, 8), (9, 17)):
        lag = later - start
        for vertex in range(start, later + 1):
            assert 2 * start - vertex - (later - vertex) == 2 * start - later
            assert vertex + (later - vertex) == later
        for degree in range(5):
            integrated_mass = lag ** (2 * degree + 2) * (
                Fraction(1, 2 * degree + 1) - Fraction(1, 2 * degree + 2)
            ) / math.factorial(2 * degree)
            assert integrated_mass == Fraction(lag ** (2 * degree + 2), math.factorial(2 * degree + 2))


def verify_covariance():
    atoms = [(3.2, 1.0), (3.5, -0.19), (4.1, 0.23)]
    for momentum in (0.03, 0.4, 1.3, 9.0):
        sine = lambda t: math.sin(momentum * t) / momentum
        solution = sum(weight * sine(location) for location, weight in atoms)
        covariance = sum(
            first_weight * second_weight * (sine((first + second) / 2)**2 - sine((first - second) / 2)**2)
            for first, first_weight in atoms for second, second_weight in atoms
        )
        assert math.isclose(covariance, solution**2, abs_tol=1e-13)
        radius, center = 0.7, 3.5
        upper = cmath.exp(1j * momentum * (center + radius))
        lower = cmath.exp(1j * momentum * (center - radius))
        symmetrized = ((upper - lower) / (2j * momentum)).imag / momentum
        assert math.isclose(symmetrized, sine(radius) * sine(center), abs_tol=1e-13)


def verify_delay():
    start = Fraction(2)
    support_start, support_end = Fraction(1, 5), Fraction(9, 10)
    for endpoint in (start, start + support_start / 2, start + support_start):
        low = 2 * start - endpoint
        grid = [low + (endpoint - low) * position / 8 for position in range(9)]
        for first in grid:
            for second in grid:
                assert (first + second) / 2 >= support_end
                assert abs((first - second) / 2) <= support_start


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = ("radiation-nonlinear-causal-constraint", "radiation-equal-stress-distinct-response",
             "radiation-trajectory-identification")
    inputs = [Path(name) for name in sys.argv[1:]] if len(sys.argv) == 4 else [
        root / slug / "README.md" for slug in slugs
    ]
    expected = (
        "88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641",
        "3e2cc9269cbf80e70cb083c43f382a5a38a5e2ff569d30fc1edebe6dc6978947",
        "bf1fa3ef56a02f01d32d874dd9d5e110476df9cf0ef1629270d26aa7314c9867",
    )
    for path, digest in zip(inputs, expected, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_measure_recursion()
    verify_covariance()
    verify_delay()
    print("Nonlinear measure support, frequency covariance and delay fixtures passed")


if __name__ == "__main__":
    main()
