"""Finite numerical control of periodic damped-transport inversion."""

from fractions import Fraction
from math import atan2, cos, exp, fsum, pi, sin


DAMPING = 2.0
DRIFT = 0.15


def primal_profile(x):
    return 1 + 0.4 * cos(x) + 0.2 * sin(2 * x) - cos(3 * x) / 7


def primal_source(x):
    derivative = -0.4 * sin(x) + 0.4 * cos(2 * x) + 3 * sin(3 * x) / 7
    return DAMPING * primal_profile(x) + DRIFT * sin(x) * derivative


def adjoint_profile(x):
    return 1.3 - 0.3 * sin(x) + cos(2 * x) / 6 + sin(3 * x) / 12


def adjoint_source(x):
    derivative = -0.3 * cos(x) - sin(2 * x) / 3 + cos(3 * x) / 4
    return (DAMPING - DRIFT * cos(x)) * adjoint_profile(x) - DRIFT * sin(x) * derivative


def flow(angle, time):
    # The half-angle pair gives the periodic flow through both stationary points.
    horizontal = cos(angle / 2)
    stretch = exp(DRIFT * time)
    vertical = stretch * sin(angle / 2)
    argument = 2 * atan2(vertical, horizontal)
    jacobian = stretch / (horizontal**2 + vertical**2)
    return argument, jacobian


def simpson(function, horizon, panels):
    step = horizon / panels
    return step / 3 * (
        function(0) + function(horizon)
        + 4 * fsum(function(step * n) for n in range(1, panels, 2))
        + 2 * fsum(function(step * n) for n in range(2, panels, 2))
    )


def integrate_primal(angle, horizon, panels):
    def integrand(time):
        location, _ = flow(angle, -time)
        return exp(-DAMPING * time) * primal_source(location)

    return simpson(integrand, horizon, panels)


def integrate_adjoint(angle, horizon, panels):
    def integrand(time):
        location, jacobian = flow(angle, time)
        return exp(-DAMPING * time) * jacobian * adjoint_source(location)

    return simpson(integrand, horizon, panels)


def check_adjoint_pairing(points):
    # Uniform periodic quadrature evaluates the means of these trigonometric polynomials.
    left = fsum(adjoint_profile(x) * primal_source(x) for x in points) / len(points)
    right = fsum(primal_profile(x) * adjoint_source(x) for x in points) / len(points)
    assert abs(left - right) < 2e-14
    assert min(adjoint_profile(x) for x in points) > 0
    print(f"normalized adjoint pairings {left:.13g} and {right:.13g}")


def check_characteristic_inverses(points):
    horizon = 16
    errors = []
    for panels in (96, 192, 384, 768):
        primal_error = max(
            abs(integrate_primal(x, horizon, panels) - primal_profile(x)) for x in points
        )
        adjoint_error = max(
            abs(integrate_adjoint(x, horizon, panels) - adjoint_profile(x)) for x in points
        )
        errors.append((primal_error, adjoint_error))
        print(f"{panels:3d} panels, primal error {primal_error:.7g}, adjoint error {adjoint_error:.7g}")
    for previous, current in zip(errors, errors[1:]):
        assert all(14 < old / new < 18 for old, new in zip(previous, current))
    assert max(errors[-1]) < 1.5e-7

    # Check finite-horizon boundary terms independently at a shorter horizon.
    finite_horizon = 3
    damping = exp(-DAMPING * finite_horizon)
    for x in points[::7]:
        backward, _ = flow(x, -finite_horizon)
        forward, jacobian = flow(x, finite_horizon)
        primal_exact = primal_profile(x) - damping * primal_profile(backward)
        adjoint_exact = adjoint_profile(x) - damping * jacobian * adjoint_profile(forward)
        assert abs(integrate_primal(x, finite_horizon, 768) - primal_exact) < 2e-10
        assert abs(integrate_adjoint(x, finite_horizon, 768) - adjoint_exact) < 2e-10


def check_constant_fourier_symbols():
    damping, drift = Fraction(2), Fraction(3, 20)
    source_real, source_imaginary = Fraction(3, 7), Fraction(-5, 11)
    for mode in (-7, -1, 0, 1, 7):
        for symbol_imaginary in (mode * drift, -mode * drift):
            denominator = damping**2 + symbol_imaginary**2
            real = (damping * source_real + symbol_imaginary * source_imaginary) / denominator
            imaginary = (damping * source_imaginary - symbol_imaginary * source_real) / denominator
            assert damping * real - symbol_imaginary * imaginary == source_real
            assert damping * imaginary + symbol_imaginary * real == source_imaginary
    print("constant-coefficient Fourier inverses verified over the rationals")


if __name__ == "__main__":
    grid = tuple(2 * pi * (index + 0.5) / 96 for index in range(96))
    check_adjoint_pairing(grid)
    check_characteristic_inverses((*grid, 0, pi, 2 * pi))
    check_constant_fourier_symbols()
