"""Check the spatial conformal Wick response against finite fixtures."""

from cmath import exp as complex_exp
from cmath import log as complex_log
from fractions import Fraction
from hashlib import sha256
from math import cos, exp, log, sin, sqrt
from pathlib import Path
import argparse


HOMOGENEOUS_SHA = "7791c73c73aad9da17d8a028d6d2f2bf3dc80ce753dbdaa07db7a9be31a45d4a"
EULER_GAMMA = 0.5772156649015328606


def simpson(function, lower, upper, panels):
    step = (upper - lower) / panels
    odd = sum(function(lower + j * step) for j in range(1, panels, 2))
    even = sum(function(lower + j * step) for j in range(2, panels, 2))
    return step * (function(lower) + 4 * odd + 2 * even + function(upper)) / 3


def sinc(value):
    return sin(value) / value if value else 1.0


def verify_cone_symbol():
    # Fourier transform the radial delta-prime using a compact mollifier
    # in s=r^2. Integrate its derivative directly before sending its width to zero.
    for lag, momentum in ((0.7, 0.0), (1.2, 0.8), (0.9, 3.4), (2.0, 2.4)):
        errors = []
        for width in (0.08, 0.04, 0.02):
            def radial_integrand(y):
                radius = sqrt(lag * lag + width * y)
                mollifier_prime = -15 * y * (1 - y * y) / 4
                return -radius * sinc(momentum * radius) * mollifier_prime / width

            result = simpson(radial_integrand, -1, 1, 2048)
            errors.append(abs(result - cos(momentum * lag) / (2 * lag)))
        assert errors[2] < errors[1] < errors[0]
        assert errors[2] < 1e-4


def verify_logarithm():
    physical_scale = 1.7
    factor = 0.8
    for p, momentum in ((1.5 + 0.2j, 0.0), (0.45 + 1.7j, 1.1),
                        (0.7 + 0.3j, 2.0), (0.6 - 2.1j, 0.9)):
        responses = []
        for cutoff in (0.4, 1.8):
            def vertex_part(lag):
                if lag == 0:
                    return -p
                return (complex_exp(-p * lag) * cos(momentum * lag) - 1) / lag

            def tail_part(lag):
                return complex_exp(-p * lag) * cos(momentum * lag) / lag

            symbol = (simpson(vertex_part, 0, cutoff, 256)
                      + simpson(tail_part, cutoff, 90, 24000))
            contact = log(sqrt(2) * physical_scale * factor * cutoff) + 5 / 6
            responses.append(symbol + contact)
            for flat_scale in (0.31, 2.5):
                argument = (p * p + momentum * momentum) / flat_scale**2
                log_term = -complex_log(argument) / 2
                assert abs(symbol - (log_term - EULER_GAMMA - log(flat_scale * cutoff))) < 4e-10
                log_contact = log(sqrt(2) * physical_scale * factor / flat_scale) + 5 / 6 - EULER_GAMMA
                assert abs(responses[-1] - (log_term + log_contact)) < 4e-10
        assert abs(responses[0] - responses[1]) < 4e-10


def minkowski_dot(left, right):
    return -left[0] * right[0] + sum(a * b for a, b in zip(left[1:], right[1:], strict=True))


def verify_geometric_subtraction():
    directions = ((0, 1, 0, 0), (0, Fraction(3, 5), Fraction(4, 5), 0),
                  (0, Fraction(1, 3), Fraction(2, 3), Fraction(2, 3)))
    for gradient, wave_trace in (((5, 2, -1, 3), Fraction(7, 2)),
                                 ((-2, 3, 4, -2), Fraction(-11, 3)),
                                 ((1, 0, 0, 0), Fraction(1))):
        gradient_norm = minkowski_dot(gradient, gradient)
        potential = -(wave_trace + gradient_norm)
        for direction in directions:
            assert minkowski_dot(direction, direction) == 1
            first = minkowski_dot(gradient, direction)
            second = Fraction(2, 3) + Fraction(4, 7) * direction[1] - direction[2]
            christoffel = tuple(2 * first * e - db
                                for e, db in zip(direction, gradient, strict=True))

            def coefficient(parameter):
                displacement = tuple((Fraction(1, 8) - parameter**2 / 2) * v
                                     for v in christoffel)
                velocity = tuple(-parameter * v for v in christoffel)
                return (minkowski_dot(velocity, velocity)
                        + 2 * minkowski_dot(gradient, displacement)
                        + 4 * first * parameter * minkowski_dot(direction, velocity)
                        + parameter**2 * (second + 2 * first**2))

            midpoint_integral = Fraction(1, 6) * (
                coefficient(Fraction(-1, 2)) + 4 * coefficient(Fraction(0))
                + coefficient(Fraction(1, 2))
            )
            assert midpoint_integral == (second + 2 * first**2 - gradient_norm) / 12
            ricci_direction = -2 * second - wave_trace + 2 * first**2 - 2 * gradient_norm
            finite_part = 2 * (second / 4 + ricci_direction / 12 - midpoint_integral)
            assert finite_part == potential / 6
            assert (potential == 0) == (finite_part == 0)


def smooth_step(value):
    if value <= 0:
        return 0.0
    if value >= 1:
        return 1.0
    before, after = exp(-1 / value), exp(-1 / (1 - value))
    return before / (before + after)


def time_bump(time):
    support_factor = (time - 1) * (2 - time)
    if support_factor <= 0:
        return 0.0, 0.0, 0.0
    slope = 3 - 2 * time
    value = exp(-1 / support_factor)
    first = value * slope / support_factor**2
    second = value * (slope**2 / support_factor**4 - 2 / support_factor**2
                      - 2 * slope**2 / support_factor**3)
    return value, first, second


def verify_pulses():
    def response(profile):
        def cone_integrand(source_time):
            lag = 4 - source_time
            value, first, second = time_bump(source_time)
            step = 1e-4

            def radial_potential(radius):
                radial = profile(radius)
                plus, minus = profile(radius + step), profile(radius - step)
                laplacian = (plus - 2 * radial + minus) / step**2
                laplacian += (plus - minus) / (radius * step)
                return radius * ((second + 2 * first / source_time) * radial
                                 - value * laplacian)

            cone_derivative = (radial_potential(lag + step)
                               - radial_potential(lag - step)) / (2 * step)
            return cone_derivative / (2 * lag)

        return simpson(cone_integrand, 1, 2, 800)

    def integrated_by_parts(time):
        lag = 4 - time
        value = time_bump(time)[0]
        return (time**2 - time * lag + lag**2) * value / (time**2 * lag**3)

    interior = lambda radius: 1 - smooth_step(2 * radius - 1)
    intersecting = lambda radius: smooth_step(2 * radius - 2) * (1 - smooth_step(2 * radius - 7))
    zero = response(interior)
    on_cone = response(intersecting)
    exact_integral = simpson(integrated_by_parts, 1, 2, 800)
    assert zero == 0
    assert on_cone > 0
    assert abs(on_cone - exact_integral) < 1e-12
    print(f"Compact pulse responses / h: interior={zero:g}, cone-crossing={on_cone:.10g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parent.parent
    default = sibling / "radiation-conformal-retarded-kernel" / "README.md"
    parser.add_argument("homogeneous", nargs="?", type=Path, default=default)
    args = parser.parse_args()
    assert sha256(args.homogeneous.read_bytes()).hexdigest() == HOMOGENEOUS_SHA
    verify_cone_symbol()
    verify_logarithm()
    verify_geometric_subtraction()
    verify_pulses()
    print("Pinned homogeneous source, spatial Fourier symbol, retarded log, and directional jets passed.")


if __name__ == "__main__":
    main()
