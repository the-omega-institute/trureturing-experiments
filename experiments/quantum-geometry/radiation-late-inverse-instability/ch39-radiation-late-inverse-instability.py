"""Replay late trace and energy cancellation from a smooth compact pulse."""

from math import comb, cos, exp, factorial, fsum, pi, sin, sqrt


LEFT, RIGHT = 1.0, 2.0


def radial_laplacian(polynomial):
    """Laplacian of a polynomial in r on the sampled spatial ball."""
    return tuple(degree * (degree + 1) * polynomial[degree]
                 for degree in range(2, len(polynomial)))


def polynomial_derivative(polynomial, order, radius):
    return fsum(coefficient * factorial(degree) / factorial(degree - order)
                * radius**(degree - order)
                for degree, coefficient in enumerate(polynomial) if degree >= order)


def spherical_kernel(polynomial, order, radius):
    """Apply radial derivatives to (M_r/r + d_r M_r) at x=0."""
    quotient = fsum((-1)**(order - j) * factorial(order) / factorial(j)
                    * polynomial_derivative(polynomial, j, radius)
                    / radius**(order - j + 1)
                    for j in range(order + 1))
    return quotient + polynomial_derivative(polynomial, order + 1, radius)


def time_envelope(time):
    z = (time - LEFT) * (RIGHT - time)
    if z <= 0:
        return 0.0, 0.0, 0.0
    value = exp(4 - 1 / z)
    if value == 0:
        return 0.0, 0.0, 0.0
    slope = (LEFT + RIGHT - 2 * time) / z**2
    curvature = -2 / z**2 - 2 * (LEFT + RIGHT - 2 * time)**2 / z**3
    return value, value * slope, value * (slope**2 + curvature)


def integrate(function, slices):
    step = (RIGHT - LEFT) / slices
    weighted = fsum((4 if j % 2 else 2) * function(LEFT + j * step)
                    for j in range(1, slices))
    return step * (function(LEFT) + weighted + function(RIGHT)) / 3


def readout_kernel(time, source_time, polynomials, direct=False):
    radial, lap = polynomials
    radius = time - source_time

    def coefficients(polynomial, laplacian, order):
        value = spherical_kernel(polynomial, order, radius)
        spatial = spherical_kernel(laplacian, order, radius)
        if direct:
            return value, spatial
        first = spherical_kernel(polynomial, order + 1, radius)
        second = spherical_kernel(polynomial, order + 2, radius)
        return second + 2 * first / source_time + 2 * value / source_time**2 - spatial

    values = [coefficients(radial, lap, j) for j in range(3)]
    lap_value = coefficients(lap, radial_laplacian(lap), 0)
    return values, lap_value


def integrands(time, source_time, frequency, polynomials, direct=False):
    value, slope, curvature = time_envelope(source_time)
    angle = frequency * (source_time - LEFT)
    pulse = value * cos(angle)
    if pulse == 0 and value == 0:
        return 0.0, 0.0
    values, lap_value = readout_kernel(time, source_time, polynomials, direct)
    if direct:
        pulse_first = slope * cos(angle) - frequency * value * sin(angle)
        pulse_second = ((curvature - frequency**2 * value) * cos(angle)
                        - 2 * frequency * slope * sin(angle))
        temporal = pulse_second + 2 * pulse_first / source_time
        wick, wick_first, wick_second = [temporal * v - pulse * p for v, p in values]
        lap_wick = temporal * lap_value[0] - pulse * lap_value[1]
    else:
        wick, wick_first, wick_second = [pulse * coefficient for coefficient in values]
        lap_wick = pulse * lap_value
    trace = (wick_second - 2 * wick_first / time + 2 * wick / time**2 - lap_wick) / (2 * time**4)
    energy = -(3 * wick_first / time - 3 * wick / time**2 - lap_wick) / (6 * time**4)
    return trace, energy


def observed(time, cycles, polynomials, slices, direct=False):
    frequency = 2 * pi * cycles
    return tuple(integrate(lambda s: integrands(time, s, frequency, polynomials, direct)[index],
                           slices)
                 for index in range(2))


def main():
    radial = tuple((-1)**(j // 2) * comb(4, j // 2) / 16**(j // 2) if j % 2 == 0 else 0
                   for j in range(9))
    polynomials = radial, radial_laplacian(radial)
    time = 3.0
    zero = observed(time, 0, polynomials, 512)
    direct = observed(time, 0, polynomials, 512, direct=True)
    assert all(abs(a - b) < 1e-11 for a, b in zip(zero, direct))
    assert min(map(abs, zero)) > 1e-4

    readings = []
    for cycles in (2, 4, 8, 16):
        reading = observed(time, cycles, polynomials, 768)
        doubled = observed(time, cycles, polynomials, 1536)
        assert all(abs(a - b) < 2e-12 for a, b in zip(reading, doubled))
        direct = observed(time, cycles, polynomials, 1536, direct=True)
        assert all(abs(a - b) < 1e-10 for a, b in zip(doubled, direct))
        readings.append(max(map(abs, reading)))
        source_norm = sqrt(integrate(
            lambda s: (time_envelope(s)[0] * cos(2 * pi * cycles * (s - LEFT)))**2,
            1536))
        assert 0.3 < source_norm < 0.6
        print(f"cycles={cycles:2d} time-L2={source_norm:.6f} "
              f"trace={reading[0]:+.5e} energy={reading[1]:+.5e}")
    assert readings[0] > 1e-5
    assert 0 < readings[-1] < readings[0] / 1000


if __name__ == "__main__":
    main()
