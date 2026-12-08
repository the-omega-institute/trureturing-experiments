"""Check the radiation endpoint chart and singular-time lattice coefficient."""

from collections import Counter
from itertools import product
from math import cos, fsum, isclose, pi, sin, sqrt
from struct import iter_unpack, pack_into


SQRT_THREE = sqrt(3)
SCALED_CUTOFF = 16


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def determinant(matrix):
    a, b, c, d = matrix
    return a * d - b * c


def inverse(matrix):
    a, b, c, d = matrix
    det = determinant(matrix)
    return (d / det, -b / det, -c / det, a / det)


def beta_squared(matrix):
    a, b, c, d = matrix
    return ((a - d)**2 + (c + b)**2) / 4


def normalized_chart(x):
    y = x*x / (6 + x*x)
    factor = -1 / sqrt(2 + x*x / 3)
    return (factor * (1 + y), factor * x / SQRT_THREE,
            -factor * x * y / SQRT_THREE, 2 * factor)


def chart_weight(x):
    return 9 * (x*x + 3) / (x*x + 6)**3


def transfer(radius, initial_time):
    phase = radius * (1 - initial_time) / SQRT_THREE
    cosine, sine = cos(phase), sin(phase)
    rotation = (cosine, sine, -sine, cosine)
    return multiply(
        multiply(inverse(normalized_chart(radius)), rotation),
        normalized_chart(radius * initial_time),
    )


def check_chart():
    zero = normalized_chart(0)
    assert isclose(zero[0], -1 / sqrt(2)) and isclose(zero[3], -sqrt(2))
    assert zero[1] == zero[2] == 0
    assert chart_weight(0) == 1 / 8
    for radius, eta in product((1, 3, 8, 32, 512), (0.125, 0.5, 1.0)):
        x = radius * eta
        chart = normalized_chart(x)
        assert abs(determinant(chart) - 1) < 1e-14
        assert isclose(beta_squared(chart), chart_weight(x), rel_tol=1e-10)

        # Independently form the carrier-normalized chart from the acoustic S.
        hubble = 1 / eta
        carrier = radius / SQRT_THREE
        y = 1 / (1 + 6 * hubble**2 / radius**2)
        common = -sqrt(y) / carrier
        expected = (
            common * (1 + y) * hubble, common * carrier,
            common * (-carrier**2 + 2 * hubble**2 * y) / carrier,
            common * 2 * hubble,
        )
        assert max(abs(a - b) for a, b in zip(chart, expected)) < 1e-14

    for radius in (4, 16, 64, 256, 1024):
        at_zero = transfer(radius, 0)
        early = transfer(radius, 1e-10)
        assert abs(determinant(at_zero) - 1) < 1e-14
        assert abs(beta_squared(early) - beta_squared(at_zero)) < 1e-7
        print(f"r={radius:4d}, zero-initial-time transfer beta squared={beta_squared(at_zero):.10g}")
    assert abs(beta_squared(at_zero) - 1 / 8) < 1e-5


def shell_counts(radius):
    """Count signed triples by squared length through a polynomial cube."""
    # Pack each coefficient into a base-2^32 digit. The total number of
    # tuples in the cube bounds every coefficient, so multiplication cannot carry.
    assert (2 * radius + 1)**3 < 2**32
    packed = bytearray(4 * (radius**2 + 1))
    pack_into("<I", packed, 0, 1)
    for coordinate in range(1, radius + 1):
        pack_into("<I", packed, 4 * coordinate**2, 2)
    axis_polynomial = int.from_bytes(packed, "little")
    cube = (axis_polynomial**3).to_bytes(4 * (3 * radius**2 + 1), "little")
    retained = memoryview(cube)[:4 * (radius**2 + 1)]
    return tuple(count for (count,) in iter_unpack("<I", retained))


def check_shell_counts():
    radius = 5
    direct = Counter(
        x*x + y*y + z*z for x, y, z in product(range(-radius, radius + 1), repeat=3)
    )
    assert shell_counts(radius) == tuple(direct[n] for n in range(radius**2 + 1))


def radial_integral(a, b, panels=4096):
    # The map x=t/(1-t) turns the whole radial integral into a smooth
    # finite-interval integral, with its limiting endpoint value included.
    def integrand(t):
        t_squared, complement_squared = t*t, (1 - t)**2
        return (36 * pi * t_squared * (t_squared + 3 * complement_squared)
                / (t_squared + 6 * complement_squared)**3)

    step = (b - a) / panels
    odd = fsum(integrand(a + n * step) for n in range(1, panels, 2))
    even = fsum(integrand(a + n * step) for n in range(2, panels, 2))
    return step / 3 * (integrand(a) + 4 * odd + 2 * even + integrand(b))


def cutoff_sums(shells, epsilon, cutoff):
    retained = (
        (sqrt(square), count) for square, count in enumerate(shells[1:cutoff**2 + 1], 1)
        if count
    )
    samples = tuple(retained)
    actual = epsilon**3 * fsum(
        count * beta_squared(transfer(radius, epsilon)) for radius, count in samples
    )
    chart_only = epsilon**3 * fsum(
        count * chart_weight(epsilon * radius) for radius, count in samples
    )
    return actual, chart_only


def check_singular_lattice_limit():
    constant = 63 * pi**2 / (8 * sqrt(6))
    boundary = SCALED_CUTOFF / (1 + SCALED_CUTOFF)
    finite_integral = radial_integral(0, boundary)
    tail_integral = radial_integral(boundary, 1)
    assert isclose(finite_integral + tail_integral, constant, rel_tol=1e-12)
    assert 0 < tail_integral < 36 * pi / SCALED_CUTOFF
    print(f"radial constant={constant:.10g}, integral through x={SCALED_CUTOFF} "
          f"is {finite_integral:.10g}, continuum tail={tail_integral:.10g}")

    previous_error = float("inf")
    shells = shell_counts(32 * SCALED_CUTOFF)
    for denominator in (2, 4, 8, 16, 32):
        epsilon = 1 / denominator
        cutoff = SCALED_CUTOFF * denominator
        actual, chart_only = cutoff_sums(shells, epsilon, cutoff)
        error = abs(actual - finite_integral)
        assert error < previous_error
        previous_error = error

        # A cube around a lattice point has half-diagonal sqrt(3)/2.
        # Bound the actual tail using the two endpoint beta weights and
        # the integral of |k|^-4 outside the cutoff minus that half-diagonal.
        half_diagonal = SQRT_THREE / 2
        tail_bound = (
            (81 / 8) * (1 + epsilon**2)**2 * (1 + half_diagonal / cutoff)**4
            * 4 * pi / (SCALED_CUTOFF - epsilon * half_diagonal)
        )
        print(f"epsilon=1/{denominator:<2d}, scaled cutoff sum={actual:.10g}, "
              f"chart-only={chart_only:.10g}, plus continuum tail={actual + tail_integral:.10g}, "
              f"actual omitted tail bound={tail_bound:.6g}")
    assert abs(actual - chart_only) < 0.01
    assert abs(actual + tail_integral - constant) < 0.02


if __name__ == "__main__":
    check_chart()
    check_shell_counts()
    check_singular_lattice_limit()
