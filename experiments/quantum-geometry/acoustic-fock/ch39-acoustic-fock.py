"""Finite numerical check of the radiation acoustic flow and endpoint maps."""

from fractions import Fraction
from math import ceil, cos, isclose, sin, sqrt


SOUND_SPEED = 1 / sqrt(3)
IDENTITY = (1.0, 0.0, 0.0, 1.0)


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


def maximum_difference(first, second):
    return max(abs(x - y) for x, y in zip(first, second))


def beta(matrix):
    a, b, c, d = matrix
    return complex(a - d, c + b) / 2


def acoustic_data(radius, eta):
    # ell=eta, h=eta^-2, V=eta^3, so d=V/(2h ell^2).
    volume = eta**3
    expansion = eta**-2
    d = volume / (2 * expansion * eta**2)
    x = (radius * eta)**2 / 6
    b_squared = 1.5 * eta**2 / (1 + x)
    b_times_derivative = b_squared / (eta * (1 + x))
    first_shift = d * radius**2
    completion = first_shift / (1 + x)
    a = (1 + x) / (6 * expansion * volume)
    mixed = radius**2 / (6 * expansion**2 * eta**2)
    assert isclose(completion, mixed / (2 * a), rel_tol=1e-14)
    g = first_shift - completion - b_times_derivative
    return sqrt(b_squared), g


def acoustic_frequency_squared(radius, eta):
    x = (radius * eta)**2 / 6
    clock_frequency = (radius * eta)**2 * (1 / 12 - 1 / (6 * (1 + x)))
    b_log_derivative = 1 / (eta * (1 + x))
    b_second_over_b = (b_log_derivative**2 - b_log_derivative / eta
                       - 2 * x / (eta**2 * (1 + x)**2))
    return 4 * clock_frequency / eta**2 - b_second_over_b


def interaction_generator(radius, carrier, start, eta):
    # Form kappa^2 - omega^2 directly to keep precision at large radius.
    x = (radius * eta)**2 / 6
    defect = radius**2 * (2 / (3 * (1 + x)) - 1 / (2 * (1 + x)**2))
    assert isclose(carrier**2 - defect, acoustic_frequency_squared(radius, eta), rel_tol=1e-14)
    delta = defect / carrier
    phase = carrier * (eta - start)
    cosine, sine = cos(phase), sin(phase)
    return (-delta * sine * cosine, -delta * sine**2,
            delta * cosine**2, delta * cosine * sine)


def rk4(generator, start, end, steps):
    step = (end - start) / steps
    state = IDENTITY
    left = generator(start)
    for index in range(steps):
        eta = start + index * step
        middle = generator(eta + step / 2)
        right = generator(eta + step)
        first = multiply(left, state)
        second = multiply(middle, tuple(y + step * k / 2 for y, k in zip(state, first)))
        third = multiply(middle, tuple(y + step * k / 2 for y, k in zip(state, second)))
        fourth = multiply(right, tuple(y + step * k for y, k in zip(state, third)))
        state = tuple(
            y + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            for y, k1, k2, k3, k4 in zip(state, first, second, third, fourth)
        )
        left = right
    return state


def flow(radius, start, end, steps):
    carrier = SOUND_SPEED * radius
    state = rk4(lambda eta: interaction_generator(radius, carrier, start, eta), start, end, steps)
    phase = carrier * (end - start)
    rotation = (cos(phase), sin(phase), -sin(phase), cos(phase))
    return multiply(rotation, state)


def raw_frame(radius, eta):
    """Map carrier-normalized acoustic variables to the raw pair (u,p)."""
    b, g = acoustic_data(radius, eta)
    scale = b * sqrt(SOUND_SPEED * radius)
    return (1 / scale, 0.0, g / scale, scale)


def check_radiation_mode(radius):
    coarse_steps = ceil(SOUND_SPEED * radius / 0.10)
    coarse = flow(radius, 1, 2, coarse_steps)
    fine = flow(radius, 1, 2, 2 * coarse_steps)
    backward = flow(radius, 2, 1, 2 * coarse_steps)
    assert abs(determinant(fine) - 1) < 1e-9
    reverse_error = maximum_difference(multiply(backward, fine), IDENTITY)
    assert reverse_error < 1e-9

    scaled_convergence = radius**2 * abs(beta(coarse) - beta(fine))
    assert scaled_convergence < 5e-4
    evolved_beta = abs(beta(fine))
    assert 0 < radius**2 * evolved_beta < 10

    initial, final = raw_frame(radius, 1), raw_frame(radius, 2)
    assert abs(determinant(initial) - 1) < 1e-14
    assert abs(determinant(final) - 1) < 1e-14
    raw_identity = multiply(inverse(final), initial)
    b0, g0 = acoustic_data(radius, 1)
    b1, g1 = acoustic_data(radius, 2)
    lower_left = (g0 - g1) / (SOUND_SPEED * radius * b0 * b1)
    assert isclose(raw_identity[2], lower_left, rel_tol=1e-14)
    assert abs(determinant(raw_identity) - 1) < 1e-14
    raw_ratio = abs(beta(raw_identity)) / radius**3
    print(f"r={radius:3d}, r^2 |beta_evolved|={radius**2 * evolved_beta:.9g}, "
          f"scaled step difference={scaled_convergence:.3g}, inverse error={reverse_error:.3g}, "
          f"|beta_raw_identity|/r^3={raw_ratio:.10g}")
    return raw_ratio


def dust_generator(radius, eta):
    x = (radius * eta)**2 / 18
    y = x / (1 + x)
    negative_frequency_squared = (2 / eta)**2 * (0.5 + y / 4 + 3 * y**2 / 4)
    return (0.0, 1.0, negative_frequency_squared, 0.0)


def dust_fundamental(radius, eta):
    alpha = radius**2 / 18
    x = alpha * eta**2
    y = x / (1 + x)
    # Multiply the decaying column by sqrt(1 + alpha) and divide the
    # growing column by the same constant. This keeps the Wronskian at one.
    decaying = sqrt((1 + alpha) / (1 + x)) / eta
    decaying_derivative = -(1 + y) * decaying / eta
    integral = (eta**3 / 3 + alpha * eta**5 / 5) / (1 + alpha)
    growing = decaying * integral
    growing_derivative = decaying_derivative * integral + 1 / decaying
    fundamental = (decaying, growing, decaying_derivative, growing_derivative)
    assert abs(determinant(fundamental) - 1) < 1e-14
    return fundamental


def check_dust_modes():
    # Solutions of the limiting equation are eta^3 and eta^-2.
    initial = (Fraction(1), Fraction(1), Fraction(3), Fraction(-2))
    final = (Fraction(8), Fraction(1, 4), Fraction(12), Fraction(-1, 4))
    limit = multiply(final, inverse(initial))
    limit_trace = limit[0] + limit[3]
    assert determinant(limit) == 1 and limit_trace == Fraction(29, 5)
    limit_lower_bound = (limit_trace / 2)**2 - 1
    assert limit_lower_bound == Fraction(741, 100)
    previous_trace = 2
    for radius in (4, 16, 64, 256, 512):
        generator = lambda eta: dust_generator(radius, eta)
        coarse = rk4(generator, 1, 2, 256)
        fine = rk4(generator, 1, 2, 512)
        assert maximum_difference(fine, coarse) < 2e-8
        exact_transfer = multiply(dust_fundamental(radius, 2), inverse(dust_fundamental(radius, 1)))
        analytic_error = maximum_difference(fine, exact_transfer)
        assert analytic_error < 2e-10
        assert analytic_error < maximum_difference(coarse, exact_transfer)
        assert abs(determinant(fine) - 1) < 1e-10
        assert fine[0] > 1 and fine[3] > 1
        trace = fine[0] + fine[3]
        assert previous_trace < trace < limit_trace
        previous_trace = trace
        lower_bound = (trace / 2)**2 - 1
        for frame in (IDENTITY, (1.25, 0.0, 0.3, 0.8)):
            transformed = multiply(multiply(inverse(frame), fine), frame)
            assert abs(transformed[0] + transformed[3] - trace) < 1e-13
            assert abs(beta(transformed))**2 >= lower_bound - 1e-10
        print(f"dust r={radius:3d}, trace={trace:.10g}, beta squared lower bound={lower_bound:.9g}, "
              f"analytic transfer error={analytic_error:.3g}")
    assert maximum_difference(fine, limit) < 0.001
    print(f"dust high-mode trace {limit_trace}, beta squared lower bound {limit_lower_bound}")


if __name__ == "__main__":
    radii = (16, 32, 64, 128, 256, 512)
    exact_limit = 7 * sqrt(3) / 36
    ratios = [check_radiation_mode(radius) for radius in radii]
    assert all(earlier > later > exact_limit for earlier, later in zip(ratios, ratios[1:]))
    assert abs(ratios[-1] / exact_limit - 1) < 1e-4
    print(f"raw endpoint comparison limit 7 sqrt(3)/36={exact_limit:.10g}")
    check_dust_modes()
