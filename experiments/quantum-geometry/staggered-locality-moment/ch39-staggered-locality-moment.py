"""Exact rational series for the real staggered Noether obstruction."""

from fractions import Fraction
from math import factorial


DEGREE = 7


def series(*coefficients):
    """Coefficient tuple in Q[s]/(s^8)."""
    assert len(coefficients) <= DEGREE + 1
    return tuple(map(Fraction, coefficients)) + (Fraction(0),) * (DEGREE + 1 - len(coefficients))


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def scale(value, factor):
    return tuple(factor * coefficient for coefficient in value)


def subtract(left, right):
    return add(left, scale(right, -1))


def multiply(left, right):
    return tuple(sum(left[i] * right[n - i] for i in range(n + 1)) for n in range(DEGREE + 1))


def compose(coefficients, argument):
    assert argument[0] == 0
    result = series()
    for coefficient in reversed(coefficients):
        result = add(multiply(result, argument), series(coefficient))
    return result


def sin_series(argument):
    return compose(
        tuple(Fraction((-1) ** ((n - 1) // 2), factorial(n)) if n % 2 else 0
              for n in range(DEGREE + 1)),
        argument,
    )


def cos_series(argument):
    return compose(
        tuple(Fraction((-1) ** (n // 2), factorial(n)) if n % 2 == 0 else 0
              for n in range(DEGREE + 1)),
        argument,
    )


def fold_angle(argument):
    arcsine = series(0, 1, 0, Fraction(1, 6), 0, Fraction(3, 40), 0, Fraction(5, 112))
    return compose(arcsine, scale(sin_series(argument), Fraction(1, 2)))


def sin_squared(argument):
    sine = sin_series(argument)
    return multiply(sine, sine)


def euler(time_half_angle, x_half_angle, y_half_angle):
    return subtract(
        subtract(scale(sin_squared(time_half_angle), 4), sin_squared(x_half_angle)),
        scale(sin_squared(y_half_angle), Fraction(1, 4)),
    )


def scalar_pair(alpha, beta):
    small_angle = series(0, 1)
    rho = fold_angle(small_angle)
    offset = fold_angle(scale(small_angle, alpha))
    p_time = scale(add(rho, offset), Fraction(1, 2))
    q_time = scale(subtract(rho, offset), Fraction(1, 2))
    p_x = scale(small_angle, (1 + alpha) / 2)
    q_x = scale(small_angle, (1 - alpha) / 2)
    q_y = scale(beta, -1)

    # The null output has equal time and x covector entries.
    time_output = scale(sin_series(add(p_time, q_time)), 2)
    x_output = sin_series(add(p_x, q_x))
    assert time_output == x_output == sin_series(small_angle)
    assert add(beta, q_y) == series()

    # The time and x entries of B are parallel to this same null direction.
    assert sin_series(subtract(p_time, q_time)) == scale(sin_series(subtract(p_x, q_x)), Fraction(1, 2))

    p_euler = euler(p_time, p_x, beta)
    q_euler = euler(q_time, q_x, q_y)
    assert p_euler == q_euler
    d = scale(sin_series(subtract(beta, q_y)), Fraction(1, 4))
    # Store lambda/i so all coefficients stay rational.
    translation = add(sin_series(scale(p_time, 2)), sin_series(scale(q_time, 2)))
    assert translation == multiply(sin_series(small_angle), cos_series(offset))
    return p_euler, multiply(d, d), translation


def check_real_obstruction():
    strengths = (Fraction(0), Fraction(1, 2))
    beta = series(0, 0, 1)
    leading_residuals = (Fraction(-3, 64), Fraction(-27, 1024))
    leading_ratios = (Fraction(-19, 16), Fraction(-283, 256))
    translations = []
    for alpha, expected_residual, expected_ratio in zip(
        strengths, leading_residuals, leading_ratios, strict=True
    ):
        at_zero, zero_screen, _ = scalar_pair(alpha, series())
        assert at_zero[:4] == (0,) * 4 and at_zero[4] == expected_residual
        assert expected_residual == Fraction(-3, 64) * (1 - alpha ** 2) ** 2
        assert zero_screen == series()

        positive = scalar_pair(alpha, beta)
        negative = scalar_pair(alpha, scale(beta, -1))
        assert positive == negative
        off_shell, screen, translation = positive
        assert off_shell == subtract(at_zero, scale(sin_squared(beta), Fraction(1, 4)))
        assert screen == series(0, 0, 0, 0, Fraction(1, 4))
        assert off_shell[4] / screen[4] == expected_ratio
        translations.append(translation)
        print(f"alpha={alpha} gives E(s,0)/s^4 -> {at_zero[4]} and E(s,s^2)/d^2 -> {expected_ratio}.")

    mismatch = subtract(translations[1], translations[0])
    assert mismatch[:3] == (0, 0, 0) and mismatch[3] == Fraction(-1, 32)
    _, screen, _ = scalar_pair(strengths[1], beta)
    residual = multiply(screen, mismatch)
    assert residual == series(0, 0, 0, 0, 0, 0, 0, Fraction(-1, 128))
    print("The translation difference starts at -i s^3/32.")
    print("The second screen term at m_yy=-lambda_0 has coefficient -i/128 at degree seven.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_real_obstruction()
