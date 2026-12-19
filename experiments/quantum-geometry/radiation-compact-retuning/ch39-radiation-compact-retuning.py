"""Check the branch witness using rational polynomial histories on [1,2]."""

from fractions import Fraction
from math import comb, factorial


def derivative(polynomial):
    return [power * coefficient for power, coefficient in enumerate(polynomial) if power]


def add(left, right, right_scale=1):
    size = max(len(left), len(right))
    return [(left[j] if j < len(left) else 0) + right_scale * (right[j] if j < len(right) else 0)
            for j in range(size)]


def wave(polynomial, frequency, order):
    for _ in range(order):
        dd = derivative(derivative(polynomial))
        polynomial = add(dd, polynomial, frequency**2)
    return polynomial


def branch_integral(polynomial, frequency, terms=55):
    """Enclose ∫₁² P(u) sin(k u)/u du by integrating the sine series."""
    result = Fraction()
    for j in range(terms):
        power = 2 * j
        integral = sum(Fraction(coefficient * (2**(n + power + 1) - 1), n + power + 1)
                       for n, coefficient in enumerate(polynomial) if coefficient)
        result += (-1)**j * Fraction(frequency**(power + 1), factorial(power + 1)) * integral
    # Taylor's remainder of degree 2*terms and u in [1,2].
    next_power = 2 * terms + 1
    error = (Fraction((2 * abs(frequency))**next_power, factorial(next_power))
             * sum(abs(coefficient) * 2**n for n, coefficient in enumerate(polynomial)))
    return result, error


def bump_polynomial():
    # (u-1)^16 (2-u)^16 on [1,2], with zero extension at both endpoints.
    width = 16
    result = [0] * (2 * width + 1)
    for j in range(width + 1):
        for k in range(width + 1):
            result[j + k] += ((-1)**(width - j + k) * comb(width, j)
                              * comb(width, k) * 2**(width - k))
    return result


def check_witness():
    base = bump_polynomial()
    for k in (-1, 1):
        for order in range(4):
            obstructed = wave(base, k, order + 2)
            seed = add(wave([0] + base, k, 1), derivative(base), -(2 * order + 6))
            retunable = wave(seed, k, order + 2)
            obstructed_value, obstructed_error = branch_integral(obstructed, k)
            retunable_value, retunable_error = branch_integral(retunable, k)
            assert obstructed_error < Fraction(1, 10**30)
            assert retunable_error < Fraction(1, 10**30)
            assert k * obstructed_value > obstructed_error
            assert abs(retunable_value) <= retunable_error
            print(f"k={k:+d}, m={order}: nonzero witness {float(obstructed_value):+.7e}, "
                  f"retunable enclosure radius {float(retunable_error):.2e}")


def check_shadow():
    """Check the late shift and the reflected-source transform at rational data."""
    for u in (Fraction(1), Fraction(3, 2), Fraction(2)):
        for time in (Fraction(5, 2), Fraction(3), Fraction(7)):
            lag = (time - u) / 2
            shifted = 1 / (4 * lag * (time - lag))
            reflected = (1 / (time - u) - 1 / (time + u)) / (2 * u)
            assert shifted == reflected == 1 / (time**2 - u**2)
    print("Late shift and reflected-source identity: all nine rational cases passed")


if __name__ == "__main__":
    check_witness()
    check_shadow()
