"""Certify the uniform squared-zeta-ordinate gaps using only rational arithmetic."""

from fractions import Fraction as Q
from math import factorial


def log_lower(x):
    """Truncate the positive atanh series for log(x), for x > 1."""
    z = (x - 1) / (x + 1)
    return 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(64))


def zero_budget_upper():
    n = 64
    harmonic = sum(Q(1, j) for j in range(1, n + 1))
    gamma_upper = harmonic - 6 * log_lower(Q(2)) - Q(1, 2 * (n + 1))
    # Machin's identity and alternating bounds for arctan(1/5), arctan(1/239).
    pi_lower = 16 * sum(Q((-1) ** j, (2 * j + 1) * 5 ** (2 * j + 1))
                        for j in range(4)) - Q(4, 239)
    return (2 + gamma_upper - log_lower(4 * pi_lower)) / 2


def exp_half_bounds():
    partial = sum(Q(1, 2**j * factorial(j)) for j in range(17))
    # Every ratio after the first omitted term is below 1/2.
    return partial, partial + 2 * Q(1, 2**17 * factorial(17))


def prefactor(s):
    return s / (2 * (s + 1) * (s + 2))


def inverse_moment_lower(order, budget, exp_lower, exp_upper, sqrt3_lower):
    def tail_polynomial(s):
        return sum(s**j / factorial(j) for j in range(order))

    integral_lower = Q(0)
    for j in range(16):
        left, right = Q(j, 2), Q(j + 1, 2)
        interval_mass = (tail_polynomial(left) / exp_upper**j
                         - tail_polynomial(right) / exp_lower ** (j + 1))
        kernel_lower = min(prefactor(left), prefactor(right))
        product_lower = 1 - (2 * right + 1) * budget
        integral_lower += interval_mass * kernel_lower * product_lower
    tail_upper = tail_polynomial(Q(42)) / (2 * exp_lower**84)
    return 4 * sqrt3_lower * (integral_lower - tail_upper)


def certify(label, comparison):
    if not comparison:
        raise ArithmeticError(f"Failed certificate: {label}")
    print(label)


def main():
    budget = Q(29, 1250)
    certify("Zero sum < 0.0232, counted with multiplicity", zero_budget_upper() < budget)
    certify("Every sampled square > 42", 1 / budget - Q(1, 4) > 42)

    exp_lower, exp_upper = exp_half_bounds()
    sqrt3_lower, sqrt3_upper = Q(1732050, 10**6), Q(1732051, 10**6)
    certify("sqrt(3) enclosed", sqrt3_lower**2 < 3 < sqrt3_upper**2)
    f_gap = (1 - 3 * budget) / (sqrt3_upper * exp_upper**2)
    certify("F(1) gap > 0.1976", f_gap > Q(1976, 10**4))
    for order, threshold in ((2, Q(4074, 10**4)), (3, Q(4045, 10**4))):
        lower = inverse_moment_lower(order, budget, exp_lower, exp_upper, sqrt3_lower)
        certify(f"M_{order} gap > {threshold}", lower > threshold)


if __name__ == "__main__":
    main()
