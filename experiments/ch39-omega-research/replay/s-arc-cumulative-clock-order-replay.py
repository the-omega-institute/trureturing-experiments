"""Certify the sign of the accumulated S-arc and throat lapse difference."""

from fractions import Fraction
from math import factorial


def arctangent_bounds(reciprocal):
    argument = Fraction(1, reciprocal)
    terms = 12
    partial = sum((-1)**k * argument**(2*k+1) / (2*k+1) for k in range(terms))
    return partial, partial + argument**(2*terms+1) / (2*terms+1)


atan5 = arctangent_bounds(5)
atan239 = arctangent_bounds(239)
pi_bounds = (16 * atan5[0] - 4 * atan239[1], 16 * atan5[1] - 4 * atan239[0])
pi_center = Fraction(3141592653589793, 10**15)
pi_error = Fraction(3, 10**15)
assert pi_center - pi_error <= pi_bounds[0] <= pi_bounds[1] <= pi_center + pi_error

dyadic_scale = 2**32


def cosine_square_bounds(x):
    angle = 2 * pi_center * x
    cosine = sum((-1)**k * angle**(2*k) / factorial(2*k) for k in range(12))
    # Taylor through degree 23 and the unit Lipschitz bound for cosine.
    error = angle**24 / factorial(24) + pi_error
    lower, upper = (1 + cosine - error) / 2, (1 + cosine + error) / 2
    return (
        max(Fraction(0), Fraction((lower * dyadic_scale).__floor__(), dyadic_scale)),
        min(Fraction(1), Fraction((upper * dyadic_scale).__ceil__(), dyadic_scale)),
    )


def from_cosine_square(q):
    return (1 - q) / (1 + q)


# On the first half C increases, while B=1-C^2 decreases.
cells_per_unit = 256
nodes = [Fraction(j, cells_per_unit) for j in range(cells_per_unit // 2 + 1)]
cosine_bounds = [cosine_square_bounds(x) for x in nodes]
positive_lower = Fraction(0)
negative_upper = Fraction(0)
negative_denominator = Fraction(67, 5)
assert negative_denominator**2 < 180
for j, upper_x in enumerate(nodes[1:]):
    lower_c = from_cosine_square(cosine_bounds[j][1])
    upper_c = from_cosine_square(cosine_bounds[j+1][0])
    lower_b, upper_b = 1 - upper_c**2, 1 - lower_c**2
    factor_lower = lower_b / 2 - 2 * upper_x**2 - 2 * upper_c * upper_x
    lower = min(lower_b * factor_lower, upper_b * factor_lower)
    lower = Fraction((lower * dyadic_scale).__floor__(), dyadic_scale)
    positive_lower += max(lower, 0) * Fraction(1, 18 * cells_per_unit)
    negative_upper += max(-lower, 0) / (negative_denominator * cells_per_unit)

assert isinstance(positive_lower, Fraction) and isinstance(negative_upper, Fraction)
assert positive_lower - 2 * negative_upper > Fraction(1, 5000)
print('PASS. Exact rational bounds prove P - 2N > 1/5000 for the lapse envelope.')
