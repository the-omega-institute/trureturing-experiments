"""Replay the local exclusions and rational Jacobian identifications for #9415."""

from fractions import Fraction
from itertools import product
from math import isqrt


# Each form is stored as the coefficients of p², pq, and q².
FORMS = ((1, 0, 1), (2, 2, 1), (2, 6, 5), (3, 4, 2), (3, 3, 1), (14, 6, 1))
SQUAREFREE_PRODUCTS = (130, 130, 130, 66, 273, 210)
CHOICES = tuple(
    tuple(d for d in range(1, bound + 1) if bound % d == 0)
    for bound in SQUAREFREE_PRODUCTS
)
SIEVE_STEPS = ((2, 6, 768), (3, 4, 52), (5, 3, 9), (7, 3, 8), (13, 3, 7))

# Cremona coefficients (a2, a4, a6). All four rows have a1 = a3 = 0,
# rank 0, and torsion order 4 in the pinned table cited in the README.
CURVES = {
    "40a3": (0, -2, 1),
    "32a4": (0, -11, 14),
    "16800j1": (-1, -1758, 28512),
    "96a1": (1, -2, 0),
}

# Each entry records the known slope, a pair of form indices, and the
# target curve with the coordinate scaling needed for the isomorphism.
EXCLUSIONS = {
    (1, 1, 5, 2, 1, 1): ((0, 1), (0, 1), "40a3", 1),
    (1, 2, 2, 3, 3, 14): ((1, 0), (1, 2), "32a4", 2),
    (1, 10, 26, 11, 7, 70): ((-3, 4), (4, 5), "16800j1", 7),
    (2, 1, 1, 1, 1, 1): ((-1, 1), (1, 2), "32a4", 1),
    (5, 2, 10, 3, 1, 6): ((-1, 2), (1, 4), "96a1", 1),
    (5, 5, 1, 6, 7, 5): ((-2, 1), (0, 1), "40a3", 5),
}
POSITIVE_TWIST = (2, 5, 13, 1, 7, 21)


def evaluate(form, p, q):
    a, b, c = form
    return a * p * p + b * p * q + c * q * q


def local_square_class(value, prime, precision=None):
    if value == 0:
        return None
    valuation = 0
    while value % prime == 0:
        value //= prime
        valuation += 1
    unit_digits = 3 if prime == 2 else 1
    if precision is not None and precision - valuation < unit_digits:
        return None
    unit_class = value % 8 if prime == 2 else pow(value, (prime - 1) // 2, prime)
    return valuation % 2, unit_class


def sieve(candidates, prime, precision):
    modulus = prime**precision
    target_classes = [
        {d: local_square_class(d, prime) for d in column}
        for column in CHOICES
    ]

    # A primitive pair has a unit coordinate. Dividing both coordinates
    # by a unit multiplies every quadratic value by a square.
    projective_points = [(p, 1) for p in range(modulus)]
    projective_points.extend((1, q) for q in range(0, modulus, prime))

    possible = set()
    for p, q in projective_points:
        matching_columns = []
        for form, targets in zip(FORMS, target_classes):
            residue = evaluate(form, p, q) % modulus
            square_class = local_square_class(residue, prime, precision)
            # For unresolved residues, retain every candidate in the column.
            matching_columns.append(
                [d for d, target in targets.items() if square_class is None or target == square_class]
            )
        possible.update(row for row in product(*matching_columns) if row in candidates)
    return possible


def verify_point(square_classes, slope):
    for form, square_class in zip(FORMS, square_classes):
        quotient, remainder = divmod(evaluate(form, *slope), square_class)
        assert remainder == 0 and quotient > 0 and isqrt(quotient)**2 == quotient


def jacobian_coefficients(square_classes, indices):
    i, j = indices
    a, b, c = FORMS[i]
    d, e, f = FORMS[j]
    b, e = Fraction(b, 2), Fraction(e, 2)
    scale = square_classes[i] * square_classes[j]
    leading = scale * (a * c - b * b)
    quadratic = scale * (a * f + c * d - 2 * b * e)
    linear = scale * (d * f - e * e)
    # The determinant cubic has coefficients (leading, quadratic, linear, 0).
    # Multiply both affine coordinates by its leading coefficient.
    return quadratic, leading * linear


def verify_isomorphism(quadratic, linear, target, scale):
    target_quadratic, target_linear, target_constant = target
    shift = (scale**2 * target_quadratic - quadratic) / 3
    # Substitute x = scale² * x' + shift and y = scale³ * y'.
    assert 3 * shift**2 + 2 * quadratic * shift + linear == scale**4 * target_linear
    assert shift**3 + quadratic * shift**2 + linear * shift == scale**6 * target_constant


def main():
    candidates = set(product(*CHOICES))
    assert len(candidates) == 524288
    for prime, precision, expected_count in SIEVE_STEPS:
        candidates = sieve(candidates, prime, precision)
        assert len(candidates) == expected_count, (prime, len(candidates))
        print(f"Modulo {prime}^{precision}: {len(candidates)} twists remain")
    assert candidates == EXCLUSIONS.keys() | {POSITIVE_TWIST}

    for twist, (slope, indices, label, scale) in EXCLUSIONS.items():
        verify_point(twist, slope)
        quadratic, linear = jacobian_coefficients(twist, indices)
        verify_isomorphism(quadratic, linear, CURVES[label], scale)
        print(f"{slope}: y^2 = x^3 + {quadratic} x^2 + {linear} x -> {label}")

    verify_point(POSITIVE_TWIST, (1, 1))
    print(f"Remaining twist for positive slopes: {POSITIVE_TWIST}")


if __name__ == "__main__":
    main()
