"""Casimir projections and sharp zero-error success for 64 ordered addresses."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, isqrt

OCTIC = (0, -1, 0, 0, -7, 0, 0, 8)
SPINS = range(8)
CLASSES = (
    ("same vertex", 0, 8, 1),
    ("adjacent", Fraction(-1, 2), 12, 2),
    ("face diagonal", 1, 12, 2),
    ("opposite", None, 4, 2),
)
RECIPROCAL_SUCCESS = Fraction(280, 369)


def septic(root):
    """Divide the homogeneous octic by U-root*V, or by V at infinity."""
    if root is None:
        return OCTIC
    quotient = [Fraction(0)] * 8
    for power in range(7, 0, -1):
        quotient[power - 1] = OCTIC[power] + root * quotient[power]
    if OCTIC[0] + root * quotient[0]:
        raise ArithmeticError("chosen linear form is not an octic factor")
    return quotient


def casimir(vector):
    result = {}
    for (a, b), value in vector.items():
        magnetic = a + b - 7
        diagonal = magnetic * (magnetic + 1) + (7 - a) * (a + 1) + (7 - b) * (b + 1)
        transitions = (
            ((a, b), diagonal),
            ((a + 1, b - 1), (7 - a) * b),
            ((a - 1, b + 1), a * (7 - b)),
        )
        for position, factor in transitions:
            if factor:
                result[position] = result.get(position, 0) + factor * value
    return {key: value for key, value in result.items() if value}


def inner(left, right):
    return sum(
        value * right.get((a, b), 0) * Fraction(1, 2 ** (a + b) * comb(7, a) * comb(7, b))
        for (a, b), value in left.items()
    )


def subtract_multiple(left, right, factor):
    keys = left.keys() | right.keys()
    result = {key: left.get(key, 0) - factor * right.get(key, 0) for key in keys}
    return {key: value for key, value in result.items() if value}


def spin_weights(root):
    vector = {(a, b): Fraction(x) * y for a, x in enumerate(septic(0))
              for b, y in enumerate(septic(root)) if x and y}
    norm = inner(vector, vector)
    weights = []
    for spin in SPINS:
        eigenvalue = spin * (spin + 1)
        projection = vector
        denominator = 1
        for other in SPINS:
            if other != spin:
                other_value = other * (other + 1)
                projection = subtract_multiple(casimir(projection), projection, other_value)
                denominator *= eigenvalue - other_value
        projection = {key: value / denominator for key, value in projection.items()}
        if subtract_multiple(casimir(projection), projection, eigenvalue):
            raise ArithmeticError(f"Casimir eigenvector check failed for spin {spin}")
        weight = inner(projection, projection) / norm
        if weight != inner(vector, projection) / norm:
            raise ArithmeticError(f"orthogonal projection check failed for spin {spin}")
        weights.append(weight)
    if sum(weights) != 1:
        raise ArithmeticError("spin probabilities do not sum to one")
    return weights


def sqrt_interval(value, scale):
    floor = isqrt(value.numerator * scale ** 2 // value.denominator)
    lower = Fraction(floor, scale)
    upper = lower if lower ** 2 == value else Fraction(floor + 1, scale)
    return lower, upper


def branch_cost(weights, directions):
    """Return rational bounds on the reciprocal success of one ordered report."""
    roots = [sqrt_interval(weight * (2 * spin + 1), 10 ** 48)
             for spin, weight in enumerate(weights)]
    costs = []
    for bound in (0, 1):
        odd = sum(pair[bound] for pair in roots[1::2])
        even = sum(pair[bound] for pair in roots[::2])
        costs.append(directions * (odd ** 2 + even ** 2) / RECIPROCAL_SUCCESS ** 2)
    return costs


def certified_decimal(lower, upper, digits):
    scale = 10 ** digits
    lo, hi = (value.numerator * scale // value.denominator for value in (lower, upper))
    if lo != hi:
        raise ArithmeticError("interval does not certify all requested decimal places")
    with localcontext() as context:
        context.prec = digits + 2
        return f"{Decimal(lo) / Decimal(scale):.{digits}f}"


def main():
    total_lower = total_upper = Fraction(0)
    for name, root, multiplicity, directions in CLASSES:
        weights = spin_weights(root)
        if directions == 1 and any(weights[::2]):
            raise ArithmeticError("the identical pair must have only odd spins")
        lower, upper = branch_cost(weights, directions)
        total_lower += multiplicity * lower
        total_upper += multiplicity * upper
        print(f"{name} ({multiplicity} unordered pairs)")
        print("  spin weights  " + ", ".join(map(str, weights)))
        print("  branch rate   " + certified_decimal(1 / upper, 1 / lower, 32))
    print("worst-address rate  " + certified_decimal(1 / total_upper, 1 / total_lower, 40))


if __name__ == "__main__":
    main()
