"""Certify the minimum rounding degree on the entire six-jump height interval."""

import json
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, comb, floor, prod


# Offsets from 58850 certified in ch39-prime-six-zero-minimax.py at 6ddb21eb.
ROOT_CODES = (
    47969801169116,
    142641030743808,
    168439274922311,
    265445388209545,
    323169469232742,
    368133189937201,
)
SCALE = 10**14
LEVELS = tuple(F(j, 2) for j in range(1, 12, 2))
SAMPLES = (F(0), F(1, 5), F(12, 5), F(4))
Q = tuple(F(n, 10**8) for n in (-38079879, -67664599, 46023451, -6248283))
MARGIN = F(1, 20000)


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    @classmethod
    def point(cls, value):
        value = F(value)
        return cls(value, value)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    def __truediv__(self, other):
        if other.lo <= 0 <= other.hi:
            raise ArithmeticError("an interval divisor contains zero")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def outward(self, scale):
        return [floor(scale * self.lo), ceil(scale * self.hi)]


ZERO, ONE = Interval.point(0), Interval.point(1)


def obstruction(roots):
    rows, difference = [], ZERO
    table_upper = F(0)
    for x in SAMPLES:
        left = [root for root in roots if root.hi < x]
        right = [root for root in roots if x < root.lo]
        if len(left) + len(right) != len(roots):
            raise ArithmeticError(f"sample intersects a jump enclosure at {x}")
        k = len(left)
        point = Interval.point(x)
        factors = [point - root for root in roots]
        v = prod(factors, start=ONE)
        b = ZERO
        for j, root in enumerate(roots):
            basis = prod((factors[i] / (root - other) for i, other in enumerate(roots)
                          if i != j), start=ONE)
            b += Interval.point(LEVELS[j]) * basis
        half = F(1, 2)
        allowed = (Interval(k - half, k + half) - b) / v
        weight = 1 / prod(x - y for y in SAMPLES if x != y)
        difference += Interval.point(weight) * allowed
        bounds = allowed.outward(10**6)
        table_upper += max(weight * F(code, 10**6) for code in bounds)
        rows.append({"x": str(x), "count_offset": k, "weight": str(weight),
                     "Q_interval_times_1e6": bounds})
    if table_upper >= -F(3, 2000):
        raise ArithmeticError("the divided-difference certificate lost its strict margin")
    return {"samples": rows, "difference_times_1e8": difference.outward(10**8),
            "table_upper_bound": str(table_upper), "strict_upper_bound": "-3/2000"}


def multiply_linear(coefficients, constant, slope):
    result = [ZERO] * (len(coefficients) + 1)
    for i, coefficient in enumerate(coefficients):
        result[i] += coefficient * constant
        result[i + 1] += coefficient * slope
    return result


def newton_coefficients(nodes, levels):
    row = [Interval.point(y) for y in levels]
    coefficients = [row[0]]
    for order in range(1, len(nodes)):
        row = [(row[i + 1] - row[i]) / (nodes[i + order] - nodes[i])
               for i in range(len(row) - 1)]
        coefficients.append(row[0])
    return coefficients


def expand_nested(coefficients, shifts, origin, length):
    """Convert nested products of (x-shift) to powers of u with x=origin+length*u."""
    polynomial = [coefficients[-1]]
    for coefficient, shift in zip(reversed(coefficients[:-1]), reversed(shifts)):
        polynomial = multiply_linear(polynomial, origin - shift, length)
        polynomial[0] += coefficient
    return polynomial


def band_polynomial(roots, origin, length, boundary):
    """Enclose p, or (p-LEVELS[j])/(x-roots[j]) for a jump boundary j."""
    order = list(range(len(roots)))
    if boundary is not None:
        order.remove(boundary)
        order.insert(0, boundary)
    nodes = [roots[j] for j in order]
    coefficients = newton_coefficients(nodes, [LEVELS[j] for j in order])
    if boundary is not None:
        # The constant is the boundary level. Cancel its exact zero algebraically.
        nodes = nodes[1:]
        coefficients = coefficients[1:]
    b = expand_nested(coefficients, nodes[:-1], origin, length)
    vq = expand_nested([Interval.point(c) for c in Q], [ZERO] * (len(Q) - 1), origin, length)
    for root in nodes:
        vq = multiply_linear(vq, origin - root, length)
    for i, coefficient in enumerate(b):
        vq[i] += coefficient
    return vq


def bernstein_coefficients(power):
    degree = len(power) - 1
    return [sum((power[i] * Interval.point(F(comb(j, i), comb(degree, i)))
                 for i in range(j + 1)), start=ZERO) for j in range(degree + 1)]


def positive_cover(coefficients, depth=0):
    """Certify all u in [0,1] by exact midpoint de Casteljau subdivision."""
    lower = min(c.lo for c in coefficients)
    if lower > MARGIN:
        return lower, 1, depth
    if depth == 16:
        raise ArithmeticError("Bernstein subdivision failed to prove the requested margin")
    left, right = [coefficients[0]], [coefficients[-1]]
    half = Interval.point(F(1, 2))
    while len(coefficients) > 1:
        coefficients = [(a + b) * half for a, b in zip(coefficients, coefficients[1:])]
        left.append(coefficients[0])
        right.append(coefficients[-1])
    lbound, lleaves, ldepth = positive_cover(left, depth + 1)
    rbound, rleaves, rdepth = positive_cover(right[::-1], depth + 1)
    return min(lbound, rbound), lleaves + rleaves, max(ldepth, rdepth)


def witness(roots):
    boundaries = [ZERO, *roots, Interval.point(4)]
    rows = []
    for k, (origin, end) in enumerate(zip(boundaries, boundaries[1:])):
        lower_jump = k - 1 if k > 0 else None
        upper_jump = k if k < len(roots) else None
        lower = band_polynomial(roots, origin, end - origin, lower_jump)
        upper = band_polynomial(roots, origin, end - origin, upper_jump)
        if lower_jump is None:
            lower[0] += Interval.point(F(1, 2))
        if upper_jump is None:
            upper = [-coefficient for coefficient in upper]
            upper[0] += Interval.point(F(13, 2))
        for edge, polynomial in (("lower", lower), ("upper", upper)):
            bound, leaves, max_depth = positive_cover(bernstein_coefficients(polynomial))
            rows.append({"count_offset": k, "edge": edge, "leaves": leaves,
                         "max_depth": max_depth, "lower_bound_times_1e8": floor(bound * 10**8)})
    return {"Q_ascending": list(map(str, Q)), "strict_factored_margin": str(MARGIN),
            "Bernstein_covers": rows}


def main():
    roots = [Interval(F(code, SCALE), F(code + 1, SCALE)) for code in ROOT_CODES]
    if not (0 < roots[0].lo and roots[-1].hi < 4
            and all(left.hi < right.lo for left, right in zip(roots, roots[1:]))):
        raise ArithmeticError("jump enclosures are not strictly separated inside (0,4)")
    if Q[-1] == 0:
        raise ArithmeticError("the witness must have a nonzero cubic term")
    print(json.dumps({"minimum_degree": 9, "obstruction": obstruction(roots),
                      "witness": witness(roots)}, indent=2))


if __name__ == "__main__":
    main()
