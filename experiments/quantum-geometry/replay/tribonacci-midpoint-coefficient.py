#!/usr/bin/env python3
"""Enclose the typical midpoint coefficient at rho=1/2 using Python 3."""
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
import json


SCALE = 10**24
UNIT_ERROR = Fraction(1, 10**16)
GRID = 1024
DEPTH = 18
PANELS = 22
NODES = tuple(map(Fraction, (
    "0.1834346424956498", "0.5255324099163290",
    "0.7966664774136267", "0.9602898564975363",
)))
WEIGHTS = tuple(map(Fraction, (
    "0.1813418916891810", "0.1568533229389437",
    "0.1111905172266872", "0.0506142681451881",
)))


@dataclass(frozen=True, slots=True)
class Interval:
    """Endpoints are integers divided by SCALE."""

    lo: int
    hi: int

    @staticmethod
    def around(x, y=None):
        x = Fraction(x) * SCALE
        y = x if y is None else Fraction(y) * SCALE
        return Interval(x.numerator // x.denominator, -(-y.numerator // y.denominator))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // SCALE, -(-max(products) // SCALE))

    def __truediv__(self, other):
        assert other.lo > 0
        reciprocal = Interval(SCALE**2 // other.hi, -(-SCALE**2 // other.lo))
        return self * reciprocal

    def log(self):
        assert self.lo > 0
        with localcontext() as ctx:
            ctx.prec = 56
            left = (Decimal(self.lo) / Decimal(SCALE)).ln()
            right = (Decimal(self.hi) / Decimal(SCALE)).ln()
            # The quotients above are exact finite decimals. Decimal.ln is
            # correctly rounded. Its adjacent context numbers enclose the log.
            return Interval.around(left.next_minus(), right.next_plus())

    def absolute_upper(self):
        upper = max(abs(self.lo), abs(self.hi))
        return Interval(upper, upper)

    def sample(self):
        assert Fraction(self.hi - self.lo, SCALE) <= UNIT_ERROR
        return self.lo


I = Interval.around
ZERO, ONE, TWO = I(0), I(1), I(2)
BETA_LO = Fraction("1.8392867552141611325518525")
BETA_HI = Fraction("1.8392867552141611325518526")
Q_LO = Fraction("0.8164965809277260327324280")
Q_HI = Fraction("0.8164965809277260327324281")
A4_LO = Fraction("0.9701425001453318940756258")
A4_HI = Fraction("0.9701425001453318940756259")
assert BETA_LO > 1 and BETA_LO**3 - BETA_LO**2 - BETA_LO - 1 < 0
assert BETA_HI**3 - BETA_HI**2 - BETA_HI - 1 > 0
assert 0 < Q_LO and 3 * Q_LO**2 < 2 < 3 * Q_HI**2
assert 0 < A4_LO and 17 * A4_LO**2 < 16 < 17 * A4_HI**2
BETA, Q, A4 = I(BETA_LO, BETA_HI), I(Q_LO, Q_HI), I(A4_LO, A4_HI)
LAMBDA = BETA * BETA * BETA * BETA
INV_LAMBDA = ONE / LAMBDA
RATE = I(5) * INV_LAMBDA
A = I(Fraction(1, 6))  # alpha squared
Q2 = I(Fraction(2, 3))
A4_SQ = I(Fraction(16, 17))
a = (ONE + Q) / TWO
A_SQ = a * a
W_B, W_C = BETA - ONE, ONE / BETA
V_B, V_C = W_C, W_C * W_C
P = INV_LAMBDA / (ONE + V_B * W_B + V_C * W_C)
RESET_SMALL = ONE / (LAMBDA * BETA)
RESET_BIG = (I(3) + I(3) * V_B + V_C) * RESET_SMALL
assert RATE.hi < 44 * SCALE // 100
assert (ONE - A_SQ - A).lo > 8 * SCALE // 1000
assert W_B.hi < 84 * SCALE // 100
assert ((-I(Fraction(1, 125)).log()) + I(Fraction(84, 100))
        * I(Fraction(6, 5)).log()).hi < 5 * SCALE


def compose(outer, inner):
    a, b, c, d = outer
    e, f, g, h = inner
    return (a * e + b * g, a * f + b * h,
            c * e + d * g, c * f + d * h)


def derivative_bounds(matrix):
    a, b, c, d = matrix
    minimum = min(d.lo, (c + d).lo)
    denominator = Interval(minimum, minimum)
    slope = (a * d - b * c).absolute_upper() / (denominator * denominator)
    curvature = TWO * c.absolute_upper() * slope / denominator
    return Interval(slope.hi, slope.hi), Interval(curvature.hi, curvature.hi)


def interpolation_error(maps, u):
    # R_(j+1)=g+P R_j. Bound the first derivative in one step,
    # and use R_(j+2)=g+P g+P^2 R_j for the second derivative.
    l, l2, m, ll, mm = ZERO, ZERO, ZERO, ZERO, ZERO
    for outer in maps:
        slope, curvature = derivative_bounds(outer)
        l, l2, m = l + slope, l2 + slope * slope, m + curvature
        for inner in maps:
            slope, curvature = derivative_bounds(compose(outer, inner))
            ll, mm = ll + slope * slope, mm + curvature
    l, l2, m = l * INV_LAMBDA, l2 * INV_LAMBDA, m * INV_LAMBDA
    ll, mm = ll * INV_LAMBDA * INV_LAMBDA, mm * INV_LAMBDA * INV_LAMBDA
    a_loss = A / (ONE - u * (A_SQ + A))
    b_loss = A / (ONE - u * A)
    g1 = a_loss + W_B * b_loss
    g2 = u * (a_loss * a_loss + W_B * b_loss * b_loss)
    lip = g1 / (ONE - l)
    assert lip.hi < 40 * SCALE
    curvature = ((ONE + l2) * g2 + m * g1 + mm * lip) / (ONE - ll)
    return (curvature / (I(8 * GRID**2) * (ONE - RATE))).hi


def grid_position(z):
    assert -UNIT_ERROR * SCALE <= z <= (1 + UNIT_ERROR) * SCALE
    z = min(SCALE, max(0, z))
    index, fraction = divmod(GRID * z, SCALE)
    if index == GRID:
        return GRID - 1, SCALE
    return index, fraction


def interpolate(values, position):
    i, fraction = position
    return (values[i] * (SCALE - fraction) + values[i + 1] * fraction) // SCALE


def loss(u, x):
    return -(ONE - u * x).log() / u


def node(y):
    u = I(y * y)
    us, ua = u * A, u * A_SQ
    maps = (
        (Q2 - ua, A, -us, ONE - ua),
        (ZERO, A_SQ, -us, ONE),
        (A, ZERO, ZERO, ONE),
        (-A, ONE, -us, ONE),
        (-us, ONE - A_SQ, -us, ONE - ua),
    )
    error = interpolation_error(maps, u)
    values, positions = [], []
    for i in range(GRID + 1):
        z = I(Fraction(i, GRID))
        x = A * z
        g = W_B * loss(u, x) + loss(u, A_SQ + x)
        values.append(g.sample())
        positions.append(tuple(
            grid_position(((a * z + b) / (c * z + d)).sample())
            for a, b, c, d in maps
        ))
    assert min(values) >= 0 and max(values) <= 5 * SCALE
    inverse = INV_LAMBDA.sample()
    grid = [0] * (GRID + 1)
    for _ in range(DEPTH):
        grid = [
            val + inverse * sum(interpolate(grid, pos) for pos in locations) // SCALE
            for val, locations in zip(values, positions)
        ]
    atom = (ONE - A4_SQ) / (ONE - u * A4_SQ)
    result = (RESET_BIG.sample() * (grid[0] + grid[-1])
              + RESET_SMALL.sample() * (
                  interpolate(grid, grid_position(atom.sample()))
                  + interpolate(grid, grid_position(A4_SQ.sample()))
              )) // SCALE
    # Each approximate map, mass and g is within UNIT_ERROR. Grid
    # values are in [0,9]. Lipschitz <40 and rate <.44 give at most
    # 80*UNIT_ERROR per update, and another 80*UNIT_ERROR at reset.
    # The interpolation bound includes all updates and the final reset.
    return Fraction(result, SCALE), Fraction(error, SCALE) + 300 * UNIT_ERROR


def main():
    assert all(0 < x < 1 for x in NODES) and all(w > 0 for w in WEIGHTS)
    assert 2 * sum(WEIGHTS) == 1
    moment_error = max(
        abs(2 * sum(w * x**k for x, w in zip(NODES, WEIGHTS)) - Fraction(1, k + 1))
        for k in range(0, 16, 2)
    )
    assert moment_error < Fraction(1, 10**14)
    estimate, grid_error = Fraction(0), Fraction(0)
    for j in range(PANELS):
        half = Fraction(1, 2**(j + 2))
        center = 1 - 3 * half
        for x, w in zip(NODES, WEIGHTS):
            for direction in (-1, 1):
                value, error = node(center + direction * half * x)
                weight = 2 * half * w
                estimate += weight * value
                grid_error += weight * error
    # Positive power series in y and f_D(1-) <= 5. On each panel
    # the half-width/(1-center) is 1/3. The moment_error bound controls the degree-15 polynomial.
    # Its odd moments vanish by symmetry.
    quadrature_error = Fraction(10, 3**16) + 5 * moment_error
    quadrature_tail = Fraction(5, 2**PANELS)
    integral = I(estimate - grid_error - quadrature_error,
                 estimate + grid_error + quadrature_error + quadrature_tail)
    log2 = TWO.log()
    y4 = (ONE - A4) / TWO
    h4 = -TWO * (y4 * y4.log() + (ONE - y4) * (ONE - y4).log())
    p_even = P * (W_C * (TWO + TWO * V_B + V_C) + W_B * (TWO + V_B))
    omitted = ONE
    for _ in range(DEPTH):
        omitted = omitted * RATE
    prefactor = TWO * BETA * P / LAMBDA.log()
    finite_coefficient = ((p_even * log2 + P * h4) / LAMBDA.log()
                          + prefactor * ((W_B + TWO) * log2 * (ONE - omitted) - integral))
    entropy_tail = prefactor * (W_B + ONE) * log2 * omitted
    enclosure = Interval(finite_coefficient.lo, finite_coefficient.hi + entropy_tail.hi)
    # Exact comparison with the decimal bounds stated in the chapter.
    assert enclosure.lo > I("0.12149194").hi
    assert enclosure.hi < I("0.12149226").lo
    with localcontext() as ctx:
        ctx.prec = 56
        def decimal_text(n):
            return str(Decimal(n) / SCALE)
        print(json.dumps({
            "depth": DEPTH, "grid_intervals": GRID, "panels": PANELS,
            "lower": decimal_text(enclosure.lo), "upper": decimal_text(enclosure.hi),
            "grid_and_arithmetic_error": decimal_text(I(grid_error).hi),
            "quadrature_error": decimal_text(I(quadrature_error).hi),
            "quadrature_tail": decimal_text(I(quadrature_tail).hi),
            "coefficient_history_tail": decimal_text(entropy_tail.hi),
        }, sort_keys=True))


if __name__ == "__main__":
    main()
