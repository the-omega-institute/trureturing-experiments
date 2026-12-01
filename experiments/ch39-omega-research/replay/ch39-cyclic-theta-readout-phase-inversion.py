#!/usr/bin/env python3
"""Certify inversion and the small-readout law for the marked Serre phase."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
EXCEPTION = "ch39-cyclic-serre-phase-exception-set"
PRIME = "ch39-first36-nine-primes-to-wilson.py"
SOURCE_HASHES = {
    EXCEPTION + ".md": "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    EXCEPTION + ".py": "8cb35d77c30538e9d669175c0cad98fbacf192078d43cf76e7b6afe8c70fb957",
    PRIME: "6af8f36dea7c24827c9380cc4b9c5f40b603aae0a83f1e784832a570db15e15d",
}
HALF = Fraction(1, 2)
EDGE = Fraction(1, 64)
CHARACTERS = (0, 1, 2, 4)
FACTOR_COUNT = len(CHARACTERS)


def q(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def interval(left, right):
    return q(left).union(q(right))


def check_hashes(hashes):
    for name, expected in hashes.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name


def between(value, lower, upper):
    assert arb(lower) < value < arb(upper), (value, lower, upper)


def derivative_tail(cutoff):
    first = cutoff + 1
    # The quartic majorant dominates the explicit derivative polynomials.
    a = 150 * (first + 1)
    b = 126
    p = 200 * (first + 1)
    assert a**4 + 6 * a**2 * b + 3 * b**2 < p**4
    assert b <= a**2
    ratio = q(Fraction(first + 1, first) * Fraction(first + 2, first + 1)**4)
    assert ratio * q(Fraction(-3 * (2 * first - 1), 2)).exp() < q(HALF)
    tail = 16 * first * p**4 * q(Fraction(-3 * (first - 1)**2, 2)).exp()
    assert tail < arb("4.680e-27")
    return tail


def evaluate_line(line, t, order):
    """Differentiate the finite Gaussian Fourier sum in the source frame."""
    values = [acb(0) for _ in range(order + 1)]
    quadratic_t = line.quadratic * t
    curvature = 2 * line.quadratic
    for constant, linear in line.terms:
        term = (constant + t * (linear + quadratic_t)).exp()
        values[0] += term
        if order >= 1:
            slope = linear + 2 * quadratic_t
            values[1] += term * slope
        if order >= 2:
            square = slope**2
            values[2] += term * (square + curvature)
        if order >= 3:
            values[3] += term * slope * (square + 3 * curvature)
        if order >= 4:
            values[4] += term * (square**2 + 6 * square * curvature + 3 * curvature**2)
    return tuple(value + line.error for value in values)


def differentiated_product(factors):
    return sum(slope * prod(value for k, (value, _) in enumerate(factors) if k != j)
               for j, (_, slope) in enumerate(factors))


class Readout:
    def __init__(self, source, omega, steps, tail):
        self.source = source
        self.omega = omega
        self.steps = steps
        self.tail = tail
        self.lines = self.lines_for((0, 0))
        zeta = acb(0, 2 * arb.pi() / 5).exp()
        self.weights = tuple(tuple(zeta**((-m * j) % 5) for j in range(5))
                             for m in CHARACTERS)
        self.scales = self.fourier(q(HALF), 0)[0]
        assert all(abs(value) > 0 for value in self.scales)

    def lines_for(self, alpha):
        return tuple(
            self.source["ThetaLine"](
                self.omega, 2, alpha, (0, 0), (0, 0), (0, 0),
                (u1, u2), (u3 - u4, u4), self.tail,
            )
            for u1, u2, u3, u4 in self.steps
        )

    def fourier(self, t, order):
        rows = [evaluate_line(line, t, order) for line in self.lines]
        return tuple(tuple(sum(weight * row[k] for weight, row in zip(weights, rows, strict=True))
                           for weights in self.weights)
                     for k in range(order + 1))

    def factors(self, t, order):
        return tuple(tuple(value / scale for value, scale in zip(row, self.scales, strict=True))
                     for row in self.fourier(t, order))

    def value(self, t):
        return prod(self.factors(t, 0)[0]).real

    def slope(self, t):
        return differentiated_product(tuple(zip(*self.factors(t, 1), strict=True))).real

    def second(self, t):
        value, slope, second = self.factors(t, 2)
        total = sum(second[j] * prod(value[k] for k in range(FACTOR_COUNT) if k != j)
                    for j in range(FACTOR_COUNT))
        for i, j in combinations(range(FACTOR_COUNT), 2):
            total += 2 * slope[i] * slope[j] * prod(
                value[k] for k in range(FACTOR_COUNT) if k not in (i, j)
            )
        return total.real

    def raw_minimum(self, t, determinant, sign):
        columns = [tuple(evaluate_line(line, t, 0)[0] for line in self.lines_for(alpha))
                   for alpha in ((0, 0), (0, q(HALF)), (q(HALF), 0), (q(HALF), q(HALF)))]
        rows = tuple(zip(*columns, strict=True))
        return tuple(abs(determinant(submatrix, sign)) for submatrix in combinations(rows, 4))


def certify_monotonicity(readout):
    t = interval(0, EDGE)
    value, slope, second = readout.factors(t, 2)
    # Each nontrivial factor and its first derivative vanish exactly at zero.
    # Taylor integration encloses f/t^2 and f'/t by f''(I)/2 and f''(I).
    scaled = ((value[0], t * slope[0]), *((entry / 2, entry) for entry in second[1:]))
    near_zero = differentiated_product(scaled).real
    assert near_zero > 6000, near_zero
    half_cells = 16
    width = EDGE / half_cells
    near_half = max(readout.second(interval(HALF - (k + 1) * width, HALF - k * width)).upper()
                    for k in range(half_cells))
    assert near_half < -44, near_half
    print("D'(t)/t^5 on (0,1/64]:", near_zero.str(12, more=True))
    print("D''(t) on [31/64,1/2]:", f"cells={half_cells}",
          "upper endpoint =", near_half.str(12, more=True))

    pending = [(EDGE, HALF - EDGE, 0)]
    lower_bounds = []
    subdivisions = 0
    while pending:
        left, right, depth = pending.pop()
        center = (left + right) / 2
        enclosure = readout.slope(q(center)) + interval(left - center, right - center) * (
            readout.second(interval(left, right))
        )
        if enclosure > 0:
            lower_bounds.append(enclosure.lower())
            subdivisions = max(subdivisions, depth)
        else:
            assert depth < 16, (left, right, enclosure)
            pending.extend(((center, right, depth + 1), (left, center, depth + 1)))
    assert min(lower_bounds) > arb("2e-6")
    print("D' on [1/64,31/64]:",
          f"cells={len(lower_bounds)} depth={subdivisions}",
          "lower endpoint =", min(lower_bounds).str(14, more=True))


def certify_small_readouts(readout):
    center = readout.factors(arb(0), 2)
    leading = (center[0][0], *(value / 2 for value in center[2][1:]))
    coefficient = prod(leading).real
    between(coefficient, "1356.2280136121", "1356.2280136123")
    curvature = readout.second(q(HALF)) / 2
    between(curvature, "-24.75723578451", "-24.75723578450")

    disc = readout.factors(interval(0, EDGE), 4)
    errors = (disc[2][0] / 2, *(value / 24 for value in disc[4][1:]))
    # Telescope the difference of the two products after dividing by t^2.
    envelopes = tuple(abs(value) + q(EDGE**2) * abs(error)
                      for value, error in zip(leading, errors, strict=True))
    remainder = sum(abs(error) * prod(envelopes[k] for k in range(FACTOR_COUNT) if k != j)
                    for j, error in enumerate(errors))
    bound = (remainder.upper() / 1000).ceil().unique_fmpz()
    bound = int(bound) * 1000
    assert remainder < arb(bound) and bound == 21000
    edge_value = readout.value(q(EDGE))
    between(edge_value, "1.96e-8", "1.98e-8")
    c_lower = arb("1356.2280136121")
    factor_lower = c_lower - arb(bound) * q(EDGE**2)
    eta = arb(bound) * q(EDGE**2) / c_lower
    assert 0 < eta < 1 and factor_lower > 0
    relative = arb(bound) / (6 * c_lower) * (1 - eta)**q(Fraction(-7, 6))
    relative *= factor_lower**q(Fraction(-1, 3))
    assert relative < arb("0.235")
    assert arb("0.235") * arb("1.96e-8")**q(Fraction(1, 3)) < arb("0.000634")
    print("C =", coefficient.str(19, more=True), "B =", curvature.str(19, more=True))
    print("prefactor 2*C^(-1/6) =", (2 * coefficient**q(Fraction(-1, 6))).str(18, more=True))
    print("Taylor K =", bound, "D(1/64) =", edge_value.str(16, more=True),
          "relative error coefficient bound =", relative.str(12, more=True))


def certify_scale_and_quantiles(readout, witness, serre):
    determinant = witness["complex_determinant"]
    sign = serre["permutation_sign"]
    scale = readout.raw_minimum(q(HALF), determinant, sign)
    quartile = readout.value(q(Fraction(1, 4)))
    raw_quartile = readout.raw_minimum(q(Fraction(1, 4)), determinant, sign)
    for amplitude, at_quartile in zip(scale, raw_quartile, strict=True):
        between(amplitude, "1.27864806111323477", "1.27864806111323479")
        assert (at_quartile / amplitude).overlaps(quartile)
        assert amplitude.overlaps(scale[0])
    print("common raw norm at t=1/2:", scale[0].str(18, more=True))
    for p in (Fraction(1, 4), HALF, Fraction(3, 4)):
        print(f"quantile {p}:", readout.value(q(p / 2)).str(18, more=True))

    # Bracket the inverse of the exact interior readout 1/2.
    left, right = Fraction(0), HALF
    for _ in range(39):
        middle = (left + right) / 2
        value = readout.value(q(middle))
        if value < q(HALF):
            left = middle
        else:
            assert value > q(HALF), (middle, value)
            right = middle
    assert readout.value(q(left)) < q(HALF) < readout.value(q(right))
    phase = interval(left, right)
    between(phase, "0.3394313534245", "0.3394313534255")
    print("folded phase for D=1/2:", phase.str(15, more=True))


def certify_first_index(readout, witness):
    first = run_path(str(HERE / witness["FIRST_ZERO"]))
    hardy = run_path(str(HERE / witness["HARDY"]))["hardy_z"]
    first["first_zero_phases"](hardy)  # Count 0, 1 at the source's exact endpoints.
    prime = run_path(str(HERE / PRIME))
    bernoulli = prime["bernoulli_numbers"](2 * prime["HARDY_EM"][1])
    em = prime["EulerMaclaurin"](*prime["HARDY_EM"], bernoulli)
    pi = arb.pi()
    scale = prime["SCALE"]
    left = first["HEIGHT_TICK"] * scale // first["HEIGHT_DENOMINATOR"]
    right = left + 1
    # The whole identity certificate fits in this one finite-prime dyadic cell.
    assert (first["HEIGHT_TICK"] + 1) * scale < right * first["HEIGHT_DENOMINATOR"]
    signs = tuple(prime["critical_sign"](tick, em, bernoulli, pi)[0] for tick in (left, right))
    assert signs == (-1, 1)
    actual = interval(Fraction(left, scale), Fraction(right, scale))

    lo, hi = arb("14.51791962826223"), arb("14.51791962826224")

    def midpoint_equation(height):
        return acb(arb(1) / 4, height / 2).lgamma().imag - height * pi.log() / 2 + pi / 2

    assert (acb(arb(1) / 4, lo / 2).digamma().real - pi.log()) / 2 > 0
    assert midpoint_equation(lo) < 0 < midpoint_equation(hi)
    arc = (1 - arb(724) / 1734).acos() - (1 - arb(244) / 1734).acos()
    folded = tuple(1 - height * arc / (2 * pi) for height in (actual, lo.union(hi)))
    assert 0 < folded[1] < folded[0] < q(HALF)
    finite_prime, smooth = (readout.value(t) for t in folded)
    assert 0 < smooth < finite_prime < 1
    between(folded[0], "0.0729171721735", "0.0729171721746")
    between(folded[1], "0.047783819766328", "0.047783819766330")
    between(finite_prime, "0.00019109186081", "0.00019109186089")
    between(smooth, "0.0000157028161619", "0.0000157028161621")
    print(f"n=1, nine-prime height grid [{left},{right}]/{scale}, Hardy signs {signs}")
    for label, t, value in zip(("finite-prime", "smooth"), folded, (finite_prime, smooth),
                               strict=True):
        print(f"n=1 {label}: folded={t.str(14, more=True)}, D={value.str(12, more=True)},",
              f"percentile={(2*t).str(14, more=True)}")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 192
    check_hashes(SOURCE_HASHES)
    source = run_path(str(HERE / (EXCEPTION + ".py")))
    check_hashes(source["SOURCE_HASHES"])
    witness = run_path(str(HERE / (source["WITNESS"] + ".py")))
    check_hashes(witness["SOURCE_HASHES"])
    serre = run_path(str(HERE / witness["SERRE"]))
    x, y, steps, fixed = witness["marked_geometry"](serre)
    assert fixed == (4, 3, 2, 1)
    reflection = fmpz_mat(list(zip(steps[0], steps[4], steps[3], steps[2], strict=True)))
    metric = fmpz_mat([[5 * int(i == j) - 1 for j in range(4)] for i in range(4)])
    form = witness["form_matrix"](witness["F"])
    assert reflection.det() == 1
    assert reflection.transpose() * metric * reflection == metric
    assert reflection.transpose() * form * reflection == -form
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    assert all(abs(entry) < 2 for row in omega for entry in row)
    tail = derivative_tail(source["CUTOFF"])
    print("uniform Fourier tail for derivative orders 0..4:", tail.str(13, more=True))
    readout = Readout(source, omega, steps, tail)
    certify_monotonicity(readout)
    certify_small_readouts(readout)
    certify_scale_and_quantiles(readout, witness, serre)
    certify_first_index(readout, witness)


if __name__ == "__main__":
    main()
