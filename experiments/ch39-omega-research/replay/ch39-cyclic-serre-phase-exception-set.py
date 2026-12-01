#!/usr/bin/env python3
"""Outward-ball certificate for the whole pentagram phase circle."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx, fmpz_mat


HERE = Path(__file__).resolve().parent
WITNESS = "ch39-cyclic-serre-explicit-first-zero-theta"
SOURCE_HASHES = {
    WITNESS + ".py": "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    WITNESS + ".md": "fc99fffabae4789d2cc6f2aa11139da92e20da48d543b707a0fcce0adefe93b7",
}
CUTOFF = 8
CHARACTERS = (0, 1, 2, 4)
ENDPOINT_WIDTH = Fraction(1, 32)
HALF = Fraction(1, 2)


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def image(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def tail_bound():
    # For m=max(|n|)>=9 each term and its first two derivatives are
    # bounded by (200*(m+1))**2 * exp(-3*(m-1)**2/2).
    first = CUTOFF + 1
    ratio = (Fraction(first + 1, first) * Fraction(first + 2, first + 1)**2)
    assert rational(ratio) * rational(Fraction(-3 * (2 * first - 1), 2)).exp() < arb(1) / 2
    error = 16 * first * (200 * (first + 1))**2 * rational(
        Fraction(-3 * (first - 1)**2, 2)
    ).exp()
    assert error < arb("2e-33")
    return error


class ThetaLine:
    """A theta series on affine p(t),q(t) in the marked unitary frame."""

    def __init__(self, omega, level, alpha, beta, p0, q0, p_step, q_step, tail):
        self.error = acb(arb(0, tail.upper()), arb(0, tail.upper()))
        self.quadratic = acb(0, arb.pi() * level) * (
            dot(q_step, image(omega, q_step)) + dot(q_step, p_step)
        )
        self.terms = []
        for n in product(range(-CUTOFF, CUTOFF + 1), repeat=2):
            w = add(n, alpha)
            shifted = add(w, q0)
            twice_w_plus_q = add(tuple(2 * a for a in w), q0)
            omega_shifted = image(omega, shifted)
            constant = acb(0, arb.pi() * level) * (
                dot(shifted, omega_shifted) + dot(twice_w_plus_q, p0)
            ) + acb(0, 2 * arb.pi() * dot(w, beta))
            linear = acb(0, arb.pi() * level) * (
                2 * dot(q_step, omega_shifted)
                + dot(q_step, p0) + dot(twice_w_plus_q, p_step)
            )
            self.terms.append((constant, linear))

    def evaluate(self, t, derivative):
        value = acb(0)
        quadratic_t = self.quadratic * t
        for constant, linear in self.terms:
            term = (constant + t * (linear + quadratic_t)).exp()
            if derivative:
                slope = linear + 2 * quadratic_t
                term *= slope if derivative == 1 else slope**2 + 2 * self.quadratic
            value += term
        return value + self.error


class CyclicFactors:
    def __init__(self, lines):
        self.lines = lines
        zeta = acb(0, 2 * arb.pi() / 5).exp()
        self.weights = [tuple(zeta**((-m * j) % 5) for j in range(5))
                        for m in CHARACTERS]
        # A positive real projection suffices for each complex factor.
        self.projections = [acb(1), zeta, zeta, zeta**4]

    def evaluate(self, t, derivative):
        rows = [line.evaluate(t, derivative) for line in self.lines]
        return tuple(dot(weights, rows) for weights in self.weights)

    def project(self, t, derivative):
        return tuple((phase * value).real for phase, value in
                     zip(self.projections, self.evaluate(t, derivative), strict=True))


def cover_positive(project, left, right, derivative=0):
    """Certify positive projections on closed rational subintervals."""
    domain = f"[{left}, {right}]"
    stack = [(left, right, 0)]
    cells = 0
    margin = None
    while stack:
        left, right, depth = stack.pop()
        midpoint = (left + right) / 2
        cell = rational(left).union(rational(right))
        if derivative:
            enclosure = project(cell, derivative)
        else:
            offsets = rational(left - midpoint).union(rational(right - midpoint))
            values = project(rational(midpoint), 0)
            slopes = project(cell, 1)
            enclosure = tuple(value + offsets * slope for value, slope in
                              zip(values, slopes, strict=True))
        if all(bound > 0 for bound in enclosure):
            lower = min(bound.lower() for bound in enclosure)
            margin = lower if margin is None else min(margin, lower)
            cells += 1
        else:
            assert depth < 16, (left, right, derivative, enclosure)
            stack.extend(((midpoint, right, depth + 1), (left, midpoint, depth + 1)))
    # Round the certified minimum down to a readable rational lower bound.
    scale = 10**9
    units = int((margin * scale).floor().unique_fmpz()) - 1
    assert units > 0 and margin > rational(Fraction(units, scale))
    print(f"{domain} cells={cells} margin>{units // scale}.{units % scale:09d}")


def certify_factors(factors):
    def endpoint_project(t, derivative):
        return factors.project(t, derivative)[1:]

    # g_m is even and period one. For m!=0, g_m(0)=g_m'(0)=0.
    assert factors.project(arb(0), 0)[0] > 0
    print("g_0 near 0, then g_1'', g_2'', g_4'' near 0:")
    cover_positive(lambda t, d: factors.project(t, d)[:1], Fraction(0), ENDPOINT_WIDTH)
    cover_positive(endpoint_project, Fraction(0), ENDPOINT_WIDTH, derivative=2)
    print("all projected factors on [1/32,1/2]:")
    cover_positive(factors.project, ENDPOINT_WIDTH, HALF)

    zero = factors.evaluate(arb(0), 0)
    zero_second = factors.evaluate(arb(0), 2)
    half = factors.evaluate(rational(HALF), 0)
    half_second = factors.evaluate(rational(HALF), 2)
    print("leading g_m at 0:", *(z.str(14) for z in (zero[0], *(v / 2 for v in zero_second[1:]))))
    print("g_m(1/2):", *(z.str(14) for z in half))
    coefficient = zero[0] / half[0]
    for value, scale in zip(zero_second[1:], half[1:], strict=True):
        coefficient *= value / (2 * scale)
    curvature = sum(value / scale for value, scale in zip(half_second, half, strict=True)) / 2
    assert arb("1356.2280136121") < coefficient.real < arb("1356.2280136123")
    assert arb("-24.75723578451") < curvature.real < arb("-24.75723578450")
    print("D normalized at 1/2, t^6 coefficient at 0 and 1:", coefficient.str(14))
    print("D normalized at 1/2, quadratic coefficient at 1/2:", curvature.str(14))


def certify_translates(omega, tail):
    for k in range(3):
        line = ThetaLine(
            omega, 1, (rational(HALF), rational(HALF)), (rational(HALF), 0),
            (rational(Fraction(-4 * k, 5)), rational(Fraction(-3 * k, 5))),
            (rational(Fraction(-k, 5)), rational(Fraction(-k, 5))), (1, 0), (0, 0),
            tail,
        )
        def project(t, derivative):
            value = line.evaluate(t, derivative)
            return (-value.imag if k == 1 else -value.real,)

        print(f"theta translate k={k}:")
        if k < 2:
            cover_positive(project, Fraction(0), ENDPOINT_WIDTH, derivative=1)
        if k == 0:
            cover_positive(project, ENDPOINT_WIDTH, HALF)
        elif k == 1:
            cover_positive(project, ENDPOINT_WIDTH, 1 - ENDPOINT_WIDTH)
            cover_positive(lambda t, d: (-project(t, d)[0],),
                           1 - ENDPOINT_WIDTH, Fraction(1), derivative=1)
        else:
            cover_positive(project, Fraction(0), Fraction(1))
        print("  leading at 0 and 1:", *(line.evaluate(arb(t), int(k < 2)).str(14)
                                         for t in (0, 1)))
        print("  value at 1/2:", line.evaluate(rational(HALF), 0).str(14))


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.threads, ctx.prec = 1, 192
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    witness = run_path(str(HERE / (WITNESS + ".py")))
    for name, expected in witness["SOURCE_HASHES"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    serre = run_path(str(HERE / witness["SERRE"]))
    x, y, steps, fixed_numerator = witness["marked_geometry"](serre)
    # Reflect the step indices about the first step.
    reflection = fmpz_mat(list(zip(steps[0], steps[4], steps[3], steps[2], strict=True)))
    metric = fmpz_mat([[5 * (i == j) - 1 for j in range(4)] for i in range(4)])
    form = witness["form_matrix"](witness["F"])
    assert reflection.det() == 1
    assert reflection.transpose() * metric * reflection == metric
    assert reflection.transpose() * form * reflection == -form
    print("step reflection preserves G and reverses f")
    omega = [[acb(x[i, j], y[i, j]) for j in range(2)] for i in range(2)]
    assert all(abs(entry) < 2 for row in omega for entry in row)
    assert fixed_numerator == (4, 3, 2, 1)
    tail = tail_bound()
    print("uniform tail for derivatives 0, 1, 2:", tail.str(9))
    lines = [
        ThetaLine(omega, 2, (0, 0), (0, 0), (0, 0), (0, 0),
                  (u1, u2), (u3 - u4, u4), tail)
        for u1, u2, u3, u4 in steps
    ]
    certify_factors(CyclicFactors(lines))
    certify_translates(omega, tail)


if __name__ == "__main__":
    main()
