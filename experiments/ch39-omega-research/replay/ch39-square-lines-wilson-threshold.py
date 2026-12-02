"""Certify the sharp local Wilson threshold at unit degree and spin 0011."""

from collections import defaultdict
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from pathlib import Path

from flint import acb, arb, ctx
from sympy import Matrix, Rational, eye

spec = spec_from_file_location(
    "isolation", Path(__file__).with_name("ch39-square-lines-wilson-isolation.py")
)
isolation = module_from_spec(spec)
spec.loader.exec_module(isolation)

HALF = Rational(1, 2)
TRIANGLE = Matrix([[4, -1], [-1, 4]]) / 5
SQUARE = Matrix([[4, -2], [-2, 6]]) / 5
REFLECTION = Matrix([[1, -1], [0, -1]])
EXCHANGE = Matrix([[0, 1], [1, 0]])
RADIUS = 9
TIME_START = Rational(1, 32)
TIME_SPLIT = 4
TIME_END = 512
GRID = 10**10
ENTRIES = [(0, 0), (0, 1), (1, 1)]
require = isolation.require


def ball(value):
    rational = Fraction(value)
    return arb(rational.numerator) / rational.denominator


def quadratic(gram, vector):
    return (vector.T * gram * vector)[0]


def tail_bounds():
    # For t <= 4 use coth(beta*t) <= 8/t and split exp(-L/t) in half.
    # Integrating the second half against t^-5 gives 6*(2/L)^4.
    # With L >= 9*r^2/2 the shell prefactor is < 28/r^5.
    small_time = 28 * (-arb(72)).exp() / (1 - (-arb(72)).exp())
    short_lattice = 28 * (-arb(225) / 4).exp() / (1 - (-arb(45) / 4).exp())
    # For t >= 4 the absolute direct shell integral is <= 16*r*exp(-r^2).
    long_lattice = 160 * (-arb(100)).exp() / (1 - (-arb(20)).exp())**2
    return small_time + short_lattice + long_lattice


def integrate(terms, beta, left, right, power, scale, poisson=False):
    integral = acb(0)
    for quadratic_form, coefficient in sorted(terms.items()):
        if not coefficient:
            continue
        rate = ball(quadratic_form) * scale

        def integrand(time, _analytic):
            damping = (-rate / time).exp() if poisson else (-rate * time).exp()
            magnetic_decay = (-2 * beta * time).exp()
            return damping * (1 + magnetic_decay) / ((1 - magnetic_decay) * time**power)

        result = acb.integral(integrand, left, right, abs_tol=2**-90, rel_tol=2**-90)
        require(result.is_finite() and result.imag.contains(0), "Arb integral")
        integral += ball(coefficient) * result
    return integral.real


def heat_hessian(gram, beta, twists):
    """Poisson heat trace for small time, direct heat trace for large time."""
    inverse = gram.inv()
    require((gram - eye(2) / 2).is_positive_definite, "short metric bound")
    require((inverse - eye(2) / 2).is_positive_definite, "long metric bound")
    require((2 * eye(2) - inverse).is_positive_definite, "inverse norm bound")
    require(gram.det() < 1 and beta > ball(Rational(1, 4)), "tail constants")
    pi = arb.pi()
    require(pi > 3 and pi < ball(Rational(7, 2)), "pi bounds")
    require(all(angle in (0, HALF) for angle in twists), "two-torsion twists")
    vectors = [Matrix(pair) for pair in product(range(-RADIUS, RADIUS + 1), repeat=2)]
    direct = [(v + Matrix(twists), quadratic(inverse, v + Matrix(twists)))
              for v in vectors]
    require(all(rate > 0 for _, rate in direct), "nonzero spectral gap")
    outputs = []
    for i, j in ENTRIES:
        short = defaultdict(int)
        first_terms = defaultdict(int)
        second_terms = defaultdict(int)
        late = arb(0)
        for v in vectors:
            if not v.is_zero_matrix:
                parity = int(2 * (v.T * Matrix(twists))[0]) % 2
                short[quadratic(gram, v)] += (-1)**parity * v[i] * v[j]
        for shifted, rate in direct:
            momentum = inverse * shifted
            first = 4 * momentum[i] * momentum[j]
            second = -2 * inverse[i, j]
            first_terms[rate] += first
            second_terms[rate] += second
        for rate, first in first_terms.items():
            second = second_terms[rate]
            late += (ball(abs(first)) / TIME_END + ball(abs(second)) / TIME_END**2
                     ) * (-ball(rate) * TIME_END).exp() / ball(rate)
        short_integral = integrate(
            short, beta, ball(TIME_START), TIME_SPLIT, 4, pi**2, poisson=True
        )
        long_integral = integrate(first_terms, beta, TIME_SPLIT, TIME_END, 1, 1)
        long_integral += integrate(second_terms, beta, TIME_SPLIT, TIME_END, 2, 1)
        center = -pi * ball(gram.det()).sqrt() * short_integral / 2 + long_integral / (8 * pi**2)
        error = tail_bounds() + late / (4 * pi**2)
        require(error < ball(Rational(1, 10**20)), "heat tail < 1e-20")
        outputs.append(center + arb(0, error.upper()))
    return outputs


def exact_midpoint(value):
    midpoint = value.mid().fmpq()
    return Rational(int(midpoint.numer()), int(midpoint.denom()))


def rational_enclosure(value):
    candidate = int(exact_midpoint(value) * GRID)
    lower = Rational(candidate - 2, GRID)
    upper = Rational(candidate + 2, GRID)
    require(ball(lower) < value < ball(upper), "outward rational enclosure")
    return lower, upper


def print_interval(label, value):
    lower, upper = rational_enclosure(value)
    print(label, "in", int(lower * GRID), int(upper * GRID), f"(units 1/{GRID})")


def schur(entries):
    first, mixed, last = entries
    require(last > 0, "positive last-angle curvature")
    return first - mixed**2 / last


def reflect(entries):
    first, mixed, last = entries
    return [first - 2 * mixed + last, last - mixed, last]


def plus_pivot(matrix):
    """Exact symmetric elimination, retaining the first nonpositive pivot."""
    work = matrix.copy()
    for k in range(work.rows):
        pivot = work[k, k]
        if pivot <= 0:
            return k, pivot
        for i in range(k + 1, work.rows):
            for j in range(i, work.cols):
                work[i, j] -= work[i, k] * work[k, j] / pivot
                work[j, i] = work[i, j]
    return work.rows, min(work[k, k] for k in range(work.rows))


def descent(matrix):
    k, pivot = plus_pivot(matrix)
    require(k < matrix.rows and pivot < 0, "negative 23-copy upper pivot")
    vector = Matrix.zeros(matrix.rows, 1)
    vector[k] = 1
    if k:
        vector[:k, 0] = matrix[:k, :k].inv() * -matrix[:k, k]
    # Round to a short rational witness, then check its energy independently.
    return vector.applyfunc(lambda x: Rational(round(10_000 * x), 10_000))


def finite_certificate(triangle, square_zero, square_half):
    diagonal, mixed, _ = triangle
    even = diagonal + mixed
    odd = diagonal - mixed
    even_min, even_max = rational_enclosure(even)
    odd_min, odd_max = rational_enclosure(odd)
    require(even_min > 0 and odd_min > 0, "triangle Hessian positive")
    gamma_zero = schur(square_zero)
    gamma_half = schur(square_half)
    lo_gamma = [rational_enclosure(g)[0] for g in [gamma_zero, gamma_half]]
    hi_gamma = [rational_enclosure(g)[1] for g in [gamma_zero, gamma_half]]
    square_reflected = reflect(square_half)
    require(square_reflected[2] > 0, "reflected last-angle curvature")
    square_enclosures = [
        [rational_enclosure(value) for value in entries]
        for entries in (square_zero, square_half, square_reflected)
    ]

    steps = isolation.STEPS
    roots = steps[:4] + [Matrix.zeros(4, 1)]
    triples = list(combinations(range(5), 3))
    rows = [
        isolation.reading(isolation.triangle(triple, roots), steps[p])
        for triple in triples for p in range(5) if p not in triple
    ]
    triangle_rows = Matrix(rows)
    require(triangle_rows.rank() == 15, "triangle rank 15")
    columns = list(triangle_rows.rref()[1])
    section = eye(24)[:, columns]
    reduced = triangle_rows * section
    sums = reduced[::2, :] + reduced[1::2, :]
    differences = reduced[::2, :] - reduced[1::2, :]
    low = (even_min * sums.T * sums + odd_min * differences.T * differences) / 2
    high = (even_max * sums.T * sums + odd_max * differences.T * differences) / 2
    require(plus_pivot(low)[0] == 15, "triangle Gram positive on the section")
    kernel = Matrix.hstack(*triangle_rows.nullspace())
    spin = [0, 0, 1, 1, 0]
    require(sum(spin[:4]) % 2 == spin[4] and sum(spin) == 2, "spin 0011")
    schedules = list(isolation.schedules())
    require(len(schedules) == 6, "six covering schedules")
    for slots, rounds in schedules:
        first = []
        second = []
        for p, (i, j, k, l) in enumerate(rounds):
            form = isolation.wedge(roots[i] - roots[j], roots[k] - roots[l])
            first.append(isolation.reading(form, steps[p]))
            second.append(isolation.reading(form, steps[i] + steps[j]))
        first = Matrix(first)
        second = Matrix(second)
        require(triangle_rows.col_join(first).rank() == 15, "first angles factor through T")
        require((second * kernel).rank() == 5, "five independent second angles")
        x = first * section
        lower = 24 * low + x.T * Matrix.diag(*(lo_gamma[s] for s in spin)) * x
        upper = 23 * high + x.T * Matrix.diag(*(hi_gamma[s] for s in spin)) * x
        count, pivot = plus_pivot(lower)
        require(count == 15 and pivot > Rational(1, 10_000), "positive 24-copy lower pivots")
        direction = descent(upper)
        require((direction.T * upper * direction)[0] < 0, "rounded Schur descent")
        first_values = list(x * direction)
        print("schedule", "".join(map(str, slots)), "24 minimum pivot > 1/10000")
        for bits in product(range(2), repeat=2):
            kinds = [0, 0, 1 + bits[0], 1 + bits[1], 0]
            last_values = []
            energy = 23 * (direction.T * high * direction)[0]
            for x_value, kind in zip(first_values, kinds):
                _, h12, h22 = (square_zero, square_half, square_reflected)[kind]
                ratio = -h12 / h22 * ball(x_value)
                y_value = Rational(round(exact_midpoint(ratio) * 10_000), 10_000)
                last_values.append(y_value)
                for factor, (lo, hi) in zip(
                    (x_value**2, 2 * x_value * y_value, y_value**2), square_enclosures[kind]
                ):
                    energy += max(factor * lo, factor * hi)
            require(energy < Rational(-1, 1_000_000), "23-copy rational descent")
            print("  template", "".join(map(str, bits)), "energy < -1/1000000",
                  "witness numerators at 1/10000",
                  [int(10_000 * a) for a in [*direction, *last_values]])
    print("section columns (zero-based)", columns)
    print("certificate passed: sharp threshold 24; eight lifts per schedule")


def main():
    ctx.prec = 128
    require(REFLECTION.T * SQUARE * REFLECTION == SQUARE, "square reflection")
    require(EXCHANGE.T * TRIANGLE * EXCHANGE == TRIANGLE, "triangle exchange")
    draws = list(isolation.schedules())
    roots = isolation.STEPS[:4] + [Matrix.zeros(4, 1)]
    isolation.lattice_certificate(draws, roots)
    triangle = heat_hessian(TRIANGLE, arb(3).sqrt() / (2 * arb.pi()), (HALF, HALF))
    require(triangle[0].overlaps(triangle[2]), "triangle diagonal exchange cross-check")
    square_zero = heat_hessian(SQUARE, 1 / arb.pi(), (0, HALF))
    square_half = heat_hessian(SQUARE, 1 / arb.pi(), (HALF, 0))
    for label, values in [
        ("triangle", triangle), ("square (0,1/2)", square_zero),
        ("square (1/2,0)", square_half), ("square (1/2,1/2)", reflect(square_half)),
    ]:
        for (i, j), value in zip(ENTRIES, values):
            print_interval(f"{label} H{i+1}{j+1}", value)
    print_interval("triangle even eigenvalue", triangle[0] + triangle[1])
    print_interval("triangle odd eigenvalue", triangle[0] - triangle[1])
    print_interval("square (0,1/2) Schur", schur(square_zero))
    print_interval("square first angle 1/2 Schur", schur(square_half))
    finite_certificate(triangle, square_zero, square_half)


if __name__ == "__main__":
    main()
