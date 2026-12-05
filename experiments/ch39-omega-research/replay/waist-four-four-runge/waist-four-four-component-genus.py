"""Reconstruct the four selected 4+4 components and certify genus bounds."""

from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq_mpoly_ctx, fmpq_poly, nmod_mpoly_ctx, nmod_poly

HERE = Path(__file__).resolve().parent
ctx.prec = 180
model = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
real = run_path(str(HERE / "waist-four-four-real.py"))


def exclude_secondary_rational_projections(factors, active, axis):
    """No auxiliary factor admits a finite rational root in (first angle, transport)."""
    for factor, _ in factors:
        if factor == active:
            continue
        terms = factor.to_dict()
        assert all(powers[1 - axis] == 0 for powers in terms)
        assert factor.degrees()[axis] <= 2 and factor.degrees()[2] <= 2
        if factor.degrees()[axis] == 0:
            assert not fmpq_poly([terms.get((0, 0, degree), 0)
                                  for degree in range(3)]).roots()
            continue
        if factor.degrees()[2] == 0:
            exponents = [(degree, 0, 0) if axis == 0 else (0, degree, 0) for degree in range(3)]
            assert not fmpq_poly([terms.get(powers, 0) for powers in exponents]).roots()
            continue
        assert factor.degrees()[2] == factor.degrees()[axis] == 2
        by_first_angle = [[0] * 3 for _ in range(3)]
        for powers, coefficient in terms.items():
            by_first_angle[powers[axis]][powers[2]] = coefficient
        constant, linear, leading = map(fmpq_poly, by_first_angle)
        assert not leading.roots()
        scale, pieces = (linear**2 - 4*leading*constant).factor()
        (quadratic, multiplicity), = pieces
        assert scale < 0 and multiplicity == 2 and quadratic.degree() == 2
        assert not quadratic.roots()


def integer_primitive(polynomial):
    terms = polynomial.to_dict()
    denominator = lcm(*(int(coefficient.denominator) for coefficient in terms.values()))
    integers = {powers: int(coefficient * denominator) for powers, coefficient in terms.items()}
    common = gcd(*integers.values())
    return {powers: coefficient // common for powers, coefficient in integers.items()}


def factor_checked(polynomial, ring):
    unit, factors = polynomial.factor()
    reconstructed = ring.constant(unit)
    for factor, multiplicity in factors:
        reconstructed *= factor**multiplicity
    assert reconstructed == polynomial
    return factors

def univariate_in_transport(terms, prime):
    coefficients = [0] * (max(terms) + 1)
    for exponent, coefficient in terms.items():
        coefficients[exponent] = int(coefficient)
    return nmod_poly(coefficients, prime)


def simple_branch_count(reduced, prime, expected_degrees):
    degree = reduced.degrees()[0]
    assert degree == 48 and prime > degree
    resultant = reduced.resultant(reduced.derivative(0), "t")
    assert resultant.degrees() == (0, expected_degrees[0])
    determinant = univariate_in_transport(
        {exponent: coefficient for (power, exponent), coefficient in resultant.to_dict().items()
         if power == 0}, prime)
    leading = univariate_in_transport(
        {exponent: coefficient for (power, exponent), coefficient in reduced.to_dict().items()
         if power == degree}, prime)
    unit, factors = determinant.factor_squarefree()
    reconstructed = nmod_poly([unit], prime)
    for factor, exponent in factors:
        reconstructed *= factor**exponent
    assert reconstructed == determinant
    (simple,) = (factor for factor, exponent in factors if exponent == 1)
    assert simple.gcd(simple.derivative()).degree() == 0
    assert all(simple.gcd(factor).degree() == 0 for factor, exponent in factors if exponent != 1)
    valid = simple // simple.gcd(leading)
    assert leading.degree() == 52 and (simple.degree(), valid.degree()) == expected_degrees[1:]
    return valid.degree()


def certify(order, mounting, centers, signs, smooth_point, expected_degrees):
    first_last, first_middle, second_first, second_middle, second_last = signs
    reverse_signs = tuple(second_first * sign for sign in
                          (second_last, second_middle, 1, first_middle, first_last))
    enclosure = run_path(str(HERE / "waist-four-three-real.py"))
    real["certify"](order, mounting, centers, (model["exact"], enclosure))

    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, lines = model["geometry"](order, mounting, model["exact"])
    arms = [model["arm"](start, end, line, control, tau)
            for line, control in zip(lines, (t, s), strict=True)]
    left, right = arms
    forbidden = left[0], right[0], left[6], right[6], 1 + tau*tau
    reset = model["remove"](model["direct"]["reset_equation"](*arms), forbidden)
    phase = model["remove"](model["direct"]["phase_equation"](*arms, signs), forbidden)
    assert reset.degrees() == (8, 8, 8)
    values = [(arb(center, "1.0001e-8") / 2).tan() for center in centers] + [arb(0, "5.0005e-12")]

    def evaluate(polynomial):
        powers = []
        for value, degree in zip(values, polynomial.degrees(), strict=True):
            row = [arb(1)]
            for _ in range(degree):
                row.append(row[-1] * value)
            powers.append(row)
        return sum(arb(str(coefficient)) * powers[0][i] * powers[1][j] * powers[2][k]
                   for (i, j, k), coefficient in polynomial.to_dict().items())

    (selected_phase,) = (factor for factor, _ in factor_checked(phase, ring)
                         if evaluate(factor).contains(0))
    assert selected_phase.degrees() == (4, 4, 6)
    assert reset.gcd(selected_phase).degrees() == (0, 0, 0)
    print("Selected actual branch phase factor:", selected_phase.degrees(), flush=True)

    def check_square_witness(first, second, choice):
        first_last, first_middle, second_first, second_middle, second_last = choice
        phase_data = model["direct"]["phase_data"]
        ar, ai, ell_first, den_first = phase_data(first, (1, first_middle, first_last))
        br, bi, ell_second, den_second = phase_data(second, (second_first, second_middle, second_last))
        real_part = den_second * (ar*br + ai*bi)
        imaginary = den_second * (ai*br - ar*bi)
        denominator = den_first * (br*br + bi*bi)
        square_top = second[0] * real_part * ell_first - first[0] * denominator * ell_second
        square_bottom = second[0] * imaginary
        assert not (square_top**2 - square_bottom**2 * first[6]) % selected_phase
        assert square_bottom % selected_phase
        assert not evaluate(square_bottom).contains(0)

    check_square_witness(left, right, signs)
    check_square_witness(right, left, reverse_signs)
    print("Both normalization squares have rational square roots on the component.", flush=True)

    forward_factors = factor_checked(reset.resultant(selected_phase, "s"), ring)
    ((projection, multiplicity),) = ((factor, count) for factor, count in forward_factors
                                    if evaluate(factor).contains(0))
    assert projection.degrees() == (48, 0, 52) and multiplicity == 1
    reverse_factors = factor_checked(reset.resultant(selected_phase, "t"), ring)
    ((reverse_projection, reverse_multiplicity),) = ((factor, count) for factor, count in reverse_factors
                                                     if evaluate(factor).contains(0))
    assert reverse_projection.degrees() == (0, 48, 52) and reverse_multiplicity == 1
    exclude_secondary_rational_projections(forward_factors, projection, 0)
    exclude_secondary_rational_projections(reverse_factors, reverse_projection, 1)
    print("Both projections exclude all finite rational points on their auxiliary factors.", flush=True)

    prime = 59
    modring = nmod_mpoly_ctx.get(("t", "tau"), prime, "lex")
    reduced = modring.from_dict({(i, k): value % prime
                                 for (i, j, k), value in integer_primitive(projection).items()})
    assert reduced.degrees() == (48, 52)
    unit, factors = reduced.factor()
    ((factor, multiplicity),) = factors
    assert multiplicity == 1 and unit*factor == reduced
    x, y, dx, dy = smooth_point
    assert reduced(x, y) == 0
    assert (reduced.derivative(0)(x, y), reduced.derivative(1)(x, y)) == (dx, dy)
    assert dx or dy
    print(f"Absolute irreducibility modulo {prime} with smooth point {smooth_point}.", flush=True)

    branches = simple_branch_count(reduced, prime, expected_degrees)
    genus_lower_bound = (branches - 2*48 + 3) // 2
    assert genus_lower_bound == 299
    print(f"{order}, {mounting:+d}: {branches} certified simple branch values, genus at least 299.",
          flush=True)
    return projection


CASES = (
    (Q(3, 14), -1, ("-0.7588849566050414", "-1.033976635361065"),
     (-1, 1, 1, 1, 1), (1, 40, 3, 21), (4940, 740, 692)),
    (Q(3, 14), 1, ("-1.219877967189888", "0.7148465614620995"),
     (-1, 1, -1, 1, 1), (1, 4, 52, 47), (4940, 743, 692)),
    (Q(1, 3), -1, ("-1.108785170170453", "-1.3015415125845131"),
     (-1, 1, 1, 1, 1), (0, 32, 0, 20), (4940, 739, 691)),
    (Q(1, 3), 1, ("-1.1087851701704445", "1.3015415125845051"),
     (-1, 1, -1, 1, 1), (1, 21, 51, 36), (4936, 743, 691)),
)


if __name__ == "__main__":
    for case in CASES:
        certify(*case)
