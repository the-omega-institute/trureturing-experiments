"""Check the three ramified 59-adic transport fibres of the degree-48 component."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import (
    fmpq_mpoly_ctx,
    fmpz_mod_poly_ctx,
    fq_default_ctx,
    fq_default_poly_ctx,
    nmod_mat,
    nmod_mpoly_ctx,
    nmod_poly,
)


PRIME = 59
HERE = Path(__file__).resolve().parent
CASES = (
    ((0, 24, 32), 0, (57, 30, 6), 106999, 28, 56),
    ((10, 24, 35), 0, (14, 57, 57), 68652, 41, 14),
    ((13, 45, 58), 1, (28, 17, 27), 91272, 35, 22),
)
CRITICAL_LIFTS = (
    (23, (1979967752907, 97707480760071, 110198839642932)),
    (1, (21810977601976, 124347283666452, 119239044631942)),
    (36, (121210331959500, 141065316576237, 58463881233808)),
)
NORMALIZATION_RESIDUES = ((1, 46, 3, 1, 22), (42, 46, 7, 19, 46), (52, 20, 3, 51, 2))


def reductions(models, modulus):
    ring = nmod_mpoly_ctx.get(("t", "s", "tau"), modulus, "lex")
    return [ring.from_dict({powers: value % modulus for powers, value in model.items()})
            for model in models]


def check_normalization_units():
    source = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, directions = source["geometry"](Fraction(1, 3), -1, source["exact"])
    left, right = (source["arm"](start, end, direction, angle, tau)
                   for direction, angle in zip(directions, (t, s), strict=True))
    factors = left[0], right[0], left[6], right[6], 1+tau*tau
    for case, expected in zip(CASES, NORMALIZATION_RESIDUES, strict=True):
        point = case[0]
        values = [factor(*point) for factor in factors]
        residues = tuple(int(value.numerator)*pow(int(value.denominator), -1, PRIME) % PRIME
                         for value in values)
        assert residues == expected and all(residues)
    print("All five factors removed by saturation are units on the three discs.")
    return left[6].to_dict(), right[6].to_dict()


def check_fibre(point, free, expected_quadratic, expected_center,
                minor, modular, equations):
    jacobian = [[int(polynomial.derivative(axis)(*point)) for axis in range(3)]
                for polynomial in modular]
    other = 1 - free
    f_row, h_row = jacobian
    determinant = (f_row[other] * h_row[2] - h_row[other] * f_row[2]) % PRIME
    assert determinant == minor and determinant
    inverse = pow(determinant, -1, PRIME)

    def digits(rhs, free_digit):
        f_rhs, h_rhs = [value - row[free] * free_digit
                        for value, row in zip(rhs, jacobian)]
        delta = [free_digit] * 3
        delta[other] = (f_rhs * h_row[2] - h_rhs * f_row[2]) * inverse % PRIME
        delta[2] = (h_rhs * f_row[other] - f_rhs * h_row[other]) * inverse % PRIME
        return delta

    assert digits((0, 0), 1)[2] == 0

    def lift(base, free_digit, level):
        place = PRIME**(level - 1)
        row = equations[level]
        residuals = [divmod(int(equation(*base)), place) for equation in row]
        assert all(not remainder for _, remainder in residuals)
        delta = digits([-quotient for quotient, _ in residuals], free_digit)
        lifted = tuple(value + place * digit for value, digit in zip(base, delta))
        assert all(equation(*lifted) == 0 for equation in row)
        return lifted

    first_lifts = [lift(point, digit, 2) for digit in range(PRIME)]
    assert {item[2] for item in first_lifts} == {expected_center % (PRIME**2)}
    # The next free digit makes no difference to tau at this precision.
    second_lifts = [lift(base, 0, 3) for base in first_lifts]
    observed = [lifted[2] // (PRIME**2) for lifted in second_lifts]
    a, b, c = expected_quadratic
    assert a and observed == [(a * d * d + b * d + c) % PRIME for d in range(PRIME)]
    critical_digit = -b * pow(2 * a, -1, PRIME) % PRIME
    assert second_lifts[critical_digit][2] == expected_center
    assert len(set(observed)) == (PRIME + 1) // 2

    print(f"tau={point[2]} mod {PRIME}, unique residue pair {point[:2]}")
    print(f"  quadratic {(a, b, c)}, critical tau={expected_center} mod {PRIME**3}")
    print(f"  exact local image: critical tau + {PRIME**2} * {a} * Z_{PRIME}^2")


def check_critical_lift(point, free, expected_center, expected, models):
    f, h = models
    other = 1 - free
    numerator = h.derivative(other)*f.derivative(free) - f.derivative(other)*h.derivative(free)
    equations = f, h, numerator
    jacobian = nmod_mat([[int(eq.derivative(axis)(*point)) % PRIME for axis in range(3)]
                         for eq in equations], PRIME)
    determinant, target = expected
    assert jacobian.det() == determinant
    inverse = jacobian.inv()
    lifted = point
    for level in range(1, 8):
        place = PRIME**level
        values = [int(eq(*lifted)) for eq in equations]
        assert all(value % place == 0 for value in values)
        rhs = nmod_mat([[-(value//place) % PRIME] for value in values], PRIME)
        correction = inverse*rhs
        lifted = tuple(value + place*int(correction[i, 0]) for i, value in enumerate(lifted))
    assert all(eq(*lifted) == 0 for eq in equations)
    assert lifted == target and lifted[2] % PRIME**3 == expected_center
    print(f"  exact critical equations F=H=J=0 modulo {PRIME**8}: tau={lifted[2]}")


def check_odd_degree_residues(models, cofactor, terms, reduction_rows):
    rows = dict(reduction_rows(terms, PRIME, (48, 52)))

    def specialize(model, control, transport, coefficient, polynomial):
        coefficients = [coefficient(0) for _ in range(max(j for _, j, _ in model)+1)]
        for (i, j, k), value in model.items():
            coefficients[j] += coefficient(value % PRIME)*control**i*pow(transport, k, PRIME)
        return polynomial(coefficients)

    for t, s, transport in ((0, 24, 32), (10, 24, 35)):
        fibre = nmod_poly(rows[transport], PRIME)
        assert fibre.degree() == 48
        odd = [(factor, multiplicity) for factor, multiplicity in fibre.factor()[1]
               if factor.degree() % 2]
        assert odd == [(nmod_poly([-t, 1], PRIME), 2)]
        f, h = (specialize(model, t, transport, int, lambda row: nmod_poly(row, PRIME))
                for model in models)
        assert (f.degree(), h.degree()) == (8, 4)
        assert f.gcd(h) == nmod_poly([-s, 1], PRIME)
    print("Odd-degree residue fields over transport classes 32 and 35 retain just the rational residue pair.")

    fibre = nmod_poly(rows[58], PRIME)
    assert fibre.degree() == 48
    (degree_nine,) = (factor for factor, _ in fibre.factor()[1] if factor.degree() == 9)
    modulus = fmpz_mod_poly_ctx(PRIME)([int(value) for value in degree_nine.coeffs()])
    field = fq_default_ctx(modulus=modulus, var="u")
    ring = fq_default_poly_ctx(field)
    u = field.gen()
    f, h = (specialize(model, u, 58, field, ring) for model in models)
    assert (f.degree(), h.degree()) == (8, 4)
    common = f.gcd(h)
    roots = common.roots()
    assert common.degree() == 2 and len(roots) == 2 and all(power == 1 for _, power in roots)
    f_t, h_t = (
        specialize({(i-1, j, k): i*value for (i, j, k), value in model.items() if i},
                   u, 58, field, ring)
        for model in models
    )
    quotient = specialize(cofactor, u, 58, field, ring)
    for root, _ in roots:
        assert f_t(root)*h.derivative()(root) - h_t(root)*f.derivative()(root)
        assert quotient(root)
    print("Transport class 58 has two unramified lifts over the degree-nine residue field.")


def check_complete_discs(joint, models, cofactor, normalization_squares):
    ring = nmod_mpoly_ctx.get(("t", "s", "tau"), PRIME, "lex")
    charts = {}
    for inverse in (False, True):
        polynomials = []
        for model in (*models, cofactor, *normalization_squares):
            degree = max(k for _, _, k in model)
            polynomials.append(ring.from_dict({
                (i, j, degree-k if inverse else k):
                int(value.numerator)*pow(int(value.denominator), -1, PRIME) % PRIME
                for (i, j, k), value in model.items()
            }))
        f, h, quotient, left_square, right_square = polynomials
        minor = f.derivative(0)*h.derivative(1) - h.derivative(0)*f.derivative(1)
        charts[inverse] = minor, quotient, left_square, right_square

    witnesses = {}
    for transport, pairs in joint.items():
        for t, s in pairs:
            if t is None or s is None:
                continue
            values = tuple(int(poly(t, s, transport or 0)) for poly in charts[transport is None])
            if all(values):
                witnesses[transport] = (t, s, *values)
                break
    assert len(witnesses) == 29 and None in witnesses
    assert {tau for tau, pairs in joint.items() if pairs and tau not in witnesses} == {32, 35, 58}
    assert sum(not pairs for pairs in joint.values()) == 28
    assert Fraction(29, 60) + Fraction(3, 2*60**2) == Fraction(387, 800)
    print(f"Full discs have two-control Hensel witnesses {witnesses}")
    print("Complete projective transport-image measure at 59: 387/800.")


def check_131_cofactor_branch(models, cofactor, point, expected):
    prime = 131
    modulus = prime**8
    f, h, quotient = reductions((*models, cofactor), modulus)
    equations = f, h
    jacobian = nmod_mat([[int(eq.derivative(axis)(*point)) % prime for axis in (0, 1)]
                         for eq in equations], prime)
    determinant, cofactor_value = expected
    assert jacobian.det() == determinant
    inverse = jacobian.inv()
    t, s, transport = point
    for level in range(1, 8):
        place = prime**level
        values = [int(eq(t, s, transport)) for eq in equations]
        assert all(value % place == 0 for value in values)
        rhs = nmod_mat([[-(value//place) % prime] for value in values], prime)
        correction = inverse*rhs
        t += place*int(correction[0, 0])
        s += place*int(correction[1, 0])
    assert all(eq(t, s, transport) == 0 for eq in equations)
    assert int(quotient(t, s, transport)) == cofactor_value
    print(f"Transport {transport} mod 131: minor {determinant}, lifted cofactor {cofactor_value} mod 131^8")


def check_other_transport_images(base, models, cofactor, terms):
    for prime, expected_count, special in ((31, 11, set()), (131, 93, {15, 96})):
        joint = base["joint_fibres"](*models, prime, base["projective_fibres"](terms, prime))
        ring = nmod_mpoly_ctx.get(("t", "s", "tau"), prime, "lex")
        charts = {}
        for inverse in product((False, True), repeat=3):
            forms = []
            for model in (*models, cofactor):
                degrees = tuple(map(max, zip(*model)))
                forms.append(ring.from_dict({
                    tuple(degree-power if flip else power
                          for degree, power, flip in zip(degrees, powers, inverse, strict=True)):value % prime
                    for powers, value in model.items()
                }))
            f, h, quotient = forms
            minor = f.derivative(0)*h.derivative(1) - h.derivative(0)*f.derivative(1)
            charts[inverse] = minor, quotient
        regular = set()
        for transport, pairs in joint.items():
            for t, s in pairs:
                point = (t, s, transport)
                inverse = tuple(value is None for value in point)
                coordinates = tuple(0 if value is None else value for value in point)
                if all(form(*coordinates) for form in charts[inverse]):
                    regular.add(transport)
                    break
        supported = {transport for transport, pairs in joint.items() if pairs}
        assert len(supported) == expected_count and supported - regular == special
        if special:
            for point, expected in (
                ((22, 32, 15), (110, 66606103849323037)),
                ((69, 49, 96), (64, 75907555486696122)),
            ):
                assert point[:2] in joint[point[2]]
                check_131_cofactor_branch(models, cofactor, point, expected)
        print(f"Complete projective transport image at {prime}: {expected_count} full discs.")
    assert Fraction(11, 32)*Fraction(387, 800)*Fraction(93, 132) == Fraction(11997, 102400)


def main():
    normalization_squares = check_normalization_units()
    base = run_path(str(HERE / "waist-four-four-degree48-residues.py"))
    reset, phase, projection = base["reconstruct_models"]()
    primitive = base["primitive_terms"]
    models = [primitive(polynomial) for polynomial in (reset, phase)]
    terms = {(i, k): coefficient for (i, _, k), coefficient in primitive(projection).items()}
    modular = reductions(models, PRIME)
    critical_models = reductions(models, PRIME**8)
    equations = {level: reductions(models, PRIME**level) for level in (2, 3)}
    fibres = base["projective_fibres"](terms, PRIME)
    joint = base["joint_fibres"](*models, PRIME, fibres)

    cofactor, remainder = divmod(reset.resultant(phase, "s"), projection)
    assert not remainder and cofactor.degrees() == (16, 0, 28)
    cofactor_model = primitive(cofactor)
    (other_factors,) = reductions([cofactor_model], PRIME)
    for case, critical in zip(CASES, CRITICAL_LIFTS, strict=True):
        point, free, quadratic, center, cofactor_value, minor = case
        t, s, tau = point
        assert joint[tau] == [(t, s)]
        assert other_factors(*point) == cofactor_value and cofactor_value
        check_fibre(point, free, quadratic, center, minor, modular, equations)
        check_critical_lift(point, free, center, critical, critical_models)
    check_odd_degree_residues(models, cofactor_model, terms, base["reduction_rows"])
    check_complete_discs(joint, models, cofactor_model, normalization_squares)
    check_other_transport_images(base, models, cofactor_model, terms)


if __name__ == "__main__":
    main()
