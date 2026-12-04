"""Check projective transport residues and rational boundary on the degree-48 component."""

from fractions import Fraction
from hashlib import sha256
import json
from itertools import product
from math import comb, gcd, isqrt, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz_poly, nmod_mpoly_ctx, nmod_poly


HERE = Path(__file__).resolve().parent
DIGESTS = {
    "F": "8e81b44474e6343a3d9a31552a8498b30473f81fc28dcb39b41a816481fe9f46",
    "H": "a1c8a1ad4a78bcdd08c56bf9b0f6873d1ba383c266565084b4ee889530cca205",
    "R": "68314986e74e852917a94384f69af7c03e37d71cc2e2d2b9b2ff58f7424747ed",
}
BIDEGREE = (48, 52)


def coefficient_digest(polynomial):
    terms = [[list(map(int, powers)), str(value)]
             for powers, value in sorted(polynomial.to_dict().items())]
    serialized = json.dumps(terms, separators=(",", ":")) + "\n"
    return sha256(serialized.encode()).hexdigest()


def reconstruct_models():
    # This is the upstream germ certified in the component genus replay.
    arm_model = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, directions = arm_model["geometry"](Fraction(1, 3), -1, arm_model["exact"])
    arms = [arm_model["arm"](start, end, direction, control, tau)
            for direction, control in zip(directions, (t, s), strict=True)]
    left, right = arms
    forbidden = (left[0], right[0], left[6], right[6], 1 + tau * tau)
    direct = arm_model["direct"]
    reset = arm_model["remove"](direct["reset_equation"](*arms), forbidden)
    phase = arm_model["remove"](direct["phase_equation"](*arms, (-1, 1, 1, 1, 1)), forbidden)
    _, phase_factors = phase.factor()
    (selected,) = tuple(factor for factor, exponent in phase_factors
                        if exponent == 1 and coefficient_digest(factor) == DIGESTS["H"])
    _, projected_factors = reset.resultant(selected, "s").factor()
    (projected,) = tuple(factor for factor, exponent in projected_factors
                         if exponent == 1 and factor.degrees() == (48, 0, 52))
    assert coefficient_digest(reset) == DIGESTS["F"]
    assert coefficient_digest(projected) == DIGESTS["R"]
    return reset, selected, projected


def primitive_terms(polynomial):
    rational = {tuple(map(int, powers)): Fraction(str(value))
                for powers, value in polynomial.to_dict().items()}
    scale = lcm(*(value.denominator for value in rational.values()))
    integral = {powers: int(scale * value) for powers, value in rational.items()}
    content = gcd(*integral.values())
    return {powers: value // content for powers, value in integral.items()}


def reduction_rows(terms, prime, degrees):
    """Return each fibre's dehomogenized coefficients and fixed degree."""
    t_degree, tau_degree = degrees
    coefficients = [
        nmod_poly([terms.get((i, j), 0) % prime for j in range(tau_degree + 1)], prime)
        for i in range(t_degree + 1)
    ]
    # The representatives are (a:1) for finite a and (1:0) at infinity.
    for tau in (*range(prime), None):
        if tau is None:
            row = [coefficient[tau_degree] for coefficient in coefficients]
        else:
            row = [coefficient(tau) for coefficient in coefficients]
        yield tau, row


def projective_fibres(terms, prime, degrees=BIDEGREE):
    """Surviving first controls in each fibre of P¹ × P¹ over F_p."""
    fibres = {}
    for tau, row in reduction_rows(terms, prime, degrees):
        polynomial = nmod_poly(row, prime)
        roots = [t for t in range(prime) if polynomial(t) == 0]
        if row[-1] == 0:
            roots.append(None)
        fibres[tau] = roots
    return fibres


def display(points):
    return ", ".join("∞" if point is None else str(point) for point in points)


def joint_fibres(reset, phase, prime, fibres):
    """Filter the first projection by both multihomogenized equations."""
    ring = nmod_mpoly_ctx.get(("t", "s", "tau"), prime, "lex")
    charts = {}
    for infinite in product((False, True), repeat=3):
        chart = []
        for terms in (reset, phase):
            degrees = tuple(map(max, zip(*terms)))
            chart.append(ring.from_dict({
                tuple(degree - power if at_infinity else power
                      for power, degree, at_infinity in zip(powers, degrees, infinite)):
                coefficient % prime for powers, coefficient in terms.items()
            }))
        charts[infinite] = chart
    joint = {}
    for tau, first_roots in fibres.items():
        pairs = []
        for t in first_roots:
            for s in (*range(prime), None):
                point = (t, s, tau)
                equations = charts[tuple(value is None for value in point)]
                coordinates = [0 if value is None else value for value in point]
                if all(equation(*coordinates) == 0 for equation in equations):
                    pairs.append((t, s))
        joint[tau] = pairs
    return joint


def rational_boundary(terms):
    """Certify all rational points in the two infinity divisors."""
    t_degree, tau_degree = BIDEGREE
    at_t_infinity = fmpq_poly([terms.get((t_degree, j), 0) for j in range(tau_degree + 1)])
    at_tau_infinity = fmpq_poly([terms.get((i, tau_degree), 0) for i in range(t_degree + 1)])
    assert at_t_infinity.degree() == tau_degree and at_tau_infinity.degree() == t_degree
    assert not at_tau_infinity.roots()
    print("No rational point with tau=∞")
    roots = dict(at_t_infinity.roots())
    assert roots == {fmpq(315, 121): 2, fmpq(97, 218): 2}

    at_transport_pole = [terms.get((i, tau_degree), 0) for i in range(t_degree + 1)]
    transport_pole_free = (3, 31, 53, 101, 149, 167, 179, 181, 211, 251, 263, 271, 307)
    for prime in transport_pole_free:
        reduction = nmod_poly([value % prime for value in at_transport_pole], prime)
        assert reduction.degree() == 48 and not reduction.roots()
    print("No transport denominator divisible by any of", transport_pole_free)

    first_pole_coefficients = [terms.get((t_degree, j), 0) for j in range(tau_degree + 1)]
    pole_form = fmpz_poly(first_pole_coefficients)
    pole_content, pole_factors = pole_form.factor()
    assert sorted((factor.degree(), power) for factor, power in pole_factors) == [(1, 2), (1, 2), (48, 1)]
    (other_boundary,) = (factor for factor, _ in pole_factors if factor.degree() == 48)
    split_only = {149: 26, 251: 181, 263: 233}
    for prime, expected in split_only.items():
        other = nmod_poly([int(value) % prime for value in other_boundary.coeffs()], prime)
        whole = nmod_poly([value % prime for value in first_pole_coefficients], prime)
        assert int(pole_content) % prime and other.degree() == 48 and not other.roots()
        assert sorted((int(value), power) for value, power in whole.roots()) == sorted(
            [(expected, 2), (97*pow(218, -1, prime) % prime, 2)]
        )
        assert expected == 315*pow(121, -1, prime) % prime
    print("First-control poles force the split transport residue at", split_only)
    witness_prime = 149
    for coefficients, degrees in (
        (other_boundary.coeffs(), (3, 45)),
        (at_transport_pole, (6, 14, 28)),
    ):
        reduction = nmod_poly([int(value) % witness_prime for value in coefficients], witness_prime)
        assert reduction.degree() == 48 and reduction.gcd(reduction.derivative()).degree() == 0
        _, factors = reduction.factor()
        assert tuple(sorted(factor.degree() for factor, _ in factors)) == degrees
    assert 2*3*45*6*14*28 == 635040

    expected_slopes = {
        fmpq(315, 121): {fmpq(-5585091539378, 836071957479): 1,
                         fmpq(-4380766618, 4488625559): 1},
        fmpq(97, 218): {},
    }
    rootless_prime = {fmpq(315, 121): 53, fmpq(97, 218): 37}
    for tau in sorted(roots):
        # Use x = 1/t and y = tau - tau0. Extract homogeneous terms
        # through degree two at the boundary point (x,y)=(0,0).
        def homogeneous_terms(degree):
            return [
                sum(coefficient * comb(j, degree - i) * tau**(j - degree + i)
                    for (k, j), coefficient in terms.items()
                    if k == t_degree - i and j >= degree - i)
                for i in range(degree + 1)
            ]

        assert not any(homogeneous_terms(0)) and not any(homogeneous_terms(1))
        yy, xy, xx = homogeneous_terms(2)
        assert yy and xy * xy - 4 * xx * yy
        # yy != 0 excludes the direction x=0. At x=1 the tangent
        # cone is the polynomial in slope y/x with descending terms yy, xy, xx.
        tangent = fmpq_poly([xx, xy, yy])
        slopes = dict(tangent.roots())
        assert slopes == expected_slopes[tau]
        print(f"t=∞, tau={tau}: ordinary node with {len(slopes)} rational tangents")
        if tau == fmpq(315, 121):
            integral = [Fraction(str(coefficient))*121**tau_degree for coefficient in (xx, xy, yy)]
            assert all(value.denominator == 1 for value in integral)
            a, b, c = map(int, integral)
            slope_rows = {149: (5, 54), 251: (151, 168), 263: (16, 32)}
            assert slope_rows.keys() == split_only.keys()
            for prime, expected in slope_rows.items():
                assert c % prime
                reduced_tangent = nmod_poly([a % prime, b % prime, c % prime], prime)
                assert sorted((int(root), power) for root, power in reduced_tangent.roots()) == [
                    (root, 1) for root in expected
                ]
            print("Split-node slopes at the forced residues:", slope_rows)
            by_first_power = [
                fmpq_poly([terms.get((i, j), 0) for j in range(tau_degree + 1)])
                for i in range(t_degree + 1)
            ]
            inverse_control = fmpq_poly([0, 1])
            cubic = fmpq_poly(list(reversed(homogeneous_terms(3))))
            curvature_rows = ((65, 65, 172), (36, 244, 59))
            for slope, line_prime, residues in zip(expected_slopes[tau], (31, 37), curvature_rows, strict=True):
                curvature = -cubic(slope)/tangent.derivative()(slope)
                for prime, expected in zip(slope_rows, residues, strict=True):
                    assert int(curvature.numerator)*pow(int(curvature.denominator), -1, prime) % prime == expected
                for coefficients, order, degree, prime in (
                    ((tau, slope), 3, 97, line_prime),
                    ((tau, slope, curvature), 4, 148, 31),
                ):
                    transport = fmpq_poly(list(coefficients))
                    section = sum(row(transport)*inverse_control**(t_degree-i)
                                  for i, row in enumerate(by_first_power))
                    assert section.degree() == degree + order and not any(section.coeffs()[:order])
                    remaining = section // inverse_control**order
                    integers = [int(value) for value in remaining.numer().coeffs()]
                    divisor = gcd(*integers)
                    reduction = nmod_poly([(value//divisor) % prime for value in integers], prime)
                    assert reduction.degree() == degree and reduction[0] and not reduction.roots()
                    print(f"Tangent approximation of degree {len(coefficients)-1} at slope {slope}: "
                          f"no rational finite first control, mod {prime}")
        elif tau == fmpq(97, 218):
            integral = [Fraction(str(coefficient))*218**tau_degree for coefficient in (xx, xy, yy)]
            assert all(value.denominator == 1 for value in integral)
            a, b, c = map(int, integral)
            content = gcd(a, b, c)
            discriminant = (b*b - 4*a*c)//content**2
            square_class = 113*173*461
            assert square_class == 9012089
            unit = isqrt(discriminant//square_class)
            assert discriminant == square_class*unit**2
            primes = (31, 43, 53, 61, 67, 71, 73, 79, 83, 89, 97, 101, *split_only)
            for prime in primes:
                assert 218*content % prime != 0
                assert pow(discriminant % prime, (prime-1)//2, prime) == prime-1
                assert all((a + b*y + c*y*y) % prime for y in range(prime))
                assert c % prime
            print(f"Nonsplit node has tangent square class {square_class}; anisotropic primes {primes}")

        # Strip the projective t=∞ root from the fixed-transport fibre.
        finite = [0] * (t_degree + 1)
        numerator, denominator = int(tau.numerator), int(tau.denominator)
        for (i, j), coefficient in terms.items():
            finite[i] += coefficient * numerator**j * denominator**(tau_degree - j)
        assert finite[-2:] == [0, 0] and finite[-3]
        finite = finite[:-2]
        primitive_content = gcd(*finite)
        prime = rootless_prime[tau]
        reduced = nmod_poly([(c // primitive_content) % prime for c in finite], prime)
        assert reduced.degree() == t_degree - 2
        assert all(reduced(point) for point in range(prime))
        print(f"  No finite rational t: full-degree affine reduction mod {prime} has no root")


def bounded_first_control(terms):
    """Check bounded t with an unrestricted rational second coordinate."""
    primes = (23, 31, 37, 43, 53, 59, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107,
              113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191,
              193, 199, 211, 223, 227, 229, 239, 241)
    swapped = {(j, i): value for (i, j), value in terms.items()}
    pairs = [(numerator, denominator)
             for denominator in range(2, 513)
             for numerator in range(1 - denominator, denominator)
             if gcd(numerator, denominator) == 1]
    total = len(pairs)
    assert total == 159702
    for prime in primes:
        fibres = projective_fibres(swapped, prime, BIDEGREE[::-1])
        admissible = {t for t, roots in fibres.items() if roots}
        inverse = [None] + [pow(value, -1, prime) for value in range(1, prime)]
        pairs = [(a, b) for a, b in pairs
                 if (a * inverse[b % prime] % prime if b % prime else None) in admissible]
    assert not pairs
    print(f"No rational transport for all {total} strictly acute first controls of denominator ≤512")


def odd_degree_fibres(terms, prime):
    """Fibre residues with no projective point of odd residue degree."""
    excluded = []
    irreducible = []
    for tau, row in reduction_rows(terms, prime, BIDEGREE):
        if not row[-1]:
            continue
        polynomial = nmod_poly(row, prime)
        unit, factors = polynomial.factor()
        reconstructed = nmod_poly([unit], prime)
        for factor, exponent in factors:
            reconstructed *= factor**exponent
        assert reconstructed == polynomial
        if all(factor.degree() % 2 == 0 for factor, _ in factors):
            excluded.append(tau)
        if len(factors) == 1 and factors[0][1] == 1:
            irreducible.append(tau)
    return excluded, irreducible


def certify_monodromy_cycle(terms, degrees, base_value, root, proper_divisors):
    prime = 131
    degree = degrees[0]
    row = next(row for base, row in reduction_rows(terms, prime, degrees) if base == base_value)
    polynomial = nmod_poly(row, prime)
    assert polynomial.degree() == degree
    x = nmod_poly([0, 1], prime)
    quotient, remainder = divmod(polynomial, x - root)
    assert not remainder and quotient.degree() == degree - 1 and quotient(root)
    # Frobenius gives squarefree factors of degrees dividing degree - 1.
    # The gcds exclude all proper divisors of that degree.
    assert x.pow_mod(prime**(degree - 1), quotient) == x
    for divisor in proper_divisors:
        assert quotient.gcd(x.pow_mod(prime**divisor, quotient) - x).degree() == 0
    print(f"Base {base_value} mod {prime}: degree {degree}, squarefree type (1,{degree - 1})")


def first_angle_branch_count(terms):
    """Simple branch values of the degree-52 projection onto t."""
    prime = 131
    ring = nmod_mpoly_ctx.get(("t", "tau"), prime, "lex")
    reduced = ring.from_dict({key: value % prime for key, value in terms.items()})
    assert reduced.degrees() == BIDEGREE
    resultant = reduced.resultant(reduced.derivative(1), "tau")
    assert resultant.degrees() == (4940, 0)
    coefficients = resultant.to_dict()
    determinant = nmod_poly([int(coefficients.get((i, 0), 0)) for i in range(4941)], prime)
    leading = nmod_poly([terms.get((i, 52), 0) % prime for i in range(49)], prime)
    unit, factors = determinant.factor_squarefree()
    reconstructed = nmod_poly([unit], prime)
    for factor, exponent in factors:
        reconstructed *= factor**exponent
    assert reconstructed == determinant
    (simple,) = tuple(factor for factor, exponent in factors if exponent == 1)
    assert simple.gcd(simple.derivative()).degree() == 0
    valid = simple // simple.gcd(leading)
    assert simple.degree() == 788 and leading.degree() == 48 and valid.degree() == 740
    print("Degree-52 projection: 740 certified simple branch values, genus at least 319")


def discriminant_resolvent(terms):
    prime = 59
    ring = nmod_mpoly_ctx.get(("t", "tau"), prime, "lex")
    reduced = ring.from_dict({key: value % prime for key, value in terms.items()})
    assert reduced.degrees() == BIDEGREE
    resultant = reduced.resultant(reduced.derivative(0), "t")
    assert resultant.degrees() == (0, 4940)
    coefficients = resultant.to_dict()
    determinant = nmod_poly([int(coefficients.get((0, i), 0)) for i in range(4941)], prime)
    leading = nmod_poly([terms.get((48, i), 0) % prime for i in range(53)], prime)
    unit, factors = determinant.factor_squarefree()
    reconstructed = nmod_poly([unit], prime)
    for factor, exponent in factors:
        reconstructed *= factor**exponent
    assert reconstructed == determinant
    (simple,) = tuple(factor for factor, exponent in factors if exponent == 1)
    assert simple.gcd(simple.derivative()).degree() == 0
    assert simple.degree() == 739 and (simple // simple.gcd(leading)).degree() == 691
    assert reduced(26, 2) == 0 and reduced.derivative(0)(26, 2)
    discriminant = int(determinant(2)) * pow(int(leading(2)), -1, prime) % prime
    assert discriminant == 23 and pow(discriminant, (prime - 1)//2, prime) == prime - 1
    print("Transport discriminant: 691 simple branches and a nonsquare at tau=2 mod 59.")


def explicit_marking_transport(reset, phase, projection):
    denominator = 200000181970
    transport = Fraction(1, denominator)
    assert 0 < transport < Fraction(5, 10**12)
    squarefree_types = ((31, 9, [2, 11, 35]), (59, 52, [48]), (131, 3, [1, 47]))
    for prime, residue, cycle_type in squarefree_types:
        assert residue * denominator % prime == 1
        row = next(row for tau, row in reduction_rows(projection, prime, BIDEGREE)
                   if tau == residue)
        polynomial = nmod_poly(row, prime)
        unit, factors = polynomial.factor()
        assert sorted(factor.degree() for factor, _ in factors) == cycle_type
        reconstructed = nmod_poly([unit], prime)
        for factor, exponent in factors:
            assert exponent == 1
            reconstructed *= factor
        assert reconstructed == polynomial and polynomial.degree() == 48
    for terms in (reset, phase):
        t_degree, s_degree, _ = map(max, zip(*terms))
        leading = [0] * (t_degree + 1)
        for (i, j, k), coefficient in terms.items():
            if j == s_degree:
                leading[i] += coefficient * transport**k
        assert any(leading)
    period = 31 * 59 * 131
    print(f"Explicit degree-48 marking transport 1/{denominator} retains both s-degrees")
    print(f"Squarefree types (2,11,35), (48), (1,47) certify S48 for progression step {period}")


def certify_native_endpoints():
    """Check first-arm waypoint coordinates and all relative native adjoints."""
    arm_model = run_path(str(HERE / "waist-four-four-equal-first-elimination.py"))
    exact = arm_model["exact"]
    add, scale, dot, cross = (exact[name] for name in ("add", "scale", "dot", "cross"))
    start, end, (incoming, _) = arm_model["geometry"](Fraction(1, 3), -1, exact)
    departure = cross(start, incoming)
    endpoint_dot = dot(start, end)
    axis = cross(start, end)
    direct = add(add(scale(endpoint_dot, incoming), cross(axis, incoming)),
                 scale(dot(axis, incoming)/(1+endpoint_dot), axis))

    # All denominators are units at the transport progression's residue 9 mod 31.
    prime = 31
    cosine, sine = exact["cosine_sine"](Fraction(9))
    transported = add(scale(cosine, direct), scale(sine, cross(end, direct)))

    def reduce_vector(vector):
        return tuple(value.numerator * pow(value.denominator, -1, prime) % prime
                     for value in vector)

    frame = tuple(map(reduce_vector, (start, departure, scale(-1, incoming))))
    a, d, w, p = map(reduce_vector, (start, end, departure, transported))
    t = nmod_poly([0, 1], prime)
    c, s = 1-t*t, 2*t
    tangent = add(scale(-s, a), scale(c, w))
    m, n = dot(tangent, d), dot(tangent, p)
    waypoint = cross(tangent, add(scale(-n, d), scale(m, p)))
    coordinates = [dot(waypoint, basis) for basis in frame]
    assert [value.degree() for value in coordinates] == [4, 3, 4]
    for index, first_sign, second_sign in product(range(3), (-1, 1), (-1, 1)):
        comparison = c*first_sign*coordinates[index] + s*second_sign*coordinates[(index+1) % 3]
        assert 0 <= comparison.degree() <= 6
    print("The frame coordinates and all 12 relative native-adjoint dot polynomials are nonzero mod 31")


def main():
    reset_model, phase_model, projection = reconstruct_models()
    model = primitive_terms(projection)
    assert all(j == 0 for _, j, _ in model)
    terms = {(i, k): value for (i, _, k), value in model.items()}
    assert tuple(map(max, zip(*terms))) == BIDEGREE
    reset, phase = primitive_terms(reset_model), primitive_terms(phase_model)
    assert tuple(map(max, zip(*reset))) == (8, 8, 8)
    assert tuple(map(max, zip(*phase))) == (4, 4, 6)
    certify_monodromy_cycle(terms, BIDEGREE, 3, 36, (1,))
    swapped = {(j, i): value for (i, j), value in terms.items()}
    certify_monodromy_cycle(swapped, BIDEGREE[::-1], 48, 9, (3, 17))
    first_angle_branch_count(terms)
    discriminant_resolvent(terms)
    rational_boundary(terms)
    cases = ((31, 18, 21, 5, []), (59, 28, 28, 7, [52]), (131, 39, 39, 14, [49, 126]))
    for prime, expected, expected_joint, expected_odd, expected_irreducible in cases:
        assert any(value % prime for value in terms.values())
        fibres = projective_fibres(terms, prime)
        excluded = [tau for tau, roots in fibres.items() if not roots]
        assert len(excluded) == expected
        print(f"Mod {prime}: excluded {len(excluded)}/{prime + 1}: {display(excluded)}")
        print(f"  t=∞ above tau in {{{display(tau for tau, roots in fibres.items() if None in roots)}}}")
        print(f"  tau=∞ above t in {{{display(fibres[None])}}}")
        joint = joint_fibres(reset, phase, prime, fibres)
        excluded = [tau for tau, pairs in joint.items() if not pairs]
        assert len(excluded) == expected_joint
        print(f"  Jointly excluded {len(excluded)}/{prime + 1}: {display(excluded)}")
        odd_excluded, irreducible = odd_degree_fibres(terms, prime)
        assert len(odd_excluded) == expected_odd and irreducible == expected_irreducible
        print(f"  Odd residue degree excluded at {{{display(odd_excluded)}}}")
        print(f"  Irreducible degree 48 at {{{display(irreducible)}}}")
    explicit_marking_transport(reset, phase, terms)
    certify_native_endpoints()
    bounded_first_control(terms)


if __name__ == "__main__":
    main()
