"""Check every normalized 4+4 sign system at finite nonzero rational transport."""

from fractions import Fraction
from itertools import product
from math import lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq_mpoly_ctx, fmpq_poly, nmod_mpoly_ctx, nmod_poly


REFLECTED = {
    (Fraction(3, 14), -1): Fraction(-5499, 1141),
    (Fraction(3, 14), 1): Fraction(-7, 23),
    (Fraction(1, 3), -1): Fraction(-218, 97),
    (Fraction(1, 3), 1): Fraction(-138, 247),
}


def univariate(terms, polynomial_type, *arguments):
    coefficients = [0] * (max(terms) + 1)
    for exponent, value in terms.items():
        coefficients[exponent] = value
    return polynomial_type(coefficients, *arguments)


def normalized(polynomial):
    coefficients = polynomial.to_dict()
    return polynomial / coefficients[max(coefficients)]


def reciprocal(polynomial, axis, ring):
    degree = polynomial.degrees()[axis]
    reflected = {}
    for powers, coefficient in polynomial.to_dict().items():
        new_power = list(powers)
        new_power[axis] = degree - powers[axis]
        reflected[tuple(new_power)] = (-1)**powers[axis] * coefficient
    return normalized(ring.from_dict(reflected))


def verify_symmetries(reset, phases, ring):
    assert all(reciprocal(reset, axis, ring) == reset for axis in range(3))
    for axis, toggles in enumerate(((1,), (3,), (0, 4))):
        for signs, phase in phases.items():
            other = tuple(-sign if index in toggles else sign for index, sign in enumerate(signs))
            assert reciprocal(phase, axis, ring) == phases[other]


def verify_reflected_transport(model, start, end, lines, reflected_parameter):
    add, scale, dot, cross = (model[name] for name in ("add", "scale", "dot", "cross"))
    left, right = lines
    difference = add(start, scale(-1, end))
    reflected = add(right, scale(-2*dot(difference, right)/dot(difference, difference), difference))
    reflected_tangent = cross(end, reflected)
    axis = cross(start, end)
    overlap = dot(start, end)
    direct = add(add(scale(overlap, left), cross(axis, left)),
                 scale(dot(axis, left)/(1 + overlap), axis))
    quarter = cross(end, direct)
    for parameter in (reflected_parameter, -1/reflected_parameter):
        cosine, sine = model["exact"]["cosine_sine"](parameter)
        terminal = add(scale(cosine, direct), scale(sine, quarter))
        assert abs(dot(terminal, reflected_tangent)) == 1


def factor_checked(polynomial, ring):
    unit, factors = polynomial.factor()
    product = ring.constant(unit)
    for factor, multiplicity in factors:
        product *= factor**multiplicity
    assert product == polynomial
    return factors


def main_projection(reset, phase, eliminated_axis, ring, base, excluded_transports):
    first_axis = 1 - eliminated_axis
    factors = factor_checked(reset.resultant(phase, ("t", "s")[eliminated_axis]), ring)
    (main_factor, multiplicity), = ((factor, count) for factor, count in factors
                                    if factor.degrees()[first_axis] > 2)
    assert multiplicity == 1 and main_factor.degrees()[first_axis] == 48
    other_factors = []
    boundary_roots = set()
    for factor, count in factors:
        if factor == main_factor:
            continue
        if factor.degrees()[first_axis] == 0:
            polynomial = univariate({powers[2]: value for powers, value in factor.to_dict().items()},
                                     fmpq_poly)
            roots = {Fraction(int(root.numerator), int(root.denominator)) for root, _ in polynomial.roots()}
            if roots:
                assert roots <= excluded_transports, (factor, roots)
                boundary_roots.update(roots)
                continue
        other_factors.append((factor, count))
    base["exclude_secondary_rational_projections"](other_factors, main_factor, first_axis)
    assert reset.degrees()[first_axis] < 48 and phase.degrees()[first_axis] < 48
    return main_factor, boundary_roots


def branch_certificate(polynomial, base, first_axis):
    degree = polynomial.degrees()[first_axis]
    width = polynomial.degrees()[2]
    primitive = base["integer_primitive"](polynomial)
    for prime in (59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107):
        assert prime > degree
        ring = nmod_mpoly_ctx.get(("t", "tau"), prime, "lex")
        assert all(powers[1 - first_axis] == 0 for powers in primitive)
        reduced = ring.from_dict({(powers[first_axis], powers[2]): c % prime
                                  for powers, c in primitive.items()})
        if reduced.degrees() != (degree, width):
            continue
        factors = factor_checked(reduced, ring)
        if len(factors) != 1 or factors[0][1] != 1:
            continue
        dt, du = reduced.derivative(0), reduced.derivative(1)
        point = next(((a, b) for a, b in product(range(prime), repeat=2)
                      if not reduced(a, b) and (dt(a, b) or du(a, b))), None)
        if point is None:
            continue
        resultant = reduced.resultant(dt, "t")
        assert resultant.degrees()[0] == 0
        determinant = univariate({k: int(c) for (_, k), c in resultant.to_dict().items()},
                                 nmod_poly, prime)
        leading = univariate({k: int(c) for (i, k), c in reduced.to_dict().items() if i == degree},
                             nmod_poly, prime)
        unit, squarefree = determinant.factor_squarefree()
        reconstructed = nmod_poly([unit], prime)
        for factor, multiplicity in squarefree:
            reconstructed *= factor**multiplicity
        assert reconstructed == determinant
        simple = next((factor for factor, count in squarefree if count == 1), nmod_poly([1], prime))
        assert simple.gcd(simple.derivative()).degree() == 0
        for component, multiplicity in squarefree:
            if multiplicity != 1:
                assert simple.gcd(component).degree() == 0
        branches = (simple // simple.gcd(leading)).degree()
        if branches >= 2*degree + 1:
            frobenius = prime_cycle(reduced, prime)
            return (prime, point, (int(dt(*point)), int(du(*point))), branches,
                    (branches - 2*degree + 3)//2, frobenius)
    raise AssertionError(f"No suitable branch certificate for degree {(degree, width)}")


def prime_cycle(polynomial, prime):
    """A good specialization with a Frobenius power that is a single long prime cycle."""
    degree, transport_degree = polynomial.degrees()
    table = [[0] * (transport_degree + 1) for _ in range(degree + 1)]
    for (angle, transport), coefficient in polynomial.to_dict().items():
        table[angle][transport] = int(coefficient)
    rows = [nmod_poly(row, prime) for row in table]
    for transport in range(prime):
        fibre = nmod_poly([row(transport) for row in rows], prime)
        if fibre.degree() != degree or fibre.gcd(fibre.derivative()).degree() > 0:
            continue
        unit, factors = fibre.factor()
        pattern = sorted(factor.degree() for factor, _ in factors)
        cycle = next((length for length in pattern if length in (29, 31, 37, 41, 43, 47)), None)
        if cycle is None:
            continue
        reconstructed = nmod_poly([unit], prime)
        for factor, count in factors:
            assert count == 1
            reconstructed *= factor
        assert reconstructed == fibre
        other_cycles = pattern.copy()
        other_cycles.remove(cycle)
        power = lcm(*other_cycles)
        assert power % cycle
        return transport, tuple(pattern), power, cycle
    raise AssertionError(f"No long prime cycle over F_{prime}")


def phase_systems(model, order, mounting):
    ring = fmpq_mpoly_ctx.get(("t", "s", "tau"), "lex")
    t, s, tau = ring.gens()
    start, end, lines = model["geometry"](order, mounting, model["exact"])
    left, right = (model["arm"](start, end, line, control, tau)
                   for line, control in zip(lines, (t, s), strict=True))
    forbidden = left[0], right[0], left[6], right[6], 1+tau*tau
    reset = normalized(model["remove"](model["direct"]["reset_equation"](left, right), forbidden))
    phases = {
        signs: normalized(model["remove"](model["direct"]["phase_equation"](left, right, signs), forbidden))
        for signs in product((-1, 1), repeat=5)
    }
    verify_symmetries(reset, phases, ring)
    reflected = REFLECTED[order, mounting]
    verify_reflected_transport(model, start, end, lines, reflected)
    excluded_transports = {Fraction(0), reflected, -1/reflected}
    for relative_first, relative_last in product((-1, 1), repeat=2):
        signs = -1, 1, relative_first, 1, relative_last
        factors = factor_checked(phases[signs], ring)
        remaining = []
        for factor, multiplicity in factors:
            if any(factor.gcd(nonzero).degrees() == factor.degrees() for nonzero in forbidden):
                continue
            assert multiplicity == 1 and factor.degrees() == (4, 4, 6)
            remaining.append(factor)
        assert len(remaining) == 2
        for index, factor in enumerate(remaining):
            yield ring, reset, signs, index, factor, excluded_transports


def check_mounting(model, base, order, mounting):
    certificates = []
    for ring, reset, signs, index, factor, excluded_transports in phase_systems(model, order, mounting):
        projection, first_boundary = main_projection(reset, factor, 1, ring, base, excluded_transports)
        reverse, second_boundary = main_projection(reset, factor, 0, ring, base, excluded_transports)
        forward_certificate = branch_certificate(projection, base, 0)
        reverse_certificate = branch_certificate(reverse, base, 1)
        certificates.extend((forward_certificate[-2], reverse_certificate[-2]))
        print(order, mounting, signs, index, projection.degrees(), reverse.degrees(),
              first_boundary | second_boundary, forward_certificate, reverse_certificate, flush=True)
    return min(certificates)


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    model = run_path(str(here/"waist-four-four-equal-first-elimination.py"))
    base = run_path(str(here/"waist-four-four-component-genus.py"))
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        minimum = check_mounting(model, base, order, mounting)
        print(f"{order}, {mounting:+d}: minimum genus lower bound {minimum}", flush=True)
