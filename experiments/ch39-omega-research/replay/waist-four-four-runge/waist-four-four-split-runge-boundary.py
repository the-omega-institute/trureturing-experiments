"""Separate closed tangent directions on the pinned marked 4+4 component."""

from fractions import Fraction
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import fmpq_poly, fmpz_poly
from sympy import Poly, QQ, QQ_I, symbols


HERE = Path(__file__).resolve().parent
TAU, SLOPE, ALPHA = symbols("tau slope alpha")


def control_row(terms, axis, center, order=0):
    """Return the coefficient in the local control increment."""
    row = [0] * 53
    for powers, value in terms.items():
        power = powers[axis]
        if center is None:
            weight = int(power == 48 - order)
        elif power >= order:
            weight = comb(power, order) * center ** (power - order)
        else:
            weight = 0
        row[powers[2]] += weight * value
    return fmpz_poly(row)


def tangent_at_double_factor(terms, axis, center, factor):
    """Compute the tangent polynomial in the transport slope over the residue field."""
    residue = fmpq_poly(factor)
    rows = [fmpq_poly(control_row(terms, axis, center, order)) for order in range(3)]

    def coefficient(control_order, tau_order):
        row = rows[control_order]
        for _ in range(tau_order):
            row = row.derivative()
        return (row / factorial(tau_order)) % residue

    assert all(not coefficient(i, degree - i) for degree in range(2) for i in range(degree + 1))
    assert coefficient(0, 2)
    minimal = Poly.from_list(list(reversed([int(value) for value in factor])), TAU, domain=QQ)
    field = QQ.algebraic_field((minimal, ALPHA))
    tangent = Poly.from_dict(
        {(power,): field([QQ(str(value)) for value in reversed(list(coefficient(2 - power, power)))])
         for power in range(3)},
        SLOPE,
        domain=field,
    )
    assert tangent.degree() == 2
    return tangent


def split_sextics(terms, axis, forbidden=()):
    for center in (1, -1):
        _, factors = control_row(terms, axis, center).factor()
        selected = [factor for factor, multiplicity in factors
                    if factor.degree() == 6 and multiplicity == 2
                    and all(factor.gcd(other).degree() == 0 for other in forbidden)]
        assert len(selected) == 2
        for factor in selected:
            tangent = tangent_at_double_factor(terms, axis, center, factor)
            assert sorted((part.degree(), exponent) for part, exponent in tangent.factor_list()[1]) == [(1, 1), (1, 1)]
        print(f"Control {axis}, boundary {center:+}: two sextic supports split", flush=True)



def gaussian_boundary_row(terms, fixed_axis, free_axis, order):
    row = {}
    unit = QQ_I(0, 1)
    for powers, value in terms.items():
        power = powers[fixed_axis]
        if power >= order:
            key = (powers[free_axis],)
            increment = value * comb(power, order) * unit ** ((power - order) % 4)
            row[key] = row.get(key, QQ_I.zero) + increment
    return Poly.from_dict(row, TAU, domain=QQ_I)


def gaussian_homogeneous_parts(terms, fixed_axis, free_axis, factor, limit):
    rows = [gaussian_boundary_row(terms, fixed_axis, free_axis, order) for order in range(limit + 1)]
    parts = []
    for degree in range(limit + 1):
        coefficients = {}
        for power in range(degree + 1):
            row = rows[degree - power]
            if power:
                row = row.diff((TAU, power))
            remainder = row.rem(factor).rep.to_dict().get((0,), QQ_I.zero)
            coefficients[(power,)] = remainder / factorial(power)
        parts.append(Poly.from_dict(coefficients, SLOPE, domain=QQ_I))
    return parts


def subsequent_tangents(parts, order, factors):
    """Compute the tangent cone after blowing up each repeated linear direction."""
    result = []
    for direction, multiplicity in factors:
        if direction.degree() != 1 or multiplicity < 2:
            continue

        def coefficient(fixed_order, slope_order):
            row = parts[order + fixed_order]
            if slope_order:
                row = row.diff((SLOPE, slope_order))
            remainder = row.rem(direction).rep.to_dict().get((0,), QQ_I.zero)
            return remainder / factorial(slope_order)

        degree = next(
            degree for degree in range(1, multiplicity + 1)
            if any(coefficient(degree - power, power) for power in range(degree + 1))
        )
        tangent = Poly.from_dict(
            {(power,): coefficient(degree - power, power) for power in range(degree + 1)},
            SLOPE,
            domain=QQ_I,
        )
        pattern = tuple(sorted((part.degree(), count) for part, count in tangent.factor_list()[1]))
        vertical = degree - tangent.degree()
        result.append((multiplicity, degree, pattern, vertical))
    return sorted(result)


def split_gaussian_quadratic_site(terms, factors):
    """Factor the tangent cone over the quartic residue field of the double Gaussian chart."""
    factor, = [part.monic() for part, count in factors if part.degree() == 2 and count == 4]
    coefficients = factor.rep.to_dict()
    real = Poly.from_dict({key: value.x for key, value in coefficients.items()}, TAU, domain=QQ)
    imaginary = Poly.from_dict({key: value.y for key, value in coefficients.items()}, TAU, domain=QQ)
    norm = real * real + imaginary * imaginary
    assert norm.degree() == 4 and norm.is_irreducible
    field = QQ.algebraic_field((norm, ALPHA))
    imaginary_unit = field(((-real * imaginary.invert(norm)).rem(norm)).rep.to_list())
    transport = field([1, 0])
    assert imaginary_unit**2 == -field.one

    def evaluate(row):
        value = field.zero
        for coefficient in row.rep.to_list():
            value = value * transport + field(coefficient.x) + field(coefficient.y) * imaginary_unit
        return value

    assert not evaluate(factor)
    rows = [gaussian_boundary_row(terms, 0, 2, index) for index in range(5)]
    cones = []
    for degree in range(5):
        coefficients = {}
        for power in range(degree + 1):
            row = rows[degree - power]
            if power:
                row = row.diff((TAU, power))
            coefficients[(power,)] = evaluate(row.rem(factor)) / field(factorial(power))
        cones.append(Poly.from_dict(coefficients, SLOPE, domain=field))
    assert all(cone.is_zero for cone in cones[:4])
    assert cones[4].degree() == 4
    assert sorted((factor.degree(), count) for factor, count in cones[4].factor_list()[1]) == [(2, 1), (2, 1)]
    print("Gaussian quadratic residue site: two distinct closed tangent directions", flush=True)


def split_gaussian_directions(terms):
    unit = QQ_I(0, 1)
    sites = (
        (0, 2, QQ_I(QQ(315, 121), QQ(170799, 29887)), 4, 4, [(2, 1), (2, 1)], 0),
        (0, 2, QQ_I(QQ(-12344836101, 17276773925), QQ(11483158368, 17276773925)),
         8, 8, [(4, 1), (4, 1)], 0),
        (0, 2, QQ_I(QQ(4114945367, 5484393975), QQ(3827719456, 5484393975)),
         16, 16, [(1, 4), (1, 4), (1, 8)], 0),
        (2, 0, QQ_I(QQ(108086, 138925), QQ(100848, 138925)),
         11, 10, [(1, 2), (1, 2), (5, 1)], 1),
        (2, 0, QQ_I(QQ(-4913, 7150), QQ(2292, 3575)),
         11, 10, [(1, 2), (1, 2), (5, 1)], 1),
    )
    fibres = {
        (fixed, free): gaussian_boundary_row(terms, fixed, free, 0).factor_list()[1]
        for fixed, free in ((0, 2), (2, 0))
    }
    added = refined = 0
    for fixed, free, root, multiplicity, order, pattern, vertical in sites:
        assert root not in (unit, -unit) and root.y
        factor = Poly.from_dict({(1,): QQ_I.one, (0,): -root}, TAU, domain=QQ_I)
        assert [(candidate.monic(), count) for candidate, count in fibres[fixed, free]
                if candidate.monic() == factor] == [(factor, multiplicity)]
        extension = {16: 8, 10: 2}.get(order, 0)
        parts = gaussian_homogeneous_parts(terms, fixed, free, factor, order + extension)
        assert all(part.is_zero for part in parts[:order])
        tangent = parts[order]
        assert order - tangent.degree() == vertical
        factors = tangent.factor_list()[1]
        assert sorted((part.degree(), count) for part, count in factors) == pattern
        directions = len(pattern) + int(vertical > 0)
        added += directions - 1
        print(f"Gaussian fibre axis {fixed}, multiplicity {multiplicity}: {directions} closed directions", flush=True)
        if extension:
            refinements = subsequent_tangents(parts, order, factors)
            if order == 16:
                expected = [
                    (4, 4, ((2, 1), (2, 1)), 0),
                    (4, 4, ((2, 1), (2, 1)), 0),
                    (8, 8, ((4, 1), (4, 1)), 0),
                ]
            else:
                expected = [(2, 1, (), 1), (2, 2, ((1, 1), (1, 1)), 0)]
            assert refinements == expected
            gain = sum(len(pattern) + int(vertical > 0) - 1
                       for _, _, pattern, vertical in refinements)
            refined += gain
            print(f"Axis {fixed}, multiplicity {multiplicity}: {gain} more after the second blow-up", flush=True)
    assert (added, refined) == (10, 5)
    split_gaussian_quadratic_site(terms, fibres[0, 2])
    print("Sixteen additional Gaussian supports, giving 38 Gaussian and 88 total.", flush=True)


def main():
    source = run_path(str(HERE / "waist-four-four-degree48-residues.py"))
    base = run_path(str(HERE / "waist-four-four-component-genus.py"))
    systems = run_path(str(HERE / "waist-four-four-global-finiteness.py"))
    previous = run_path(str(HERE / "waist-four-four-first-boundary-runge.py"))

    reset, phase, projection = source["reconstruct_models"]()
    forward = source["primitive_terms"](projection)
    reverse_projection, _ = systems["main_projection"](
        reset, phase, 0, reset.context(), base,
        {Fraction(0), Fraction(-218, 97), Fraction(97, 218)},
    )
    assert source["coefficient_digest"](reverse_projection) == "a4d4b04867d9cacdd9811799218fddde67ac7407365ea4dd129a5a658697e561"
    reverse = source["primitive_terms"](reverse_projection)

    forbidden = [control_row(forward, 0, center) for center in (0, 1, -1, None)]
    real, imaginary = previous["gaussian_parts"](forward, 0)
    forbidden += [real * real + imaginary * imaginary,
                  fmpz_poly([0, 1]) * fmpz_poly([1, 0, 1])
                  * fmpz_poly([218, 97]) * fmpz_poly([-97, 218])]

    split_sextics(forward, 0)
    split_sextics(reverse, 1, forbidden)

    node_factor = fmpz_poly([-315, 121])
    _, infinite_factors = control_row(forward, 0, None).factor()
    assert (node_factor, 2) in infinite_factors
    tangent = tangent_at_double_factor(forward, 0, None, node_factor)
    assert sorted((part.degree(), exponent) for part, exponent in tangent.factor_list()[1]) == [(1, 1), (1, 1)]
    print("The forward infinite-control node at transport 315/121 also splits.", flush=True)
    print("Nine original real-boundary supports split into eighteen disjoint supports.", flush=True)
    split_gaussian_directions(forward)


if __name__ == "__main__":
    main()
