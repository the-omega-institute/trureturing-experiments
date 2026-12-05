"""Count closed boundary points of the pinned long-first negative projection."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import fmpz_poly
from sympy import I, Poly, Rational, Symbol
from sympy.polys.domains import QQ


def transport_supports(terms, variable, gaussian):
    expected = {
        Fraction(0): (48, [(48, 1)]),
        Fraction(-218, 97): (48, [(1, 2), (2, 1), (4, 1), (4, 1), (36, 1)]),
        Fraction(97, 218): (46, [(2, 1), (4, 1), (4, 1), (36, 1)]),
        None: (48, [(48, 1)]),
    }
    points = 0
    for center, (degree, pattern) in expected.items():
        coefficients = [0]*49
        for (i, _, k), value in terms.items():
            weight = int(k == 52) if center is None else center.numerator**k*center.denominator**(52-k)
            coefficients[i] += value*weight
        fibre = fmpz_poly(coefficients)
        assert fibre.degree() == degree
        content, factors = fibre.factor()
        rebuilt = fmpz_poly([content])
        for factor, multiplicity in factors:
            rebuilt *= factor**multiplicity
        assert rebuilt == fibre
        assert sorted((factor.degree(), multiplicity) for factor, multiplicity in factors) == pattern
        assert all(fibre(t) for t in (0, 1, -1))
        points += len(factors) + (degree < 48)
        print("rational transport", center, degree, pattern, flush=True)
    assert points == 12

    coefficients = [0]*49
    for (i, _, k), value in terms.items():
        coefficients[i] += value*I**(k % 4)
    fibre = Poly.from_list(coefficients[::-1], variable, domain=gaussian)
    assert fibre.degree() == 48
    content, factors = fibre.factor_list()
    rebuilt = Poly(content, variable, domain=gaussian)
    for factor, multiplicity in factors:
        rebuilt *= factor**multiplicity
    assert rebuilt == fibre
    pattern = sorted((factor.degree(), multiplicity) for factor, multiplicity in factors)
    assert pattern == [(1, 1)]*4 + [(1, 2)]*2 + [(1, 11)]*2 + [(9, 1)]*2
    assert all(fibre.eval(t) != 0 for t in (0, 1, -1))
    assert all(fibre.eval(t) == 0 for t in (I, -I))
    print("Gaussian transport", pattern, flush=True)
    return points, len(factors)


def gaussian_parts(terms, axis):
    parts = [[0]*53, [0]*53]
    for powers, value in terms.items():
        degree = powers[axis]
        parts[degree % 2][powers[2]] += value*(-1)**(degree//2)
    real, imaginary = map(fmpz_poly, parts)
    assert max(real.degree(), imaginary.degree()) == 52
    return real, imaginary


def second_control_supports(model, reset, phase, forward_terms, variable, gaussian):
    here = Path(__file__).resolve().parent
    systems = run_path(str(here / "waist-four-four-global-finiteness.py"))
    base = run_path(str(here / "waist-four-four-component-genus.py"))
    omitted = {Fraction(0), Fraction(-218, 97), Fraction(97, 218)}
    reverse, _ = systems["main_projection"](reset, phase, 0, reset.context(), base, omitted)
    assert reverse.degrees() == (0, 48, 52)
    reverse_terms = model["primitive_terms"](reverse)

    def fibre(terms, axis, center):
        coefficients = [0]*53
        for powers, value in terms.items():
            degree = powers[axis]
            coefficient = int(degree == 48) if center is None else center**degree
            coefficients[powers[2]] += value*coefficient
        return fmpz_poly(coefficients)

    centers = (0, 1, -1, None)
    forbidden = [fibre(forward_terms, 0, center) for center in centers]
    real, imaginary = gaussian_parts(forward_terms, 0)
    forbidden += [real*real + imaginary*imaginary,
                  fmpz_poly([0, 1])*fmpz_poly([1, 0, 1])*fmpz_poly([218, 97])*fmpz_poly([-97, 218])]

    expected = ([48], [2, 4, 4, 6, 6], [2, 4, 4, 6, 6], [52])
    total = 0
    for center, count in zip(centers, expected, strict=True):
        polynomial = fibre(reverse_terms, 1, center)
        assert polynomial.degree() == 52
        content, factors = polynomial.factor()
        rebuilt = fmpz_poly([content])
        for factor, multiplicity in factors:
            rebuilt *= factor**multiplicity
        assert rebuilt == polynomial
        degrees = sorted(factor.degree() for factor, _ in factors
                         if all(factor.gcd(other).degree() == 0 for other in forbidden))
        assert degrees == count
        total += len(degrees)
        print("disjoint second-control fibre", center, degrees, flush=True)
    assert total == 12
    real, imaginary = gaussian_parts(reverse_terms, 1)
    norm = real*real + imaginary*imaginary
    content, factors = norm.factor()
    rebuilt = fmpz_poly([content])
    for factor, multiplicity in factors:
        rebuilt *= factor**multiplicity
    assert rebuilt == norm and norm.degree() == 104
    selected = [factor for factor, _ in factors
                if all(factor.gcd(other).degree() == 0 for other in forbidden)]
    assert sorted(factor.degree() for factor in selected) == [4, 4]
    coefficients = [int(real[j])+I*int(imaginary[j]) for j in range(52, -1, -1)]
    fibre = Poly.from_list(coefficients, variable, domain=gaussian)
    degrees = []
    for factor in selected:
        quartic = Poly.from_list([int(coefficient) for coefficient in reversed(factor.coeffs())],
                                variable, domain=gaussian)
        common = fibre.rem(quartic).gcd(quartic)
        assert common.degree() > 0
        degrees.append(sorted(component.degree() for component, _ in common.factor_list()[1]))
    print("disjoint Gaussian second-control supports, factor degrees over Q(i)", degrees, flush=True)


def main():
    source = Path(__file__).with_name("waist-four-four-degree48-residues.py")
    model = run_path(str(source))
    reset, phase, projection = model["reconstruct_models"]()
    terms = model["primitive_terms"](projection)
    first_degree, eliminated_degree, transport_degree = projection.degrees()
    assert (first_degree, eliminated_degree, transport_degree) == (48, 0, 52)
    expected = {
        0: [(52, 1)],
        1: [(2, 4), (4, 1), (4, 1), (6, 1), (6, 1), (6, 2), (6, 2)],
        -1: [(2, 4), (4, 1), (4, 1), (6, 1), (6, 1), (6, 2), (6, 2)],
        None: [(1, 2), (1, 2), (48, 1)],
    }
    points = 0
    for control, pattern in expected.items():
        coefficients = [0] * (transport_degree + 1)
        for (t_power, s_power, tau_power), value in terms.items():
            assert s_power == 0
            weight = int(t_power == first_degree) if control is None else control**t_power
            coefficients[tau_power] += value * weight
        fibre = fmpz_poly(coefficients)
        assert fibre.degree() == transport_degree
        content, factors = fibre.factor()
        rebuilt = fmpz_poly([content])
        for factor, multiplicity in factors:
            rebuilt *= factor**multiplicity
        assert rebuilt == fibre
        assert sorted((factor.degree(), power) for factor, power in factors) == pattern
        points += len(factors)
        print("infinity" if control is None else control, pattern, flush=True)
    assert points == 18
    coefficients = [0] * (transport_degree + 1)
    for (t_power, _, tau_power), value in terms.items():
        coefficients[tau_power] += value * I**(t_power % 4)
    tau = Symbol("tau")
    gaussian = QQ.algebraic_field(I)
    fibre = Poly.from_list(list(reversed(coefficients)), gens=tau, domain=gaussian)
    assert fibre.degree() == transport_degree
    content, factors = fibre.factor_list()
    rebuilt = Poly(content, tau, domain=gaussian)
    for factor, multiplicity in factors:
        rebuilt *= factor**multiplicity
    assert rebuilt == fibre
    pattern = sorted((factor.degree(), multiplicity) for factor, multiplicity in factors)
    assert pattern == [(1, 1), (1, 1), (1, 2), (1, 2), (1, 4), (1, 4),
                       (1, 8), (1, 16), (2, 1), (2, 1), (2, 1), (2, 4)]
    assert all(fibre.eval(value) != 0 for value in (0, Rational(-218, 97), Rational(97, 218)))
    assert all(fibre.eval(value) == 0 and fibre.diff().eval(value) != 0 for value in (I, -I))
    print("Gaussian control", pattern, flush=True)
    print("At least thirty distinct closed divisors, twelve over the Gaussian control.")
    rational_transport, gaussian_transport = transport_supports(terms, tau, gaussian)
    # There is one rational overlap at t=infinity, tau=97/218.
    # The two Gaussian corner orbits give the other overlaps.
    assert 30+rational_transport+gaussian_transport-3 == 49
    print("49 combined supports and 20 Gaussian supports", flush=True)
    second_control_supports(model, reset, phase, terms, tau, gaussian)
    print("63 combined supports and 22 Gaussian supports on the marked curve", flush=True)


if __name__ == "__main__":
    main()
