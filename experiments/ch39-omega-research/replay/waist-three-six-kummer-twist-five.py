"""Classify the local Kummer squareclass pairs at five on the four outer factors."""

from fractions import Fraction
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_poly, fmpz_poly


HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "waist-three-six-projective-fibre-bound.py"))
COVER = run_path(str(HERE / "waist-three-six-cover-hensel.py"))
RING = COVER["RING"]
X, Y = RING.gens()
PRIME = 5
SIGNS = (-1, 1)
DIGITS = range(PRIME)
UNITS = range(1, PRIME)
NODE_CERTIFICATES = {
    (4, -1, -1): ((40509891569, -65982778946, 26983853650), ((-19938766897, 116652973993), (53967707300, 116652973993)), 8366259634913378489),
    (4, -1, 1): ((187097379172, 484618496868, 319014614425), ((6610426761, 4738722245), (25521169154, 4738722245)), 9183862940454317496),
    (4, 1, -1): ((319014614425, -484618496868, 187097379172), ((-803976324711, 118468056125), (374194758344, 118468056125)), 27238876901737769844),
    (4, 1, 1): ((26983853650, 65982778946, 40509891569), ((112026790995, 116652973993), (81019783138, 116652973993)), 28125594645948595716),
    (6, -1, -1): ((7340785926912148, -18238551827328212, 11845105361680825), ((314390926450399, 141062446843085), (-947608428934466, 141062446843085)), 14230692601664780629),
    (6, -1, 1): ((14101894110868389, 25123789860129576, 11284356632228900), ((-8534563442421807, 44463485900255533), (-22568713264457800, 44463485900255533)), 23662599345377618761),
    (6, 1, -1): ((1165119256509698, 3115161375201078, 3058346534212325), ((4053663837627411, 7745929849673041), (6116693068424650, 7745929849673041)), 3770272081663994309),
}


def valuation(value, limit):
    exponent = 0
    while exponent < limit and value % PRIME == 0:
        exponent += 1
        value //= PRIME
    return exponent


def outer_polynomial(rows):
    return RING.from_dict({(i, j): coefficient
                           for j, row in enumerate(rows)
                           for i, coefficient in enumerate(row) if coefficient})


def first_boundary_factors(polynomial, first_sign):
    fibre = polynomial.compose(RING.constant(first_sign), Y).to_dict()
    boundary = fmpz_poly([fibre.get((0, j), 0) for j in range(21)])
    return boundary.factor()[1]


def verify_leading_coefficients(polynomial, first_sign, second_sign):
    shifted = polynomial.compose(X+first_sign, Y+second_sign)
    terms = []
    for (i, j), coefficient in shifted.to_dict().items():
        exponent = valuation(coefficient, abs(int(coefficient)).bit_length())
        terms.append((int(i), int(j), exponent, int(coefficient//PRIME**exponent % PRIME)))
    constant = next(e for i, j, e, _ in terms if i == j == 0)
    # Weights larger than the constant valuation contribute only through
    # monomials of exponent zero in that coordinate.
    cap = 2*((constant+1)//2)+1
    for first_order, second_order in product(range(1, cap+1, 2), repeat=2):
        weights = [i*first_order+j*second_order+exponent for i, j, exponent, _ in terms]
        least = min(weights)
        face = [(i, j, unit) for (i, j, _, unit), weight in zip(terms, weights) if weight == least]
        zeros = {(a, b) for a, b in product(UNITS, repeat=2)
                 if sum(unit*a**i*b**j for i, j, unit in face) % PRIME == 0}
        expected = (second_order == 1 and (second_sign == 1 or first_order >= 3))
        assert zeros == ({(a, 4) for a in UNITS} if expected else set())


def hensel_representative(factor, seed, precision):
    derivative_order = valuation(factor.derivative()(seed), precision)
    order = valuation(factor(seed), precision+derivative_order)-derivative_order
    if order <= derivative_order:
        return None
    representative = seed
    for digit in range(order, precision):
        modulus = PRIME**digit
        residual = int(factor(representative))
        divisor = modulus*PRIME**derivative_order
        assert residual % divisor == 0
        derivative_unit = int(factor.derivative()(representative))//PRIME**derivative_order
        inverse = pow(derivative_unit, -1, PRIME)
        representative += (-residual//divisor*inverse % PRIME)*modulus
    assert valuation(factor(representative), precision+derivative_order) >= precision+derivative_order
    return representative


def verify_negative_second_residue(polynomial, first_sign):
    """Exclude the whole b ≡ -6 (mod 25) ball using the exact double boundary."""
    (factor, multiplicity), = [(factor, multiplicity)
                               for factor, multiplicity in first_boundary_factors(polynomial, first_sign)
                               if not int(factor(-6)) % PRIME**2
                               and int(factor.derivative()(-6)) % PRIME]
    assert factor.degree() == 2 and multiplicity == 2
    precision = 12
    representative = hensel_representative(factor, -6, precision)
    assert representative is not None
    expansion = polynomial.compose(X+first_sign, Y+representative).to_dict()
    assert valuation(expansion.get((1, 0), 0), precision) == 2
    assert valuation(expansion.get((0, 2), 0), precision) == 2
    # The terms of weight below two vanish at the exact root because the
    # boundary root has multiplicity two.  For m >= 3 and n >= 2,
    # min(m/2,n) >= 3/2, so every term of weight above two is strictly higher.
    for i, j in product(range(21), repeat=2):
        if 2*i+j > 2:
            coefficient = expansion.get((i, j), 0)
            assert 2*valuation(coefficient, precision)+3*(2*i+j-2) > 4
    return representative % PRIME**4


def verify_positive_boundary_dominance(polynomial, first_sign, exceptional):
    """Find balls where the boundary expansion excludes all odd orders at least five."""
    precision = 40
    balls = set()
    for factor, multiplicity in first_boundary_factors(polynomial, first_sign):
        for seed in range(21, 625, 25):
            derivative_order = valuation(factor.derivative()(seed), precision)
            if valuation(factor(seed), precision) < derivative_order+4:
                continue
            representative = hensel_representative(factor, seed, precision)
            if representative is None:
                continue
            assert multiplicity in (2, 4) and factor.degree() == 2
            radius = 5 if exceptional else (8 if multiplicity == 2 else 4)
            balls.add((radius, representative % PRIME**radius))
            expansion = polynomial.compose(X+first_sign, Y+representative).to_dict()
            leading = [valuation(expansion.get((i, multiplicity-2*i), 0), precision)
                       for i in range(multiplicity//2+1)]
            assert max(leading) < precision
            gap = Fraction(leading[-1]-leading[0], multiplicity//2)
            scale = min((5+gap)/2, radius)
            assert all(valuation(expansion.get((i, j), 0), precision)-i*gap
                       +(2*i+j-multiplicity)*scale > leading[0]
                       for i, j in product(range(21), repeat=2) if 2*i+j > multiplicity)
            # Under m=v(a-s), n=v(b-r), the leading valuations differ by
            # i*(m-2*n) plus the computed valuation of the coefficient.
            for i in range(len(leading)):
                for j in range(i):
                    difference = Fraction(leading[j]-leading[i], i-j)
                    if difference.denominator == 1 and difference.numerator % 2:
                        weights = [k*difference+value for k, value in enumerate(leading)]
                        assert weights[i] != min(weights)
    assert len(balls) == 2
    return balls


def verify_positive_tail(polynomial, first_sign, balls):
    """Cover the second control by the certified boundary balls."""
    scaled = COVER["primitive"](polynomial.compose(PRIME**5*X+first_sign, 25*Y+21))
    active = [(scaled, 21, 2)]
    covered = set()
    while active:
        refined = []
        for current, residue, precision in active:
            matching = {(radius, center) for radius, center in balls
                        if precision >= radius and residue % PRIME**radius == center}
            if matching:
                covered.update(matching)
                continue
            assert precision < 8
            final_digits = {y for _, y, _, _ in COVER["roots"](current, PRIME, DIGITS, DIGITS)}
            refined.extend((COVER["primitive"](current.compose(X, PRIME*Y+y)),
                            residue+y*PRIME**precision, precision+1) for y in final_digits)
        active = refined
    assert covered == balls


def refine_finite_chart(polynomial, first_sign, order, depths):
    """Refine a=s+5^order*x and b=21+25*y, preserving all remaining unit digits."""
    first, second = PRIME**order*X+first_sign, 25*Y+21
    scaled = COVER["primitive"](polynomial.compose(first, second))
    active = [(scaled, UNITS, None, first, second)]
    for _ in range(depths):
        refined = []
        for current, domain, first_digit, first, second in active:
            roots = {(x, y) for x, y, _, _ in COVER["roots"](current, PRIME, domain, DIGITS)}
            for slope, intercept in product(DIGITS, repeat=2):
                line = {(x, (slope*x+intercept) % PRIME) for x in domain}
                if line <= roots:
                    roots -= line
                    next_second = slope*X+intercept+PRIME*Y
                    shifted = current.compose(X, next_second)
                    refined.append((COVER["primitive"](shifted), domain, first_digit,
                                    first, second.compose(X, next_second)))
            for x, y in sorted(roots):
                next_first, next_second = PRIME*X+x, PRIME*Y+y
                shifted = current.compose(next_first, next_second)
                refined.append((COVER["primitive"](shifted), DIGITS,
                                x if first_digit is None else first_digit,
                                first.compose(next_first, next_second),
                                second.compose(next_first, next_second)))
        active = refined
        if not active:
            return []
    assert all(first_digit is not None for _, _, first_digit, _, _ in active)
    return [(first_digit, first, second) for _, _, first_digit, first, second in active]


def rational_valuation(value):
    if not value:
        return float("inf")
    rational = fmpq(value)
    return valuation(rational.numerator, abs(int(rational.numerator)).bit_length()) - valuation(
        rational.denominator, int(rational.denominator).bit_length())


def verify_isolated_point(rows, certificate, charts):
    minimal, second_coefficients, seed = certificate
    a = fmpq_poly(list(minimal))
    b = fmpq_poly([fmpq(*pair) for pair in second_coefficients])
    assert a.degree() == 2 and not a.roots()
    precision = 288
    first = hensel_representative(fmpz_poly(list(minimal)), seed, precision)
    assert first is not None

    def certified_order(polynomial):
        if not polynomial:
            return float("inf")
        value = rational_valuation(polynomial(first))
        assert value < precision+min(rational_valuation(c) for c in polynomial.coeffs())
        return value

    second_value = b(first)
    assert rational_valuation(second_value) >= 0
    assert precision+min(rational_valuation(c) for c in b.coeffs()) >= 44
    modulus = PRIME**44
    second = int(second_value.numerator)*pow(int(second_value.denominator), -1, modulus) % modulus
    for _, first_map, second_map in charts:
        for difference in (first_map-first, second_map-second):
            assert all(coefficient % modulus == 0 for coefficient in difference.to_dict().values())

    # Taylor coefficients of F(a+x,b+y) in the quadratic coordinate field.
    coefficients = [fmpq_poly(row) for row in rows]
    taylor = {}
    for i in range(5):
        for j in range(5-i):
            value = fmpq_poly()
            for k in range(len(coefficients)-1, j-1, -1):
                derivative = coefficients[k]
                for _ in range(i):
                    derivative = derivative.derivative()
                value = (value*b+derivative*comb(k, j)/factorial(i)) % a
            taylor[i, j] = value
    c = taylor[0, 2]
    gcd, _, inverse = a.xgcd(2*c)
    assert gcd == fmpq_poly([1])
    slope = (-taylor[1, 1]*inverse) % a

    def sheared(i, j):
        return sum((taylor[i-k, j+k]*comb(j+k, j)*(slope**k % a)
                    for k in range(i+1)), fmpq_poly()) % a

    assert all(not sheared(i, j) for i in range(4) for j in range(2) if i+2*j < 4)
    d, e = sheared(2, 1), sheared(4, 0)
    discriminant = d*d-4*c*e
    assert certified_order(slope) == 3
    assert certified_order(c) == 14
    assert certified_order(d) >= 14
    assert certified_order(discriminant) == 35
    # With y shifted by -d*x^2/(2*c), the weighted-degree-four
    # terms have valuations 14 and 21 on the two pure coefficients.


def main():
    soluble = 0
    for target, middle, rows in SOURCE["select_components"]():
        polynomial = outer_polynomial(rows)
        for first_sign, second_sign in product(SIGNS, repeat=2):
            verify_leading_coefficients(polynomial, first_sign, second_sign)
        first_digits = []
        for first_sign in SIGNS:
            COVER["boundary_parity"](rows, first_sign)
            verify_negative_second_residue(polynomial, first_sign)
            exceptional = (target, middle, first_sign) == (6, 1, 1)
            balls = verify_positive_boundary_dominance(polynomial, first_sign, exceptional)
            verify_positive_tail(polynomial, first_sign, balls)
            assert not refine_finite_chart(polynomial, first_sign, 3, 12)
            charts = refine_finite_chart(polynomial, first_sign, 1, 112)
            if exceptional:
                assert not charts
            else:
                assert charts
                verify_isolated_point(rows, NODE_CERTIFICATES[target, middle, first_sign], charts)
            first_digits.append({digit for digit, _, _ in charts})
        expected = {(4, -1): [{3}, {4}], (4, 1): [{4}, {3}],
                    (6, -1): [{1}, {2}], (6, 1): [{2}, set()]}
        assert first_digits == expected[target, middle]
        print(target, middle, "both odd excluded on the normalization",
              "isolated plane points by first digit", first_digits, flush=True)
        for first, second in product((1, 2, 5, 10), repeat=2):
            if first >= 5 and second >= 5:
                continue
            model = COVER["primitive"](COVER["model"](rows, -first, -second))
            witness = COVER["local_certificate"](model, PRIME, 3)
            assert witness, (target, middle, first, second)
            soluble += 1
            print(target, middle, first, second, "smooth local point", witness, flush=True)
    assert soluble == 48


if __name__ == "__main__":
    main()
