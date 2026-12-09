#!/usr/bin/env python3
"""Exact local tests and elliptic models for equal opposite-control kernels."""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path


CASES = (
    ((820, 748, 205), (3445, 8, 25, 3, 14)),
    ((138925, 216172, 157300), (812005, 35, 86, 29, 48)),
    ((1445, 1496, 605), (5945, 2, 5, 1, 3)),
)
RATIONAL_REPRESENTATIVES = (
    (
        (205, 5823169190304971286168696640755953549768681,
         21661632605009816169263474667354709415176800),
        (3445, 8, 25), (6805, -117211, 620020), (192234445, 9578748, 23420815),
    ),
    (
        (181645, -18722957241470315, 206687763917336031), (812005, 35, 86),
        (1872146845, 3671158996155437765, 20746875508762914111),
        (703999528405, -25690, 82549),
    ),
    (
        (5, 6524617, 18700500), (122, 4683, 27235), (377, 178, 735), (533, -40, 187),
        (5945, 2, 5), (145058, -935, 3013), (229970, 408849, 992035), (325130, -2573, 160675),
    ),
)
LOCAL_KERNELS = (
    (205, 3445, 6805, 192234445),
    (85, 181645, 812005, 329433565, 1735254685, 1872146845, 703999528405, 4000777807765),
    (5, 122, 377, 533, 5945, 145058, 229970, 325130),
)


def prime_factors(value):
    factors = []
    divisor = 2
    while divisor * divisor <= value:
        if value % divisor == 0:
            factors.append(divisor)
            while value % divisor == 0:
                value //= divisor
        divisor += 1 if divisor == 2 else 2
    if value > 1:
        factors.append(value)
    return tuple(factors)


def readings(coefficients, x, y):
    a, b, c = coefficients
    return a*x*x - b*x*y + c*y*y, c*x*x + b*x*y + a*y*y


def projective_representatives(prime, exponent):
    modulus = prime**exponent
    yield from ((x, 1) for x in range(modulus))
    yield from ((1, y) for y in range(0, modulus, prime))


def modular_sieve(coefficients, candidates, prime, exponent):
    modulus = prime**exponent
    squares = {x*x % modulus for x in range(modulus)}
    values = {tuple(value % modulus for value in readings(coefficients, x, y))
              for x, y in projective_representatives(prime, exponent)}
    survivors = set()
    for kernel in candidates:
        scaled_squares = {kernel*square % modulus for square in squares}
        if any(left in scaled_squares and right in scaled_squares for left, right in values):
            survivors.add(kernel)
    return survivors


def valuation_unit(integer, prime):
    valuation = 0
    while integer % prime == 0:
        valuation += 1
        integer //= prime
    return valuation, integer


def is_local_square(value, kernel, prime):
    value_order, value_unit = valuation_unit(value, prime)
    kernel_order, kernel_unit = valuation_unit(kernel, prime)
    if (value_order - kernel_order) % 2:
        return False
    unit = value_unit * kernel_unit
    return unit % 8 == 1 if prime == 2 else pow(unit, (prime-1)//2, prime) == 1


def can_lift(value, kernel, prime, precision):
    order, _ = valuation_unit(value, prime)
    if order >= precision:
        return True
    kernel_order, _ = valuation_unit(kernel, prime)
    if (order - kernel_order) % 2:
        return False
    return (prime == 2 and precision - order < 3) or is_local_square(value, kernel, prime)


def local_witness(coefficients, kernel, prime):
    # Both forms are positive definite, so every primitive integer pair gives nonzero readings.
    candidates = projective_representatives(prime, 1)
    for precision in range(1, 9):
        undecided = []
        for x, y in candidates:
            values = readings(coefficients, x, y)
            if all(is_local_square(value, kernel, prime) for value in values):
                return x, y
            if all(can_lift(value, kernel, prime, precision) for value in values):
                undecided.append((x, y))
        if not undecided:
            return None
        modulus = prime**precision
        candidates = ((x+lift*modulus, 1) if y == 1 else (1, y+lift*modulus)
                      for x, y in undecided for lift in range(prime))
    raise AssertionError((coefficients, kernel, prime, "precision exhausted"))


def verify_elliptic_model(coefficients, witness):
    a, b, c = coefficients
    kernel, x, y, u, v = witness
    assert readings(coefficients, x, y) == (kernel*u*u, kernel*v*v)
    discriminant = b*b - 4*a*c
    middle = 2*b*b + 4*(a*a+c*c)
    sum_squared = (a+c)**2
    norm = (a-c)**2 + b*b
    difference = sum_squared - norm
    leg = isqrt(difference)
    assert difference == -discriminant == leg*leg
    assert middle + 2*discriminant == 4*norm
    assert middle - 2*discriminant == 4*sum_squared
    assert isqrt(norm)**2 != norm
    # The point with x = S(S+L), y = LS(S+L) doubles to (S²,0).
    s = a+c
    point_x = s*(s+leg)
    point_y = leg*point_x
    assert point_y**2 == point_x*(point_x-norm)*(point_x-sum_squared)
    slope_numerator = 3*point_x**2 - 2*(norm+sum_squared)*point_x + norm*sum_squared
    slope_denominator = 2*point_y
    assert slope_numerator**2 == (2*point_x-norm)*slope_denominator**2
    assert slope_numerator*(point_x-sum_squared) == point_y*slope_denominator
    return norm, sum_squared, leg


def multiply_square_classes(left, right):
    return left*right // gcd(left, right)**2


def rational_classes(coefficients, representatives):
    base = representatives[0][0]
    subgroup = {1}
    for kernel, x, y in representatives:
        assert gcd(x, y) == 1
        assert x != 0 and y > 0 and x*x + 2*abs(x)*y < y*y
        for value in readings(coefficients, x, y):
            assert value % kernel == 0
            assert isqrt(value//kernel)**2 == value//kernel
        generator = multiply_square_classes(base, kernel)
        subgroup |= {multiply_square_classes(element, generator) for element in subgroup}
    return {multiply_square_classes(base, element) for element in subgroup}


def middle_rational_classes(norm, sum_squared, leg, base_kernel):
    # The Jacobian is exactly the original three-leg Jacobi curve.
    here = Path(__file__).resolve().parent
    jacobi = run_path(str(here / "waist-three-edge-base-ranks.py"))
    descent = run_path(str(here / "waist-reflected-jacobi-descent.py"))
    s = isqrt(sum_squared)
    assert Fraction(leg, s) == jacobi["ORIGINAL_THREE"]
    assert s*s - leg*leg == norm
    selmer, primes = descent["selmer_classes"](leg, s)
    assert len(selmer) == 32
    jacobi["verify_rank_one_pairing"](selmer, primes, descent)

    # The pairing forces rank at most one, so the full Kummer image
    # has dimension at most three. Two independent first coordinates
    # come from the order-two and order-four torsion points.
    at_zero = norm
    at_four_torsion = 20414761
    assert prod(prime_factors(at_zero)) == at_zero
    assert prod(prime_factors(at_four_torsion)) == at_four_torsion
    assert at_zero != at_four_torsion and min(at_zero, at_four_torsion) > 1
    assert s*(s+leg) == 85**2 * at_four_torsion

    # The existing three-leg witness supplies the third independent
    # class, with first two Kummer coordinates (1,-1).
    x = Fraction(5098555, 37)**2
    y = Fraction(-306701072345712844800, 50653)
    assert y*y == x*(x-sum_squared)*(x-norm)
    assert x-sum_squared == -Fraction(9702240, 37)**2
    assert y != 0
    first_coordinates = {1, at_zero, at_four_torsion,
                         multiply_square_classes(at_zero, at_four_torsion)}
    return {multiply_square_classes(base_kernel, coordinate) for coordinate in first_coordinates}


def main():
    for index, (coefficients, witness) in enumerate(CASES):
        norm, sum_squared, leg = verify_elliptic_model(coefficients, witness)
        resultant = sum_squared * norm
        support = prime_factors(resultant)
        candidates = {prod(selected) for selected in product(*((1, p) for p in support))}
        for prime, exponent in ((2, 3), (3, 1), (7, 1), (11, 1), (17, 1)):
            candidates = modular_sieve(coefficients, candidates, prime, exponent)
        bad_primes = prime_factors(2*resultant*leg)
        print(coefficients, "resultant support", support, "elliptic roots", (0, norm, sum_squared))
        survivors = []
        for kernel in sorted(candidates):
            witnesses = []
            for prime in bad_primes:
                witness_pair = local_witness(coefficients, kernel, prime)
                if witness_pair is None:
                    print(" kernel", kernel, "excluded at", prime)
                    break
                witnesses.append((prime, *witness_pair))
            else:
                print(" kernel", kernel, "local witnesses", witnesses)
                survivors.append(kernel)
        assert tuple(survivors) == LOCAL_KERNELS[index]
        realised = rational_classes(coefficients, RATIONAL_REPRESENTATIVES[index])
        print(" everywhere locally soluble", survivors)
        print(" strictly acute rational controls", RATIONAL_REPRESENTATIVES[index])
        print(" realised over Q by the isogeny coset", sorted(realised))
        assert realised <= set(survivors)
        assert len(realised) == (4, 4, 8)[index]
        if index == 1:
            base_kernel = RATIONAL_REPRESENTATIVES[index][0][0]
            assert middle_rational_classes(norm, sum_squared, leg, base_kernel) == realised
            print(" locally soluble but no Q-point", sorted(set(survivors) - realised))
        else:
            assert realised == set(survivors)


if __name__ == "__main__":
    main()
