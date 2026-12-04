"""Verify rank bounds for the Jacobi curves of the three-edge returns."""

from fractions import Fraction as Q
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import fmpz


CASES = {
    Q(201696, 296225): (32, {7: 8, 13: 16}),
    Q(336, 1025): (8, {11: 16, 23: 24}),
    Q(561, 1025): (16, {7: 8, 19: 24}),
}

LONG_FIRST = Q(561, 1025)
ORIGINAL_THREE = Q(201696, 296225)
PAIRING_LOCAL_X = {
    2: 47067977985, 3: 47067974746, 5: 4925, 11: 753222810413040,
    17: 89590, 41: 87749297078, 191: 260182492, 233: 198050,
    2137: 67557, 94529: 47071262970,
}


def verify_second_rank_direction():
    a, b = LONG_FIRST.numerator, LONG_FIRST.denominator
    r = b*b-a*a
    x, y = Q(18132250, 529), Q(-1902199950750, 12167)
    assert y*y == x*(x-b*b)*(x-r)

    def has_class(value, representative):
        square = value / representative
        return (isqrt(square.numerator)**2 == square.numerator
                and isqrt(square.denominator)**2 == square.denominator)

    torsion_x, torsion_y = b*(b+a), a*b*(b+a)
    assert torsion_y**2 == torsion_x*(torsion_x-b*b)*(torsion_x-r)
    slope = (3*torsion_x**2 - 2*(b*b+r)*torsion_x + b*b*r)/(2*Q(torsion_y))
    assert slope**2 + b*b+r - 2*torsion_x == b*b
    # The order-four point x=b(b+a) and the two-torsion point x=0
    # have the following first coordinates in the Kummer image.
    at_zero = 2*13*29*61
    at_four_torsion = 2*13*41*61
    assert has_class(Q(b*b*r), at_zero)
    assert has_class(Q(b*(b+a)), at_four_torsion)
    assert has_class(Q(at_zero*at_four_torsion), 29*41)
    # The witness in class (1,-1,-1) has first coordinate one. The
    # new point introduces prime 5, absent from those first coordinates.
    assert has_class(x, prod((2, 5, 29, 41, 61)))


def verify_rank_one_pairing(classes, primes, descent):
    a, b = ORIGINAL_THREE.numerator, ORIGINAL_THREE.denominator
    roots = 0, b*b, b*b-a*a
    left, right = (9553, 123), (1, 66)
    assert left in classes and right in classes
    alpha = (*left, prod(left))
    beta = (*right, prod(right))
    conics = ((1, 2, 344564, 8404, 41),
              (0, 2, 965263, 65388, 287),
              (0, 1, 7225, 57800, 1))
    for j, k, u, v, t in conics:
        assert alpha[j]*u*u - alpha[k]*v*v + (roots[j]-roots[k])*t*t == 0
        assert gcd(u, v, t) == 1

    def valuation(integer, prime):
        assert integer
        result = 0
        while integer % prime == 0:
            integer //= prime
            result += 1
        return result

    def padic_root(value, prime, precision):
        order = valuation(value.numerator, prime)-valuation(value.denominator, prime)
        assert order >= 0 and order % 2 == 0
        unit = value / prime**order
        modulus = prime**precision
        representative = unit.numerator*pow(unit.denominator, -1, modulus) % modulus
        if prime == 2:
            root = descent["square_root_at_two"](representative, precision)
        else:
            low = int(fmpz(representative).sqrtmod(prime))
            root = descent["lift_odd_root"](min(low, prime-low), representative,
                                            prime, precision)
        root *= prime**(order//2)
        assert (root**2-value).numerator % modulus == 0
        return root

    assert tuple(PAIRING_LOCAL_X) == primes
    negatives = []
    for prime, x in PAIRING_LOCAL_X.items():
        squares = tuple(Q(x-root, coefficient) for root, coefficient in zip(roots, alpha))
        assert all(descent["square_class"](square, prime) == 0 for square in squares)
        exponent = max(0, *(valuation(v.denominator, prime)//2 for v in squares))
        t = prime**exponent
        coords = [padic_root(square*t*t, prime, 20) for square in squares]
        forms = [
            alpha[j]*u*coords[j] - alpha[k]*v*coords[k] + (roots[j]-roots[k])*w*t
            for j, k, u, v, w in conics
        ]
        values = descent["certified_square_classes"](forms, prime, 19 if prime == 2 else 20)
        other = [descent["square_class"](coefficient, prime) for coefficient in beta]
        if sum(descent["hilbert_bit"](i, j, prime) for i, j in zip(values, other)) % 2:
            negatives.append(prime)
    assert negatives == [2]
    print("original three-leg curve: nontrivial Cassels pairing with negative factor only at 2")


def verify(start, end, incoming, t, q, dot, cross, circle):
    c, s = circle(t)
    along_start, along_departure = dot(start, end), dot(cross(start, incoming), end)
    ell = -s*along_start + c*along_departure
    k = c*along_start + s*along_departure
    delta = abs(dot(incoming, end))
    numerator, denominator = delta.numerator, delta.denominator
    radius = denominator**2 - numerator**2
    assert ell*ell + k*k == 1 - delta*delta
    assert q*q + ell*ell == 1
    x = (denominator*ell)**2
    y = denominator**3 * ell*q*k
    roots = (0, denominator**2, radius)
    assert y*y == x * (x-roots[1]) * (x-roots[2]) and y != 0
    for prime, expected in CASES[delta][1].items():
        assert numerator * denominator * radius % prime
        points = 1
        for residue in range(prime):
            value = residue * (residue-roots[1]) * (residue-roots[2]) % prime
            if value == 0:
                points += 1
            elif pow(value, (prime-1)//2, prime) == 1:
                points += 2
        assert points == expected
    assert gcd(*CASES[delta][1].values()) == 8
    slope = (3*x*x-2*(roots[1]+roots[2])*x+roots[1]*roots[2])/(2*y)
    assert slope*slope + roots[1] + roots[2] - 2*x not in roots
    return delta


if __name__ == "__main__":
    here = Path(__file__).parent
    model = run_path(str(here / "waist-three-five-fixed-scan.py"))
    descent = run_path(str(here / "waist-reflected-jacobi-descent.py"))
    geometry = run_path(str(here / "waist-four-four-direct-scan.py"))["geometry"]
    exact = run_path(str(here / "waist-right-loop-correction.py"))
    dot, cross, circle = (exact[key] for key in ("dot", "cross", "cosine_sine"))
    witnessed = set()
    for order, mounting, angle, orientation, cosine in model["CASES"]:
        start, end, (u3, u1) = geometry(order, mounting, exact)
        witnessed.add(verify(start, end, u3, Q(35, 86), Q(2784, 3145), dot, cross, circle))
        witnessed.add(verify(start, end, u1, orientation*angle, cosine, dot, cross, circle))
    assert witnessed == CASES.keys()
    for delta, (size, _) in CASES.items():
        classes, primes = descent["selmer_classes"](delta.numerator, delta.denominator)
        assert (1, -1) in classes and len(classes) == size
        lower, upper = 1, size.bit_length()-3
        if delta == LONG_FIRST:
            verify_second_rank_direction()
            lower = 2
        if delta == ORIGINAL_THREE:
            verify_rank_one_pairing(classes, primes, descent)
            upper -= 2
        assert lower == upper
        print(f"{delta}: certified rank {lower}")
