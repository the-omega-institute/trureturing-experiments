"""Check the elliptic Chabauty witnesses for the rank-one octant curve."""

from fractions import Fraction
from math import isqrt

from replay import I, ONE, ZERO, add, divide, mul, norm, sub, torsion_roots


P0 = ((-54, -42), (-192, -756))
LAMBDA_NUMERATOR = (-96, 12)


def curve_group(roots, reduce, inverse):
    root_sum = add(roots[0], add(roots[1], roots[2]))
    linear = add(mul(roots[0], roots[1]), add(mul(roots[0], roots[2]), mul(roots[1], roots[2])))

    def plus(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 != x2:
            slope = mul(sub(y2, y1), inverse(sub(x2, x1)))
        elif reduce(add(y1, y2)) == ZERO:
            return None
        else:
            assert y1 == y2
            derivative = add(mul((3, 0), mul(x1, x1)), sub(linear, mul((2, 0), mul(root_sum, x1))))
            slope = mul(derivative, inverse(mul((2, 0), y1)))
        x3 = reduce(sub(add(mul(slope, slope), root_sum), add(x1, x2)))
        return x3, reduce(sub(mul(slope, sub(x1, x3)), y1))

    return plus


def times(plus, point, scalar):
    result = None
    while scalar:
        if scalar % 2:
            result = plus(result, point)
        point = plus(point, point)
        scalar //= 2
    return result


def split_group(prime, image_i):
    def reduce(value):
        return (value[0] + image_i*value[1]) % prime, 0

    def inverse(value):
        return pow(reduce(value)[0], -1, prime), 0

    roots = [reduce(root) for root in torsion_roots()]
    point = tuple(reduce(coord) for coord in P0)
    return curve_group(roots, reduce, inverse), point, reduce, inverse


def verify_residue_disks():
    values = []
    prime = 61
    for image_i in (11, 50):
        plus, point, reduce, inverse = split_group(prime, image_i)
        residues = []
        multiple = None
        for index in range(30):
            if multiple is None:
                assert index == 0
                value = reduce(I)
            elif multiple[0] == ZERO:
                value = None
            else:
                value = reduce(add(I, mul(LAMBDA_NUMERATOR, inverse(multiple[0]))))
            residues.append(value)
            multiple = plus(multiple, point)
        assert multiple is None
        values.append(residues)
    matches = [index for index, (left, right) in enumerate(zip(*values)) if left == right]
    assert matches == [1, 29]
    print("At the two embeddings above 61, only indices 1 and 29 have matching slopes")


def verify_odd_saturation():
    for divisor, image_i in ((3, 13), (5, 4)):
        plus, point, _, _ = split_group(17, image_i)
        assert times(plus, point, 4) is not None
        print(f"At 17, the order of the reduction is divisible by {divisor}")

    prime = 151
    assert prime % 4 == 3

    def reduce(value):
        return value[0] % prime, value[1] % prime

    def inverse(value):
        inverse_norm = pow(norm(value) % prime, -1, prime)
        return reduce(mul((inverse_norm, 0), (value[0], -value[1])))

    roots = [reduce(root) for root in torsion_roots()]
    assert len(set(roots)) == 3
    squares = {
        reduce(mul((a, b), (a, b)))
        for a in range(prime) for b in range(prime)
    }
    squares.remove(ZERO)
    order = 1
    for a in range(prime):
        for b in range(prime):
            x = a, b
            f = reduce(mul(sub(x, roots[0]), mul(sub(x, roots[1]), sub(x, roots[2]))))
            if f == ZERO:
                order += 1
            elif f in squares:
                order += 2
    assert order == 22692 == 61 * 372
    plus = curve_group(roots, reduce, inverse)
    assert times(plus, tuple(reduce(coord) for coord in P0), 372) is not None
    print("At the inert prime 151, the order of the reduction is divisible by 61")


def verify_two_saturation():
    def is_square(value):
        def sqrt(rational):
            if rational < 0:
                return None
            numerator, denominator = isqrt(rational.numerator), isqrt(rational.denominator)
            if numerator**2 == rational.numerator and denominator**2 == rational.denominator:
                return Fraction(numerator, denominator)
            return None

        a, b = value
        root_norm = sqrt(Fraction(norm(value)))
        if root_norm is None:
            return False
        return sqrt((root_norm + a)/2) is not None and sqrt((root_norm - a)/2) is not None

    roots = torsion_roots()
    plus = curve_group(roots, lambda value: value, lambda value: divide(ONE, value))
    for torsion in (None, *((root, ZERO) for root in roots)):
        x, _ = plus(P0, torsion)
        assert any(not is_square(sub(x, root)) for root in roots)
    print("Every translate of P0 by a two-torsion point has a nonsquare Kummer coordinate")


def verify_first_coefficient():
    roots = torsion_roots()
    plus = curve_group(roots, lambda value: value, lambda value: divide(ONE, value))
    x31, _ = times(plus, P0, 31)
    _, imag = add(I, divide(LAMBDA_NUMERATOR, x31))
    modulus = 61**2
    residue = imag.numerator * pow(imag.denominator, -1, modulus) % modulus
    assert residue == 61 * 14
    print("Imaginary part of lambda(31 P0) modulo 61^2:", residue)


if __name__ == "__main__":
    verify_two_saturation()
    verify_odd_saturation()
    verify_residue_disks()
    verify_first_coefficient()
