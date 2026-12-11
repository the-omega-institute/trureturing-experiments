"""Exact Gaussian square-class and rank certificates for the octant twist."""

from fractions import Fraction
from itertools import product

ONE = (1, 0)
ZERO = (0, 0)
I = (0, 1)
PRIMES = ((1, 1), (3, 0), (2, 1), (2, -1), (3, 2), (3, -2))


def add(left, right):
    return left[0] + right[0], left[1] + right[1]


def neg(value):
    return -value[0], -value[1]


def sub(left, right):
    return left[0] - right[0], left[1] - right[1]


def mul(left, right):
    a, b = left
    c, d = right
    return a * c - b * d, a * d + b * c


def norm(value):
    return value[0]**2 + value[1]**2


def divmod_gauss(value, divisor):
    a, b = value
    c, d = divisor
    divisor_norm = norm(divisor)
    quotient = (a*c + b*d) // divisor_norm, (b*c - a*d) // divisor_norm
    return quotient, sub(value, mul(quotient, divisor))


def gaussian_power(base, exponent):
    result = ONE
    for _ in range(exponent):
        result = mul(result, base)
    return result


class LocalClasses:
    def __init__(self, prime):
        self.prime = prime
        residue_size = norm(prime)
        if prime == (3, 0):
            self.digits = list(product(range(3), repeat=2))
        else:
            self.digits = [(a, 0) for a in range(residue_size)]
        # Hensel's criterion: an element 1 + v with valuation v exceeding
        # twice the valuation of 2 is a local square.
        self.precision = 5 if residue_size == 2 else 1
        self.modulus = gaussian_power(prime, self.precision)
        units = [self.reduce(value) for value in self.residues(self.precision) if self.is_unit(value)]
        unit_squares = {self.reduce(mul(value, value)) for value in units}
        self.unit_class = {
            value: min(self.reduce(mul(value, square)) for square in unit_squares)
            for value in units
        }
        self.identity = self.of(ONE)

    def residues(self, precision):
        residues = [ZERO]
        place = ONE
        for _ in range(precision):
            residues = [add(value, mul(digit, place)) for value in residues for digit in self.digits]
            place = mul(place, self.prime)
        return residues

    def reduce(self, value):
        return divmod_gauss(value, self.modulus)[1]

    def is_unit(self, value):
        return divmod_gauss(value, self.prime)[1] != ZERO

    def of(self, value):
        assert value != ZERO
        parity = 0
        while True:
            quotient, remainder = divmod_gauss(value, self.prime)
            if remainder != ZERO:
                return parity, self.unit_class[self.reduce(value)]
            parity ^= 1
            value = quotient

    def torsion_image(self, roots, index):
        values = [sub(roots[index], other) for other in roots]
        product_of_differences = ONE
        for j, value in enumerate(values):
            if j != index:
                product_of_differences = mul(product_of_differences, value)
        values[index] = product_of_differences
        return tuple(self.of(value) for value in values[:2])

    def curve_image(self, roots, witnesses, expected_size):
        images = {(self.identity, self.identity)}
        for index in range(len(roots)):
            images.add(self.torsion_image(roots, index))
        for numerator in witnesses:
            values = [sub(numerator, root) for root in roots]
            assert ZERO not in values
            rhs = mul(values[0], mul(values[1], values[2]))
            assert self.of(rhs) == self.identity, (self.prime, numerator)
            images.add(tuple(self.of(value) for value in values[:2]))
        assert len(images) == expected_size, (self.prime, images)
        return images


def torsion_roots():
    scale = (-96, 12)
    # The three remaining roots of the quartic after moving lambda=i to infinity.
    # The differences lambda-i have numerators (-4i), (-1-i), (-3-3i)
    # with common denominator 2.
    differences = ((0, -4), (-1, -1), (-3, -3))
    roots = []
    for value in differences:
        root, remainder = divmod_gauss(mul((2, 0), scale), value)
        assert remainder == ZERO
        roots.append(root)
    return roots


DYADIC_WITNESSES = (
    (-1, 4), (-6, -10), (-6, -6), (2, -18), (2, -14), (-2, -16),
    (20, -20), (28, 4), (28, 36), (20, 12), (-84, 44), (-60, 68),
)
INERT_WITNESSES = ((1, 1), (0, 3))
LOCAL_TESTS = (
    ((1, 1), DYADIC_WITNESSES, 16, 1024),
    ((3, 0), INERT_WITNESSES, 4, 256),
    ((2, 1), (), 4, 64),
    ((2, -1), (), 4, 16),
    ((3, 2), (), 4, 8),
    ((3, -2), (), 4, 8),
)


def global_candidates(roots):
    # At an odd prime of good reduction, every Kummer coordinate has
    # even valuation. Verify that the listed primes cover all root
    # differences, and include the single prime above 2.
    for index, root in enumerate(roots):
        for other in roots[index+1:]:
            difference = sub(root, other)
            for prime in PRIMES:
                while True:
                    quotient, remainder = divmod_gauss(difference, prime)
                    if remainder != ZERO:
                        break
                    difference = quotient
            assert norm(difference) == 1

    products = [ONE]
    for generator in (I, *PRIMES):
        products += [mul(generator, value) for value in products]
    assert len(set(products)) == 128
    candidates = set(product(products, repeat=2))
    for prime, witnesses, image_size, candidate_count in LOCAL_TESTS:
        local = LocalClasses(prime)
        images = local.curve_image(roots, witnesses, image_size)
        signatures = {value: local.of(value) for value in products}
        candidates = {
            (first, second) for first, second in candidates
            if (signatures[first], signatures[second]) in images
        }
        assert len(candidates) == candidate_count, (prime, len(candidates))
        print(f"Prime {prime}: {image_size} local classes, {len(candidates)} global pairs remain")
    return candidates


def verify_gaussian_factors():
    modulus = 8
    bases = (((1, 1),), ((2, 1), (2, -1)), ((3, 2), (3, -2)))
    options = [
        [square_class for base in column for square_class in (base, mul(I, base))]
        for column in bases
    ]

    def reduce(value):
        return value[0] % modulus, value[1] % modulus

    residues = list(product(range(modulus), repeat=2))
    squares = {reduce(mul(value, value)) for value in residues}
    support = [
        {delta: {reduce(mul(delta, square)) for square in squares} for delta in column}
        for column in options
    ]
    survivors = set()
    for p, q in residues:
        if p % 2 == q % 2 == 0:
            continue
        forms = ((q, p), (p + q, p), (p + 2*q, p + q))
        choices = [
            [delta for delta, allowed in column.items() if reduce(value) in allowed]
            for value, column in zip(forms, support)
        ]
        for triple in product(*choices):
            survivors.add((p, q, triple))
    expected = ((1, 1), (2, 1), (3, 2))
    assert survivors == {(1, 1, expected), (7, 7, expected)}
    print(f"Modulo 8: one Gaussian triple {expected}, with slopes represented by (1,1) and (7,7)")


def count_split_primes(roots):
    for prime, embeddings in (
        (17, ((4, 20), (13, 12))),
        (61, ((11, 60), (50, 60))),
    ):
        squares = {value*value % prime for value in range(1, prime)}
        for image_i, expected_count in embeddings:
            assert (image_i**2 + 1) % prime == 0
            reduced_roots = [(a + b*image_i) % prime for a, b in roots]
            assert len(set(reduced_roots)) == 3
            count = 1
            for x in range(prime):
                first, second, third = (x - root for root in reduced_roots)
                value = first * second * third % prime
                if value == 0:
                    count += 1
                elif value in squares:
                    count += 2
            assert count == expected_count
            print(f"Modulo {prime} at i={image_i}: {count} points")


def divide(left, right):
    numerator = mul(left, (right[0], -right[1]))
    denominator = norm(right)
    return tuple(Fraction(component, denominator) for component in numerator)


def verify_point(roots):
    x0, y0 = (-54, -42), (-192, -756)
    first, second, third = roots
    value = mul(sub(x0, first), mul(sub(x0, second), sub(x0, third)))
    assert mul(y0, y0) == value
    assert add(I, divide((-96, 12), x0)) == ONE

    derivative = add(
        mul(sub(x0, second), sub(x0, third)),
        add(mul(sub(x0, first), sub(x0, third)), mul(sub(x0, first), sub(x0, second))),
    )
    tangent = divide(derivative, mul((2, 0), y0))
    root_sum = add(first, add(second, third))
    x2 = sub(add(mul(tangent, tangent), root_sum), mul((2, 0), x0))
    y2 = sub(mul(tangent, sub(x0, x2)), y0)
    assert (x2, y2) == ((-7, -48), (8, 63))
    print("P0 lies on the curve, lambda(P0)=1, and 2P0=(-7-48i,8+63i)")


def main():
    verify_gaussian_factors()
    roots = torsion_roots()
    assert len(global_candidates(roots)) == 8
    count_split_primes(roots)
    verify_point(roots)
    print("All rank and coset prerequisites verified")


if __name__ == "__main__":
    main()
