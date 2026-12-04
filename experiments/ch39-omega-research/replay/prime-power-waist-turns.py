"""Check the axis classification and two-turn construction for seven odd primes."""

from itertools import product
from math import gcd, isqrt


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def directions(prime):
    shell = set()
    for x, y in product(range(-prime, prime+1), repeat=2):
        square = prime**2 - x*x - y*y
        if square >= 0:
            root = isqrt(square)
            if root*root == square:
                shell.update(((x, y, root), (x, y, -root)))
    return shell


def check_shell(prime, expected_count):
    shell = directions(prime)
    count = 0
    length_squared = prime**2
    for center in shell:
        acute = [(point, dot(point, center)) for point in shell]
        acute = [(point, overlap) for point, overlap in acute if 0 < overlap < length_squared]
        for (first, incoming), (third, outgoing) in product(acute, repeat=2):
            right = length_squared*dot(first, third) == incoming*outgoing
            axis = next((i for i, coordinate in enumerate(center) if abs(coordinate) == prime), None)
            projected_right = axis is not None and sum(first[i]*third[i] for i in range(3) if i != axis) == 0
            assert right == projected_right
            count += right
    assert count == expected_count

    x, y, z = next(point for point in shell if 0 < point[0] < prime)
    # Clear all four vertices to the same denominator p².
    a = (prime*x, -prime*z, prime*y)
    b = (prime**2, 0, 0)
    c = (prime*x, prime*y, prime*z)
    d = (x*x, x*y-prime*z, x*z+prime*y)
    scale_squared = prime**4
    overlap = prime**3*x
    assert all(dot(point, point) == scale_squared for point in (a, b, c, d))
    assert dot(a, b) == dot(b, c) == dot(c, d) == overlap
    assert scale_squared*dot(a, c) == scale_squared*dot(b, d) == overlap**2
    assert gcd(d[0], prime**2) == 1


if __name__ == '__main__':
    for prime, count in ((3, 144), (5, 192), (7, 288), (11, 432), (13, 480), (17, 624), (19, 720)):
        check_shell(prime, count)
    print('Certified acute waist corners and sharp shell witnesses for seven odd primes.')
