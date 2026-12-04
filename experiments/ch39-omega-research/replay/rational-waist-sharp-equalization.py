"""Certify sharp rational corrections for the published matched waist pair."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def scale(vector, scalar):
    return tuple(scalar*coordinate for coordinate in vector)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def cosine(half_tangent):
    return (1-half_tangent**2)/(1+half_tangent**2)


def sine(half_tangent):
    return 2*half_tangent/(1+half_tangent**2)


def angle_tangent(half_tangents):
    real, imaginary = F(1), F(0)
    for half_tangent in half_tangents:
        real, imaginary = real - imaginary*half_tangent, imaginary + real*half_tangent
    assert real > 0 and imaginary > 0
    return imaginary/real


def right_turn_path(base, tangent, norm_squared, coefficients):
    vertices = [base]
    for index, coefficient in enumerate(coefficients):
        start = vertices[-1]
        denom = 1 + norm_squared*coefficient**2
        overlap = (1-norm_squared*coefficient**2)/denom
        tangent_factor = 2*coefficient/denom
        target = add(scale(start, overlap), scale(tangent, tangent_factor))
        forward = add(scale(tangent, overlap), scale(start, -norm_squared*tangent_factor))
        assert dot(start, target) == overlap > 0
        assert dot(target, target) == 1
        assert dot(target, forward) == 0 and dot(forward, forward) == norm_squared
        tangent = scale(cross(target, forward), -1 if index == 0 else 1)
        vertices.append(target)
    return vertices


def verify_pi_boundary(spin):
    base = (F(1), F(0), F(0))
    first = (F(1, 4), F(1, 2), F(1, 2))
    second = (F(1, 5), F(2, 5), F(1, 5))
    for radical, angles in ((2, first), (5, second)):
        a, b, c = angles
        assert radical*(a*b+a*c+b*c) == 1
        assert a+b+c-radical*a*b*c > 0
    route_a = right_turn_path(base, (0, 1, 1), 2, first)
    route_b = right_turn_path(base, (0, 1, 2), 5, second)
    aligned_b = [(x, (60*y-11*z)/61, (11*y+60*z)/61) for x, y, z in route_b]
    endpoint = route_a[-1]
    assert endpoint == aligned_b[-1] == (F(-41, 81), F(64, 81), F(28, 81))
    for route in (route_a, aligned_b):
        for a, b, c in zip(route, route[1:], route[2:]):
            assert dot(a, c) == dot(a, b)*dot(b, c)

    toward_base = add(base, scale(endpoint, -dot(endpoint, base)))
    half = F(1, 2)
    parameter = dot(toward_base, toward_base)*half**2
    intermediate = scale(add(scale(endpoint, 1-parameter), scale(toward_base, 2*half)), 1/(1+parameter))
    assert dot(intermediate, intermediate) == 1
    closure = (endpoint, intermediate, base)
    factor = spin(closure)
    spin_a = spin((*route_a, *closure[1:]))
    spin_b = spin((*aligned_b, *closure[1:]))
    assert dot(spin_a, spin_a) == dot(factor, factor)*2*F(32, 9)**2
    assert dot(spin_b, spin_b) == dot(factor, factor)*5*F(20, 9)**2


def main():
    arithmetic = run_path(str(Path(__file__).with_name('rational-spin-two-squares.py')))
    product, conjugate = (arithmetic[key] for key in ('product', 'conjugate'))
    identity = (1, 0, 0, 0)

    def spin(vertices):
        result = identity
        for source, target in zip(vertices, vertices[1:]):
            factor = add(identity, product(conjugate((0, *target)), (0, *source)))
            assert dot(source, target) > 0
            result = product(factor, result)
        return result

    first, center, last = triple = F(1, 18), F(1, 21), F(11, 24)
    p, q = pair = F(1, 3), F(3, 14)
    assert angle_tangent(triple) == angle_tangent(pair) == F(23, 39)
    a = (cosine(first), 0, sine(first))
    b = (1, 0, 0)
    c = (cosine(center), sine(center), 0)
    d = (cosine(last)*c[0], cosine(last)*c[1], sine(last))
    endpoint_overlap = dot(a, d)
    assert endpoint_overlap == cosine(p)*cosine(q) == F(748, 1025)
    total_cosine = cosine(F(23, 39))
    in_plane = add(scale(a, cosine(p)-endpoint_overlap*cosine(q)),
                   scale(d, cosine(q)-endpoint_overlap*cosine(p)))
    joint = scale(add(in_plane, scale(cross(a, d), endpoint_overlap-total_cosine)),
                  1/(1-endpoint_overlap**2))
    assert dot(joint, joint) == 1 and dot(joint, a) == cosine(p) and dot(joint, d) == cosine(q)
    one_turn, two_turns = spin((a, joint, d, a)), spin((a, b, c, d, a))
    norm_product = dot(one_turn, one_turn)*dot(two_turns, two_turns)
    normalization = F(isqrt(norm_product.numerator), isqrt(norm_product.denominator))
    assert normalization**2 == norm_product
    relative = scale(product(conjugate(one_turn), two_turns), 1/normalization)
    assert relative == (F(220, 221), *scale(a, F(21, 221)))
    assert dot(relative[1:], a)/(1+relative[0]) == F(1, 21)

    p, q = F(1, 4), F(4, 21)
    angular = (0, 1, 0)
    u = add(scale(a, cosine(p)), scale(angular, sine(p)))
    v = add(scale(a, cosine(q)), scale(cross(a, angular), sine(q)))
    correction = spin((a, u, v, a))
    reverse = spin((a, v, u, a))
    assert reverse == conjugate(correction)
    assert dot(correction[1:], a)/correction[0] == F(1, 21)
    adjusted_one = product(one_turn, correction)
    adjusted_two = product(two_turns, reverse)
    ratio = adjusted_one[0]/adjusted_two[0]
    assert ratio > 0 and adjusted_one == scale(adjusted_two, ratio)
    verify_pi_boundary(spin)
    print('Certified sharp rational equality for the short pair and a common-endpoint norm obstruction at length pi.')


if __name__ == '__main__':
    main()
