"""Replay the pinned rational waist match and its nontorsion certificate."""

from fractions import Fraction as Q
from math import isqrt

from flint import acb, arb, ctx
from sympy import Poly, symbols


def cosine(t):
    return (1-t*t)/(1+t*t)


def sine(t):
    return 2*t/(1+t*t)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def cross(left, right):
    a, b, c = left
    x, y, z = right
    return b*z-c*y, c*x-a*z, a*y-b*x


def triangle_spin(a, b, c):
    return 1+dot(a, b)+dot(b, c)+dot(c, a), dot(a, cross(b, c))


def multiply_spin(left, right):
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c


def tangent_trace(spin):
    real, imaginary = spin
    return (4*real**2/(real**2+imaginary**2)-1)/3


def comparison_joint(start, target, first, second, overlap, total_cosine, sign):
    return tuple(((first-overlap*second)*a + (second-overlap*first)*b
                  + sign*(overlap-total_cosine)*c)/(1-overlap**2)
                 for a, b, c in zip(start, target, cross(start, target)))


def certify_neighborhood(start, first_joint, second_joint, k, u, v, m):
    def as_ball(value):
        value = Q(value)
        return arb(value.numerator)/value.denominator

    ctx.prec = 120
    start, first_joint, second_joint = (tuple(map(as_ball, point))
                                         for point in (start, first_joint, second_joint))
    k, u, v, m = map(as_ball, (k, u, v, m))
    radius = arb(1)/1000
    edge = arb(11)/24-radius
    half_middle_tangent = arb(1)/21
    premidpoint_cosine = (start[0]-start[2]*half_middle_tangent)/(1+half_middle_tangent**2).sqrt()
    for cell in range(32):
        left = edge+radius*cell/16
        t = left.union(left+radius/16)
        target = (second_joint[0]*cosine(t), second_joint[1]*cosine(t), sine(t))
        h, total = dot(start, target), cosine((m+t)/(1-m*t))
        assert 0 < total < h < (1+total)/2
        plus = ((1+k)*(1+u+2*v*t+(1-u)*t*t)).sqrt()*(1-m*t)/(1+t*t)
        minus = -((1+k)*(1-u-2*v*t+(1+u)*t*t)).sqrt()*(m+t)/(1+t*t)
        first, second = (plus+minus)/2, (plus-minus)/2
        assert 0 < first < second < 1
        assert second < premidpoint_cosine
        folded = multiply_spin(triangle_spin(start, first_joint, second_joint),
                               triangle_spin(start, second_joint, target))
        for sign in (1, -1):
            joint = comparison_joint(start, target, first, second, h, total, sign)
            assert abs(dot(cross(start, first_joint), joint)) > arb("0.03")
            assert abs(dot(cross(second_joint, target), joint)) > arb("0.24")
            comparison = triangle_spin(start, joint, target)
            relative = multiply_spin(folded, (comparison[0], -comparison[1]))
            assert abs(relative[1])/(relative[0]**2+relative[1]**2).sqrt() > arb("0.047")
            rho_two, rho_three = comparison[1]/comparison[0], folded[1]/folded[0]
            trace_gap = 4*(rho_two**2-rho_three**2)/(3*(1+rho_two**2)*(1+rho_three**2))
            assert trace_gap > arb("0.0059")


def certify_phase_gaps():
    ordinate = acb.zeta_zero(1).imag
    assert Q(2261, 2249) == Q(7*17*19, 13*173)
    assert Q(3757, 3325) == Q(13*17**2, 5**2*7*19)
    intermediate = (arb(2261)/2249).log()
    reset = (arb(3757)/3325).log()
    assert 2*abs((ordinate*intermediate/2).sin()) > arb("0.0752")
    assert 2*abs((ordinate*reset/2).sin()) > arb("1.5199")
    assert acb.zeta_zero(77).imag*intermediate < arb.pi()/3
    shared = acb.zeta_zero(78).imag
    assert 2*abs((shared*intermediate/2).sin()) > arb("1.0004")
    assert 2*abs((shared*reset/2).sin()) > arb("1.0317")


def reduce(value, modulus):
    value = Q(value)
    return value.numerator*pow(value.denominator, -1, modulus) % modulus


def add(left, right, coefficient, modulus):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y+v) % modulus == 0:
        return None
    if left == right:
        linear, quadratic = coefficient[:2]
        slope = (3*x*x+2*linear*x+quadratic)*pow(2*y, -1, modulus) % modulus
    else:
        slope = (v-y)*pow(u-x, -1, modulus) % modulus
    coordinate = (slope*slope-coefficient[0]-x-u) % modulus
    return coordinate, (slope*(x-coordinate)-y) % modulus


def certify_torsion(curve, point):
    for prime, expected, discriminant in ((11, (10, 8, 2), 4), (19, (15, 1, 6), 11)):
        coefficient = tuple(reduce(value, prime) for value in curve)
        assert coefficient == expected
        a, b, c = coefficient
        assert (a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c) % prime == discriminant
    count = sum(y*y % 11 == (x**3+10*x*x+8*x+2) % 11
                for x in range(11) for y in range(11))
    assert 1+count == 8
    current = None
    reduced = tuple(reduce(value, 19) for value in point)
    assert reduced == (15, 11)
    for index in range(1, 13):
        current = add(current, reduced, (15, 1, 6), 19)
        assert (current is None) == (index == 12)


def add_rational(left, right, curve):
    x, y = left
    u, v = right
    if left == right:
        slope = (3*x*x+2*curve[0]*x+curve[1])/(2*y)
    else:
        slope = (v-y)/(u-x)
    coordinate = slope*slope-curve[0]-x-u
    return coordinate, slope*(x-coordinate)-y


def rational_square_root(value):
    value = Q(value)
    top, bottom = value.as_integer_ratio()
    root = Q(isqrt(top), isqrt(bottom))
    assert root**2 == value
    return root


def main():
    alpha, beta, gamma = Q(1, 18), Q(1, 21), Q(11, 24)
    a, b = cosine(alpha), cosine(beta)
    k = a*b-sine(alpha)*sine(beta)
    u = a*b+sine(alpha)*sine(beta)
    v = 2*sine(alpha)+sine(alpha)*b+a*sine(beta)
    assert (k, u, v) == (Q(416, 425), Q(71816, 71825), Q(471, 1105))
    t = symbols("t")
    plus = 1+u+2*v*t+(1-u)*t*t
    minus = 1-u-2*v*t+(1+u)*t*t
    assert (1+k)*plus.subs(t, gamma) == Q(87, 40)**2
    assert (1+k)*minus.subs(t, gamma) == Q(29, 120)**2
    e, d, c, b4, a4 = [Q(coef) for coef in reversed(Poly(plus*minus, t).all_coeffs())]
    q = Q(1137, 71825)
    assert q*q == e
    assert Q(10991, 5525)*Q(87, 5525)/(1+k) == q
    y = -Q(87, 40)*Q(29, 120)/(1+k)
    assert y*y == e+d*gamma+c*gamma**2+b4*gamma**3+a4*gamma**4
    x = (2*q*(y+q)+d*gamma)/gamma**2
    w = (2*(x*x-4*q*q*a4)*gamma-2*d*x-4*q*q*b4)/(4*q)
    curve = c, b4*d-4*q*q*a4, q*q*b4*b4+a4*d*d-4*q*q*a4*c
    assert (x, w) == (Q(-19382407362, 5158830625), Q(36070272, 17850625))
    assert w*w == x**3+curve[0]*x*x+curve[1]*x+curve[2]
    certify_torsion(curve, (x, w))

    third_x, third_w = add_rational(add_rational((x, w), (x, w), curve), (x, w), curve)
    third = (4*q*third_w+2*d*third_x+4*q*q*b4)/(2*(third_x**2-4*q*q*a4))
    assert third == Q(676476338332153, 903778062580008)
    assert 0 < third < 1
    m = Q(39, 377)
    third_h = a*b*cosine(third)+sine(alpha)*sine(third)
    third_k = cosine((m+third)/(1-m*third))
    assert max(0, third_k) < third_h < (1+third_k)/2
    third_sum = rational_square_root((1+k)*plus.subs(t, third))*(1-m*third)/(1+third**2)
    third_difference = rational_square_root((1+k)*minus.subs(t, third))*(m+third)/(1+third**2)
    assert 0 < (third_sum-third_difference)/2 < (third_sum+third_difference)/2 < 1

    start = (a, 0, sine(alpha))
    first_joint = (1, 0, 0)
    second_joint = (b, sine(beta), 0)
    target = (b*cosine(gamma), sine(beta)*cosine(gamma), sine(gamma))
    h = dot(start, target)
    total_tangent = Q(23, 39)
    assert (alpha+beta+gamma-alpha*beta*gamma)/(1-alpha*beta-beta*gamma-alpha*gamma) == total_tangent
    first, second = Q(1, 3), Q(3, 14)
    assert (first+second)/(1-first*second) == total_tangent
    total_cosine = cosine(total_tangent)
    assert (h, total_cosine) == (Q(748, 1025), Q(496, 1025))
    assert 0 < total_cosine < h < (1+total_cosine)/2
    assert h/(a*b*cosine(gamma)) == Q(3757, 3325)
    assert 1/(1-sine(alpha)*beta/a) == Q(2261, 2249)
    first_cosine, second_cosine = cosine(first), cosine(second)
    assert first_cosine*second_cosine == h
    folded = multiply_spin(triangle_spin(start, first_joint, second_joint),
                           triangle_spin(start, second_joint, target))
    assert folded[0] > 0 and folded[1]/folded[0] == Q(74, 3101)
    determinants = []
    relative_slopes = []
    for sign in (1, -1):
        joint = comparison_joint(start, target, first_cosine, second_cosine, h, total_cosine, sign)
        assert dot(joint, joint) == 1
        comparison = triangle_spin(start, joint, target)
        assert comparison[0] > 0 and comparison[1]/comparison[0] == -sign*Q(1, 14)
        relative = multiply_spin(folded, (comparison[0], -comparison[1]))
        assert relative[0] > 0
        relative_slopes.append(relative[1]/relative[0])
        assert relative[1]**2*625 > relative[0]**2+relative[1]**2
        assert tangent_trace(folded)-tangent_trace(comparison) == Q(57820, 9621677)
        determinants.append((dot(cross(start, first_joint), joint),
                             dot(cross(second_joint, target), joint)))
    assert determinants == [(Q(-906444, 26017225), Q(47367936, 163143305)),
                            (Q(823284, 18503225), Q(-28917504, 116026105))]
    assert relative_slopes == [Q(21, 220), Q(-2065, 43488)]
    certify_neighborhood(start, first_joint, second_joint, k, u, v, m)
    certify_phase_gaps()
    print("Verified two explicit matches, both signed spin gaps, and incompatible torsion reductions.")


if __name__ == "__main__":
    main()
