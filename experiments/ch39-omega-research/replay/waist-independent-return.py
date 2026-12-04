"""Verify the three-leg rational waist returns from the reflected endpoint."""

from fractions import Fraction as Q
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path


core = run_path(str(Path(__file__).with_name("waist-right-loop-correction.py")))
add, scale, dot, cross = (core[name] for name in ("add", "scale", "dot", "cross"))
cosine_sine = core["cosine_sine"]


def return_path(start, end, incoming, half_tangent, sign, last_cosine):
    axis = cross(start, incoming)
    cosine, sine = cosine_sine(half_tangent)
    first = add(scale(cosine, start), scale(sign * sine, axis))
    first_projection = dot(end, first)
    second_projection = dot(end, incoming)
    assert first_projection > 0 and second_projection != 0
    assert first_projection**2 + second_projection**2 == last_cosine**2
    second = scale(1 / last_cosine, add(scale(first_projection, first),
                                        scale(second_projection, incoming)))
    vertices = start, first, second, end
    assert all(dot(point, point) == 1 for point in vertices)
    edges = tuple(dot(left, right) for left, right in zip(vertices, vertices[1:]))
    assert all(0 < cosine < 1 for cosine in edges)
    assert dot(incoming, first) == 0
    assert dot(start, second) == edges[0] * edges[1]
    assert dot(first, end) == edges[1] * edges[2]
    return vertices, edges


def reduced_clock_and_angle(prime, endpoint_dot, normal_dot, incoming_dot):
    def residue(value):
        return value.numerator * pow(value.denominator, -1, prime) % prime

    h, w, u = map(residue, (endpoint_dot, normal_dot, abs(incoming_dot)))
    assert u != 0 and prime % 4 == 3
    square_roots = {root**2 % prime: root for root in range(1, prime)}
    readings = set()
    for t in (*range(prime), None):
        if t is None:
            cosine, sine = -1, 0
        else:
            inverse = pow(1 + t*t, -1, prime)
            cosine, sine = (1 - t*t) * inverse % prime, 2*t * inverse % prime
        for signed_w in (w, -w):
            x = (h*cosine + signed_w*sine) % prime
            root = square_roots.get((x*x + u*u) % prime)
            if root is None:
                continue
            re, im = cosine*x - sine*u, sine*x + cosine*u
            for r in (root, -root):
                inverse = pow(r, -1, prime)
                for k in (signed_w*cosine - h*sine, h*sine - signed_w*cosine):
                    readings.add((cosine*x % prime,
                                  (re*r - im*k) * inverse % prime,
                                  (re*k + im*r) * inverse % prime))
    return readings


def certify_short_return_obstruction(end, incoming, departure, normal_dot, prime, reduction):
    assert dot(incoming, end) != 0
    square = departure**2 + normal_dot**2
    assert (square.numerator * pow(square.denominator, -1, prime)) % prime == reduction
    assert reduction not in {x*x % prime for x in range(prime)}


def transport(path, vector):
    for start, finish in zip(path, path[1:]):
        cosine = dot(start, finish)
        axis = cross(start, finish)
        vector = add(add(scale(cosine, vector), cross(axis, vector)),
                     scale(dot(axis, vector) / (1 + cosine), axis))
    return vector


def certify_fixed_three_against_four(path, reset, four_incoming, prime):
    """Exclude reset and spin equality against a specified three-edge path."""
    start, end = path[0], path[-1]
    first_direction = cross(start, four_incoming)
    final_tangent = transport(path, four_incoming)
    projections = (dot(start, end), dot(first_direction, end),
                   dot(start, final_tangent), dot(first_direction, final_tangent), reset)
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    h, chi, a_dot_p, w_dot_p, rho = (q.numerator * pow(q.denominator, -1, prime) % prime
                                     for q in projections)
    assert (chi * a_dot_p - h * w_dot_p) % prime != 0

    def reset_equation(numerator, denominator):
        m, n = numerator, denominator
        normal_dot_end = chi*n - h*m
        normal_dot_tangent = w_dot_p*n - a_dot_p*m
        first_dot_end = h*n + chi*m
        first_dot_tangent = a_dot_p*n + w_dot_p*m
        return (
            n*normal_dot_end*(normal_dot_end*first_dot_end
                              + normal_dot_tangent*first_dot_tangent)
            - rho*(m*m + n*n)*(normal_dot_end**2 + normal_dot_tangent**2)
        ) % prime

    assert all(reset_equation(t, 1) for t in range(prime))
    assert reset_equation(1, 0) != 0


def certify_positive_rank(incoming_dot, final_cosine, good_reductions):
    nu = abs(incoming_dot)
    third_root = 1 - nu**2
    assert final_cosine > 0
    x = 1 - final_cosine**2
    assert 0 < x < third_root and x != 1 - nu
    orders = []
    for prime, expected in good_reductions:
        root = third_root.numerator * pow(third_root.denominator, -1, prime) % prime
        assert root not in (0, 1)
        squares = {t*t % prime for t in range(1, prime)}
        rhs = [(t*(t - 1)*(t - root)) % prime for t in range(prime)]
        order = 1 + sum(1 if value == 0 else 2*int(value in squares) for value in rhs)
        assert order == expected
        orders.append(order)
    assert gcd(*orders) == 8
    assert orders[0] % good_reductions[1][0] and orders[1] % good_reductions[0][0]


def main():
    ca, sa = cosine_sine(Q(1, 18))
    cb, sb = cosine_sine(Q(1, 21))
    cg, sg = cosine_sine(Q(11, 24))
    a, b, c, d = (ca, 0, sa), (Q(1), 0, 0), (cb, sb, 0), (cb * cg, sb * cg, sg)
    alignment = dot(a, d)
    assert alignment == Q(748, 1025)
    u3 = scale(1 / sa, add(b, scale(-ca, a)))
    v3 = scale(1 / sg, add(scale(cg, d), scale(-1, c)))
    full_cosine = (ca * cb - sa * sb) * cg - (sa * cb + ca * sb) * sg
    normal_projection = dot(cross(a, u3), d)
    square = alignment**2 + normal_projection**2
    assert square == Q(47067974209, 87749250625)
    certify_short_return_obstruction(d, u3, alignment, normal_projection, 29, 21)
    points3, edges3 = return_path(a, d, u3, Q(35, 86), 1, Q(2784, 3145))
    assert edges3 == (Q(6171, 8621), Q(64584, 101065), Q(2784, 3145))
    certify_positive_rank(dot(u3, d), edges3[-1], ((7, 8), (13, 16)))

    for first, last, mounting, t, sign, last_cosine, primes in (
        (Q(3, 14), Q(1, 3), -1, Q(615, 748), -1, Q(4, 5), (79, 31)),
        (Q(3, 14), Q(1, 3),  1, Q(8, 25), -1, Q(84, 205), (43, 23)),
        (Q(1, 3), Q(3, 14), -1, Q(40, 187), -1, Q(2805, 2813), (31, 127)),
        (Q(1, 3), Q(3, 14),  1, Q(40, 187),  1, Q(2805, 2813), (43, 19)),
    ):
        cp, sp = cosine_sine(first)
        cq, sq = cosine_sine(last)
        joint = scale(1 / (1 - alignment**2),
                      add(add(scale(cp - alignment * cq, a), scale(cq - alignment * cp, d)),
                          scale(-mounting * (alignment - full_cosine), cross(a, d))))
        u1 = scale(1 / sp, add(joint, scale(-cp, a)))
        v1 = scale(1 / sq, add(scale(cq, d), scale(-1, joint)))

        def reflect(point):
            tangent = add(scale(dot(v3, point), cross(d, v1)),
                          scale(dot(cross(d, v3), point), v1))
            return add(scale(dot(d, point), d), scale(-mounting, tangent))

        points1, edges1 = return_path(a, d, u1, t, sign, last_cosine)
        for points, incoming in ((points3, u3), (points1, u1)):
            reflected = tuple(reflect(point) for point in points)
            assert all(dot(a, point) > 0 for point in reflected)
            assert dot(reflect(incoming), reflected[1]) == 0
            assert reflected[0] == reflect(a) and reflected[-1] == d
        assert prod(edges3) != prod(edges1)
        other_normal = dot(cross(a, u1), d)
        certify_short_return_obstruction(d, u1, alignment, other_normal, 19,
                                         3 if first == Q(3, 14) else 15)
        certify_positive_rank(dot(u1, d), edges1[-1],
                              ((11, 16), (23, 24)) if first == Q(3, 14) else ((7, 8), (19, 24)))
        prime = 211 if first == Q(3, 14) else 283
        cases3 = reduced_clock_and_angle(prime, alignment, normal_projection, dot(u3, d))
        cases1 = reduced_clock_and_angle(prime, alignment, other_normal, dot(u1, d))
        assert cases3 and cases1 and cases3.isdisjoint(cases1)
        print(f"{first}, {mounting:+d}: rational three-edge returns exist, "
              f"but no equal angle and reset modulo {prime} ({len(cases3)}, {len(cases1)} readings)")
        certify_fixed_three_against_four(points3, prod(edges3), u1, primes[0])
        certify_fixed_three_against_four(points1, prod(edges1), u3, primes[1])
        print(f"  Four edges cannot match each fixed three-edge witness modulo {primes}.")


if __name__ == "__main__":
    main()
