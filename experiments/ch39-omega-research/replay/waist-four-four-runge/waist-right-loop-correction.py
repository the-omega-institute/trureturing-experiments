"""Replay the rational opposite-side right-turn waist correction."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def scale(coefficient, vector):
    return tuple(coefficient*coordinate for coordinate in vector)


def dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return y*c-z*b, z*a-x*c, x*b-y*a


def cosine_sine(tangent):
    return (1-tangent*tangent)/(1+tangent*tangent), 2*tangent/(1+tangent*tangent)


def phase_add(left, right):
    return (left+right)/(1-left*right)


def open_numerator(path):
    scalar, imaginary = Q(1), (0, 0, 0)
    for start, end in zip(path, path[1:]):
        real, vector = 1+dot(start, end), cross(start, end)
        scalar, imaginary = (real*scalar-dot(vector, imaginary),
                             add(add(scale(real, imaginary), scale(scalar, vector)),
                                 cross(vector, imaginary)))
    return scalar, imaginary


def certify_reflected_reverse(three_leg, two_leg, third_sine, last_sine, mounting, short_first):
    base, end = three_leg[0], three_leg[-1]
    departure = []
    for path in (three_leg, two_leg):
        first_vertex = path[1]
        first_cosine = dot(base, first_vertex)
        first_sine_sq = 1-first_cosine**2
        numerator_root = isqrt(first_sine_sq.numerator)
        denominator_root = isqrt(first_sine_sq.denominator)
        first_sine = Q(numerator_root, denominator_root)
        assert first_sine**2 == first_sine_sq and first_sine > 0
        departure.append(scale(1/first_sine, add(first_vertex, scale(-first_cosine, base))))
    departure_cosine = dot(*departure)
    expected = {
        (True, -1): Q(-161, 289),
        (True, 1): Q(-6274359, 15770441),
        (False, -1): Q(-68172, 80053),
        (False, 1): Q(-42292, 56933),
    }
    assert departure_cosine == expected[short_first, mounting]
    min_sine = abs(expected[True, 1])
    assert min(departure_cosine**2, 1-departure_cosine**2) >= min_sine**2 > 0
    arrival = []
    for path, sine in ((three_leg, third_sine), (two_leg, last_sine)):
        previous = path[-2]
        arrival.append(scale(1/sine, add(scale(dot(previous, end), end), scale(-1, previous))))
    twice, once = arrival

    def reflect(point, sign=-mounting):
        radial = scale(dot(end, point), end)
        tangent = add(scale(dot(twice, point), cross(end, once)),
                      scale(dot(cross(end, twice), point), once))
        return add(radial, scale(sign, tangent))

    extensions = []
    for path, other in ((three_leg, two_leg), (two_leg, three_leg)):
        reflected = tuple(reflect(vertex) for vertex in reversed(other))
        assert reflected[0] == end
        assert all(dot(base, point) > Q(1, 2) for point in reflected)
        combined = path+reflected[1:]
        for left, middle, right in zip(combined, combined[1:], combined[2:]):
            assert dot(left, right) == dot(left, middle)*dot(middle, right)
        extensions.append(combined)
    first, second = extensions
    assert first[-1] == second[-1] == reflect(base)
    assert sorted(dot(a, b) for a, b in zip(first, first[1:])) == sorted(
        dot(a, b) for a, b in zip(second, second[1:]))
    assert open_numerator(first) == open_numerator(second)
    reflected_end = first[-1]
    assert dot(reflected_end, end) == dot(base, end)
    if not short_first and mounting == 1:
        overlap = dot(base, reflected_end)
        assert overlap == Q(6887692, 7102225) and overlap**2 > Q(3, 4)
        assert dot(base, reflect(three_leg[1], 1)) == Q(-1481632, 157887925)
    height, radial = Q(5, 13), Q(12, 13)
    elevated = tuple((height, *scale(radial, direction)) for direction in (reflected_end, end))
    assert all(dot(normal, normal) == 1 and dot((0, *base), normal) > 0 for normal in elevated)
    assert Q(0) < dot(*elevated) == height*height+radial*radial*dot(base, end) < 1


def triangle_slope(start, middle, end):
    scalar = 1+dot(start, middle)+dot(middle, end)+dot(end, start)
    assert scalar > 0
    return dot(start, cross(middle, end))/scalar


def count_curve_mod_prime(prime):
    numerator, denominator = 2065, 43488
    assert numerator*denominator*(numerator**2+denominator**2) % prime != 0
    square_residues = {value**2 % prime for value in range(1, prime)}
    points = 1
    for x in range(prime):
        rhs = x*(x+denominator**2)*(x-numerator**2) % prime
        points += 1 if rhs == 0 else 2*int(rhs in square_residues)
    return points


def local_descent_classes(linear_coefficient, constant_coefficient, factors, signs, moduli):
    classes = {sign*prod(group) for size in range(len(factors)+1)
               for group in combinations(factors, size) for sign in signs}
    for prime, exponent in moduli:
        modulus = prime**exponent
        residues = {value**2 % modulus for value in range(modulus)}
        primitive_charts = [(pow(value, 4, modulus), value**2 % modulus, 1)
                            for value in range(modulus)]
        primitive_charts.extend((1, value**2 % modulus, pow(value, 4, modulus))
                                for value in range(0, modulus, prime))
        classes = {d for d in classes
                   if any((d*u + linear_coefficient*uv + (constant_coefficient//d)*v)
                          % modulus in residues for u, uv, v in primitive_charts)}
    return classes


def certify_same_side_zero_rank():
    numerator, denominator, hypotenuse = 2065, 43488, 43537
    assert numerator == 5*7*59 and denominator == 2**5*3**2*151
    assert hypotenuse == 13*17*197 and hypotenuse**2 == numerator**2+denominator**2
    a = denominator**2-numerator**2
    b = -denominator**2*numerator**2
    assert a*a-4*b == hypotenuse**4
    curve = local_descent_classes(a, b, (2, 3, 5, 7, 59, 151), (1, -1),
                                  ((3, 5), (13, 3), (17, 3), (151, 2), (197, 2)))
    isogeny = local_descent_classes(-2*a, hypotenuse**4, (13, 17, 197), (1,),
                                    ((2, 8), (5, 3), (7, 3)))
    assert curve == {-4130, -1, 1, 4130}
    assert isogeny == {1}
    x = numerator*(numerator+hypotenuse)
    y = numerator*hypotenuse*(numerator+hypotenuse)
    assert x == 4130*151**2
    assert y*y == x*(x*x+a*x+b)
    print("Certified both two-isogeny descent images and rational rank zero.")


def append_loop(end, arrival_edge, sign, first_side, second_side, last_cosine, clock_overlap):
    previous, terminal_cosine, terminal_sine = arrival_edge
    a_cos, a_sin = first_side
    b_cos, b_sin = second_side
    assert a_cos*a_cos+a_sin*a_sin == b_cos*b_cos+b_sin*b_sin == 1
    cap_cosine = a_cos*b_cos
    c_cos, c_sin = cap_cosine/last_cosine, a_sin/last_cosine
    last_sine = a_cos*b_sin
    assert c_cos*c_cos+c_sin*c_sin == last_cosine*last_cosine+last_sine*last_sine == 1
    assert clock_overlap*clock_overlap+cap_cosine*cap_cosine > 1

    arrival = scale(1/terminal_sine, add(scale(terminal_cosine, end), scale(-1, previous)))
    axis = cross(end, arrival)
    transverse = scale(sign, cross(end, axis))
    assert dot(arrival, arrival) == dot(axis, axis) == dot(transverse, transverse) == 1
    assert dot(arrival, axis) == 0
    y = add(scale(a_cos, end), scale(a_sin, axis))
    side = add(scale(-a_sin, end), scale(a_cos, axis))
    z = add(scale(b_cos, y), scale(b_sin, transverse))
    w = add(scale(c_cos, z), scale(-c_sin, side))
    vertices = end, y, z, w, end
    assert all(dot(vertex, vertex) == 1 and dot(end, vertex) >= cap_cosine
               for vertex in vertices)
    for left, middle, right in zip((previous, *vertices), vertices, vertices[1:]):
        assert dot(left, right) == dot(left, middle)*dot(middle, right)
    assert tuple(dot(left, right) for left, right in zip(vertices, vertices[1:])) == (
        a_cos, b_cos, c_cos, last_cosine)
    rotation = phase_add(triangle_slope(end, y, z), triangle_slope(end, z, w))
    return (w, last_cosine, last_sine), rotation


def certify_five_edge_reset(clock_overlap):
    end, axis, transverse = (Q(1), 0, 0), (0, 1, 0), (0, 0, 1)
    a_cos, a_sin = cosine_sine(Q(1, 6))
    b_cos, b_sin = cosine_sine(Q(1, 7))
    c_cos, c_sin = cosine_sine(Q(5, 14))
    y = add(scale(a_cos, end), scale(a_sin, axis))
    side = add(scale(-a_sin, end), scale(a_cos, axis))
    z = add(scale(b_cos, y), scale(b_sin, transverse))
    u = add(scale(c_cos, z), scale(-c_sin, side))
    right = add(scale(b_sin, y), scale(-b_cos, transverse))
    first_projection, second_projection = dot(end, u), dot(end, right)
    assert (first_projection, second_projection) == (Q(168, 185), Q(49, 185))
    final_cosine = Q(35, 37)
    assert final_cosine**2 == first_projection**2+second_projection**2
    v = scale(1/final_cosine,
              add(scale(first_projection, u), scale(second_projection, right)))
    vertices = end, y, z, u, v, end
    assert all(dot(vertex, vertex) == 1 for vertex in vertices)
    assert clock_overlap**2+min(dot(end, vertex) for vertex in vertices)**2 > 1
    for left, middle, following in zip(vertices, vertices[1:], vertices[2:]):
        assert dot(left, following) == dot(left, middle)*dot(middle, following)
    edges = tuple(dot(left, following) for left, following in zip(vertices, vertices[1:]))
    assert all(0 < overlap < 1 for overlap in edges)
    reset = prod(edges)
    assert reset == Q(4826304, 7563725)
    assert reset.numerator % 13 != 0 and reset.denominator % 13 == 0
    assert reset.denominator % 169 != 0


def main():
    ca, sa = cosine_sine(Q(1, 18))
    cb, sb = cosine_sine(Q(1, 21))
    cg, sg = cosine_sine(Q(11, 24))
    start, first, second, end = (ca, 0, sa), (Q(1), 0, 0), (cb, sb, 0), (cb*cg, sb*cg, sg)
    overlap = dot(start, end)
    assert overlap == Q(748, 1025)
    assert overlap/(ca*cb*cg) == Q(13*17**2, 5**2*7*19)
    certify_five_edge_reset(overlap)
    total_cosine = (ca*cb-sa*sb)*cg-(sa*cb+ca*sb)*sg
    turn_twice = phase_add(triangle_slope(start, first, second), triangle_slope(start, second, end))
    assert turn_twice == Q(74, 3101)
    first_shape = (ca, sa), (Q(528, 697), Q(455, 697)), Q(156, 205)
    second_shape = cosine_sine(Q(37, 224)), (Q(1776, 1945), Q(793, 1945)), Q(116624, 126425)
    cap_cosine = ca*Q(528, 697)
    assert overlap*overlap+cap_cosine*cap_cosine-1 == Q(705663, 7102225)

    arrival, rotation = append_loop(end, (second, cg, sg), -1, *first_shape, overlap)
    assert rotation == Q(-1, 21)
    twice_after_first = phase_add(turn_twice, rotation)
    _, rotation = append_loop(end, arrival, 1, *second_shape, overlap)
    assert rotation == Q(1, 14)
    twice_final = phase_add(twice_after_first, rotation)
    assert twice_after_first == Q(-7, 295) and twice_final == Q(1, 21)

    short, long = Q(3, 14), Q(1, 3)
    for p, q in ((short, long), (long, short)):
        cp, _ = cosine_sine(p)
        cq, sq = cosine_sine(q)
        assert cp*cq == overlap
        for mounting in (-1, 1):
            joint = scale(1/(1-overlap*overlap),
                          add(add(scale(cp-overlap*cq, start), scale(cq-overlap*cp, end)),
                              scale(-mounting*(overlap-total_cosine), cross(start, end))))
            assert dot(joint, joint) == 1 and dot(start, joint) == cp and dot(end, joint) == cq
            turn_once = triangle_slope(start, joint, end)
            assert turn_once == mounting*Q(1, 14)
            certify_reflected_reverse((start, first, second, end), (start, joint, end),
                                      sg, sq, mounting, p == short)
            arrival, rotation = append_loop(end, (joint, cq, sq), 1, *first_shape, overlap)
            assert rotation == Q(1, 21)
            once_after_first = phase_add(turn_once, rotation)
            if mounting == -1:
                assert once_after_first == twice_after_first
            _, rotation = append_loop(end, arrival, -mounting, *second_shape, overlap)
            assert rotation == -mounting*Q(1, 14)
            assert phase_add(once_after_first, rotation) == twice_final
    for real, imaginary, denominator in ((43488, -2065, 43537), (220, 21, 221)):
        assert real**2+imaginary**2 == denominator**2
        assert gcd(real, imaginary) == 1 and denominator % 13 == 0 and denominator % 169 != 0
    assert (count_curve_mod_prime(11), count_curve_mod_prime(23)) == (16, 24)
    same_side = Q(2065, 43488)
    assert overlap**2+Q(3, 16)/(Q(1, 4)+same_side**2) > 1
    print("Certified rational right-join continuations with a common signed spin for all five paths.")
    certify_same_side_zero_rank()


if __name__ == "__main__":
    main()
