from fractions import Fraction
from itertools import product


def hopf(radius, tangent, side):
    denom = 1 + tangent * tangent
    x = side * radius * tangent * tangent / denom
    y = -side * radius * tangent / denom
    size_squared = x * x + y * y
    return ((1 - size_squared) / (1 + size_squared),
            -2 * y / (1 + size_squared), -2 * x / (1 + size_squared))


def subtract(x, y):
    return tuple(a - b for a, b in zip(x, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return (b * f - c * e, c * d - a * f, a * e - b * d)


def rotate(q, shift):
    return tuple(q[(j + shift) % 3] for j in range(3))


def check(radius, side, shift, tangents):
    join = rotate((Fraction(1), Fraction(0), Fraction(0)), shift)
    samples = [rotate(hopf(radius, tangent, side), shift) for tangent in tangents]
    assert all(dot(vector, vector) == 1 for vector in samples)
    chords = [subtract(vector, join) for vector in samples]
    normal = cross(*chords)
    normal_squared = dot(normal, normal)
    offset_squared = dot(normal, join)**2
    assert offset_squared > 0
    assert (normal_squared - offset_squared) / offset_squared == radius**2
    for tangent, chord in zip(tangents, chords):
        length_squared = dot(chord, chord)
        rho_squared = length_squared / (4 - length_squared)
        assert rho_squared == radius**2 * tangent**2 / (1 + tangent**2)


def add(*vectors):
    return tuple(sum(entries) for entries in zip(*vectors))


def scale(factor, vector):
    return tuple(factor * entry for entry in vector)


def check_unmarked_join(radius, side, shift, tangents):
    third_tangent = tangents[1] + (tangents[1] - tangents[0]) / 2
    x0, x1, x2 = [rotate(hopf(radius, tangent, side), shift)
                  for tangent in (*tangents, third_tangent)]
    y1, y2 = [rotate(hopf(radius, tangent, -side), shift) for tangent in tangents]
    normal = cross(subtract(x1, x0), subtract(x2, x0))
    first_plane = scale(1 / dot(normal, x0), normal)
    assert dot(first_plane, first_plane) == 1 + radius**2

    cofactor_a = cross(y2, first_plane)
    cofactor_b = cross(first_plane, y1)
    cofactor_c = cross(y1, y2)
    determinant = dot(y1, cofactor_a)
    assert determinant != 0
    second_plane = scale(1 / determinant,
                         add(cofactor_a, cofactor_b, scale(1 - radius**2, cofactor_c)))
    join = scale(Fraction(1, 2), add(first_plane, second_plane))
    assert join == rotate((Fraction(1), Fraction(0), Fraction(0)), shift)


def check_quartic(radius, side, shift, tangents):
    pairs = [[rotate(hopf(radius, tangent, sign), shift) for tangent in tangents]
             for sign in (side, -side)]
    points = [scale(1 / (1 + dot(*pair)), add(*pair)) for pair in pairs]
    directions = [cross(*pair) for pair in pairs]
    p_plus, p_minus = points
    d_plus, d_minus = directions
    normal_squared = 1 + radius**2
    up = (normal_squared - dot(p_plus, p_plus)) / dot(d_plus, d_plus)
    um = (normal_squared - dot(p_minus, p_minus)) / dot(d_minus, d_minus)
    a = dot(p_plus, p_minus) - 2 + normal_squared
    b = dot(d_plus, p_minus)
    c = dot(p_plus, d_minus)
    e = dot(d_plus, d_minus)
    constant = a*a + b*b*up - um*(c*c + e*e*up)
    linear = a*b - um*c*e
    assert constant**2 - 4*up*linear**2 == 0


if __name__ == '__main__':
    radii = (Fraction(1, 3), Fraction(1), Fraction(7, 5), Fraction(3))
    tangent_pairs = ((Fraction(1, 97), Fraction(1, 19)),
                     (Fraction(1, 2), Fraction(3, 4)))
    cases = list(product(radii, (-1, 1), range(3), tangent_pairs))
    for case in cases:
        check(*case)
        check_unmarked_join(*case)
        check_quartic(*case)
    print(f'{len(cases)} exact rational plane, radial chord, unmarked join, and quartic cases passed.')
