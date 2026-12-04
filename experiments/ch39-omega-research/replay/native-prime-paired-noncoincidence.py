#!/usr/bin/env python3
"""Check both exact paired frame differences on the three unit circles."""
from itertools import permutations

from sympy import Matrix, Rational, expand, groebner, symbols


def about_x(cosine, sine):
    return Matrix(((1, 0, 0), (0, cosine, -sine), (0, sine, cosine)))


def permanent(matrix):
    return expand(sum(matrix[0, first] * matrix[1, second] * matrix[2, third]
                      for first, second, third in permutations(range(3))))


def main():
    a, b, t, s, c, d = symbols('a b t s c d')
    left = about_x(a, b)
    middle = Matrix(((t, 0, s), (0, 1, 0), (-s, 0, t)))
    last_z = Matrix(((c, -d, 0), (d, c, 0), (0, 0, 1)))
    last_x = about_x(c, d)
    xyz, xyx = left * middle * last_z, left * middle * last_x
    unit_circles = groebner([a*a + b*b - 1, t*t + s*s - 1, c*c + d*d - 1],
                           b, s, d, a, t, c)

    double_a_sine, double_c_sine = 2*a*b, 2*c*d
    double_a_cosine, double_c_cosine = a*a-b*b, c*c-d*d
    area = double_a_sine * double_c_sine
    quartic = area * (t-s) * ((2+s*t)*double_a_cosine*double_c_cosine
                             - Rational(7, 4)*(t+s)*area)
    cubic = area * (t+s) * (2-3*s*t) / 2
    assert unit_circles.reduce(expand(sum(x**4-y**4 for x, y in zip(xyz, xyx))-quartic))[1] == 0
    assert unit_circles.reduce(expand(permanent(xyz)-permanent(xyx)-cubic))[1] == 0
    assert (middle*last_z)[1, 2] == 0 and (middle*last_x)[1, 0] == 0
    assert (middle*last_z)[0, 2] == s and (middle*last_x)[0, 0] == t
    print('Verified both frame invariants and the forced entries on the first-angle quarter turns.')


if __name__ == '__main__':
    main()
