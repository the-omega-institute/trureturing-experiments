"""Replay the pure-axis Fourier coefficients of the native frame reading."""

from itertools import combinations, permutations
from math import comb
from sympy import Matrix, Poly, Rational, expand, symbols


def circular_moment(cosine_power, sine_power):
    if cosine_power % 2 or sine_power % 2:
        return 0
    r, s = cosine_power // 2, sine_power // 2
    return Rational(comb(2*r, r) * comb(2*s, s), 4**(r+s) * comb(r+s, r))


def average(expression, variables):
    return expand(sum(coefficient * circular_moment(*degrees)
                      for degrees, coefficient in Poly(expression, *variables).terms()))


def about_x(c, s):
    return Matrix(((1, 0, 0), (0, c, -s), (0, s, c)))


def permanent(frame):
    return expand(sum(frame[0, i] * frame[1, j] * frame[2, k]
                      for i, j, k in permutations(range(3))))


def verify_sextic():
    quaternion = symbols("w x y z")
    w, x, y, z = quaternion
    numerator = Matrix((
        (w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)),
        (2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)),
        (2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z),
    ))
    sextic = (sum(a**6 for a in quaternion)
              - 5 * sum(a**4 * b**2 for a, b in permutations(quaternion, 2))
              + 30 * sum(a**2 * b**2 * c**2 for a, b, c in combinations(quaternion, 3)))
    assert permanent(numerator) == expand(sextic)


def main():
    verify_sextic()
    a, b, c, d, e, f = symbols("a b c d e f")
    variables = ((a, b), (c, d), (e, f))
    first = about_x(a, b)
    middle = Matrix(((c, 0, d), (0, 1, 0), (-d, 0, c)))
    third = Matrix(((e, -f, 0), (f, e, 0), (0, 0, 1)))
    for label, last, middle_sign in (("XYZ", third, -1), ("XYX", about_x(e, f), 1)):
        frame = first * middle * last
        observable = expand(sum(entry**4 for entry in frame))
        permanent_reading = permanent(frame)
        for index, (cosine, sine) in enumerate(variables):
            expression = observable
            cubic = permanent_reading
            for second_index, pair in enumerate(variables):
                if index != second_index:
                    expression = average(expression, pair)
                    cubic = average(cubic, pair)
            assert cubic == 0
            assert average(expression, (cosine, sine)) == Rational(243, 128)
            cos2 = 2*cosine**2 - 1
            cos4 = 8*cosine**4 - 8*cosine**2 + 1
            if index == 1:
                expected = Rational(243, 128) + middle_sign * Rational(7, 32)*cos2 + Rational(49, 128)*cos4
            else:
                expected = Rational(243, 128) + Rational(21, 128)*cos4
            assert expand((expression-expected).subs(sine**2, 1-cosine**2)) == 0
        print(f"{label}: exact pure-axis coefficients verified.")


if __name__ == "__main__":
    main()
