"""Check oriented round transports for the reflected exact-Gram chains."""

from itertools import product

from sympy import Matrix, Rational, eye, simplify, sqrt, symbols


def unit_circle(parameter):
    return (1 - parameter**2) / (1 + parameter**2), 2 * parameter / (1 + parameter**2)


def edge_transport(start, finish):
    return eye(4) - (start + finish) * finish.T / (1 + start.dot(finish))


def spin_matrix(vector):
    x, y, z = vector
    skew = Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return eye(3) + 2 * (skew + skew**2) / (1 + vector.dot(vector))


def verify_right_triangle():
    t, r = symbols("t r", positive=True)
    c1, s1 = unit_circle(t)
    c2, s2 = unit_circle(r)
    corner = Matrix([1, 0, 0, 0])
    first = Matrix([c1, s1, 0, 0])
    second = Matrix([c2, 0, s2, 0])
    return_map = (edge_transport(second, corner) * edge_transport(first, second)
                  * edge_transport(corner, first))
    expected = spin_matrix(Matrix([0, 0, t * r]))
    assert (return_map[1:, 1:] - expected).applyfunc(simplify) == Matrix.zeros(3)


def verify_reflection(parameters):
    (c1, s1), (c2, s2), (c3, s3) = map(unit_circle, parameters)
    base = Matrix([1, 0, 0, 0])
    initial = Matrix([c1, s1, 0, 0])
    middle = Matrix([c2, 0, s2, 0])
    terminal = Matrix([c2 * c3, 0, c3 * s2, s3])
    diagonal = Matrix([0, c3 * s2, s3])
    normal = Matrix([0, s3, -c3 * s2])
    reflect = eye(3) - 2 * normal * normal.T / normal.dot(normal)

    def round_return(vertex):
        following = (base, vertex, terminal, initial, base)
        transport = eye(4)
        for start, finish in zip(following, following[1:]):
            transport = edge_transport(start, finish) * transport
        assert transport[0, 1:] == Matrix([[0, 0, 0]])
        return transport[1:, 1:]

    first = Matrix([1, 0, 0]) * (s2 * s3 / ((1 + c2) * (1 + c3)))
    second = normal * (s1 / ((1 + c1) * (1 + c2 * c3)))
    vector = first + second + second.cross(first)
    fitted = second - first - second.cross(first)
    reflection = eye(4)
    reflection[1:, 1:] = reflect
    assert reflection * base == base
    assert reflection * initial == initial
    assert reflection * terminal == terminal
    assert reflect.det() == -1
    assert round_return(middle) == spin_matrix(vector)
    assert round_return(reflection * middle) == spin_matrix(fitted)
    assert spin_matrix(vector).trace() == spin_matrix(fitted).trace()

    # Transport the oriented departure chord back to the first inner vertex.
    h = c1 * c2 * c3
    departure_chord = diagonal - Matrix([s1 * c2 * c3, 0, 0])
    assert departure_chord.dot(departure_chord) == 1 - h**2
    assert 4 * vector.dot(departure_chord) / (1 + vector.dot(vector)) == -s1 * s2 * s3
    assert 4 * fitted.dot(departure_chord) / (1 + fitted.dot(fitted)) == s1 * s2 * s3
    volume = Matrix.hstack(base, initial, middle, terminal).det()
    assert volume == s1 * s2 * s3
    assert Matrix.hstack(base, initial, reflection * middle, terminal).det() == -volume

    # Keeping the inner diagonal as the registered axis gives its smaller signal.
    assert fitted.dot(diagonal) == -vector.dot(diagonal)
    assert vector.dot(diagonal) == -first[0] * second.dot(normal)
    ratio_without_chord_lengths = vector.dot(diagonal) / vector.dot(departure_chord)
    assert ratio_without_chord_lengths == diagonal.dot(diagonal) / ((1+c2*c3) * (1+h))

    d = sqrt(diagonal.dot(diagonal))
    axis = normal / d
    t = first[0]
    r = second.dot(axis)
    cosine, sine = unit_circle(Rational(1, 3))
    moved = (c2 * base + Matrix([0, *(c3*s2**2*diagonal/d**2
                                   + (s2*s3/d)*(cosine*axis+sine*Matrix([1, 0, 0])))]))
    circle_scalar = 1 + r*t*sine
    circle_vector = cosine*first + (r-t*sine)*axis + cosine*second.cross(first)
    assert simplify(circle_scalar**2 + circle_vector.dot(circle_vector)
                    - (1+t**2)*(1+r**2)) == 0
    assert (round_return(moved) - spin_matrix(circle_vector/circle_scalar)).applyfunc(simplify) == Matrix.zeros(3)
    assert simplify(circle_vector.dot(departure_chord) - cosine*vector.dot(departure_chord)) == 0


def verify_equal_leg_clock_circle():
    a, b, c, angle = symbols("a b c angle", positive=True)
    c1, s1 = unit_circle(a)
    c2, s2 = unit_circle(b)
    c3, s3 = unit_circle(c)
    cosine, sine = unit_circle(angle)
    base = Matrix([1, 0, 0, 0])
    initial = Matrix([c1, s1, 0, 0])
    terminal = Matrix([c2 * c3, 0, c3 * s2, s3])
    diagonal = terminal - c2 * c3 * base
    normal = Matrix([0, 0, s3, -c3 * s2])
    d_square = diagonal.dot(diagonal)
    middle = (c2 * base + c3 * s2**2 * diagonal / d_square
              + s2 * s3 * cosine * normal / d_square
              + s2 * s3 * sine * Matrix([0, 1, 0, 0]) / sqrt(d_square))
    assert simplify(middle.dot(middle) - 1) == 0
    assert simplify(middle.dot(base) - c2) == 0
    assert simplify(middle.dot(terminal) - c3) == 0
    assert simplify((middle.dot(initial) - c1*c2)*sqrt(d_square) - s1*s2*s3*sine) == 0
    assert simplify(Matrix.hstack(base, initial, middle, terminal).det() - s1*s2*s3*cosine) == 0


def check_report_formulas():
    c1, c2, c3 = symbols("c1 c2 c3", positive=True)
    first_square = (1 - c2) * (1 - c3) / ((1 + c2) * (1 + c3))
    second_square = (1 - c1) * (1 - c2 * c3) / ((1 + c1) * (1 + c2 * c3))
    normalization = 4 * (1 + c1 * c2 * c3) / ((1 + c1) * (1 + c2) * (1 + c3))
    assert simplify((1 + first_square) * (1 + second_square) - normalization) == 0
    assert Rational(1, 36)**2 + Rational(1, 18)**2 + Rational(1, 648)**2 < Rational(1, 8)**2
    assert simplify(4 / (4 * sqrt(2))**2 / (2 * sqrt(2)) - sqrt(2) / 32) == 0
    assert 1 / Rational(4)**4 == Rational(1, 256)


if __name__ == "__main__":
    verify_right_triangle()
    verify_equal_leg_clock_circle()
    for parameters in product((Rational(1, 9), Rational(2, 11)), repeat=3):
        verify_reflection(parameters)
    verify_reflection((Rational(1, 16), Rational(1, 4096), Rational(1, 16)))
    check_report_formulas()
    print("Verified both reflected round Spin products, axial signs, and readout constants.")
