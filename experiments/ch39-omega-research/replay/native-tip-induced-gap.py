"""Exact branch and constant checks for induced right-angle gaps."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import I, Matrix, Poly, Rational, cancel, symbols

classification = run_path(str(Path(__file__).with_name("native-short-right-explicit-radius.py")))
R = classification["R"]
t, z = classification["t"], classification["z"]
angle = classification["angle"]
rho = classification["rho"]
equations = classification["equations"]
act = classification["act"]
C = classification["C"]
a, b = symbols("a b", real=True)
box = Rational(1, 16)


def coefficient_bound(expression, widths):
    return sum(abs(coefficient) * widths[0]**i * widths[1]**j * widths[2]**k
               for (i, j, k), coefficient in Poly(expression, a, b, R).terms())


def verify_scaled_branch(residual, center, width):
    shifted = residual.subs({a: a + center[0], b: b + center[1]}, simultaneous=True)
    assert shifted.subs({a: 0, b: 0, R: 0}) == Matrix([0, 0])
    jacobian = shifted.jacobian([a, b])
    inverse = jacobian.subs({a: 0, b: 0, R: 0}).inv()
    defect = Matrix.eye(2) - inverse * jacobian
    widths = (width, width, angle**2)
    assert max(sum(coefficient_bound(entry, widths) for entry in row)
               for row in defect.tolist()) < Rational(1, 2)
    center_step = inverse * shifted.subs({a: 0, b: 0})
    assert max(coefficient_bound(entry, widths) for entry in center_step) < width / 2


def verify_branches(width=box):
    first, second, endpoint = equations(classification["COMPARABLE"])
    assert first == second
    comparable = Matrix([first, endpoint]).subs({t: 1 + R*a, z: R*b})
    comparable = comparable.applyfunc(lambda entry: cancel(entry / R))
    verify_scaled_branch(comparable, (Rational(1, 2), Rational(-3, 2)), width)

    first, second, endpoint = equations(classification["CUBIC"])
    assert first == second
    cubic = Matrix([first, endpoint]).subs({t: -R**2*a, z: R*b})
    cubic = Matrix([cancel(cubic[0] / (-2*R**2)), cancel(cubic[1] / (-R))])
    assert cubic.subs(R, 0) == Matrix([a-b**2, 2*b+1])
    verify_scaled_branch(cubic, (Rational(1, 4), Rational(-1, 2)), width)

    # Move the middle-first cubic template into the first-vertex word chart.
    x, y, height = symbols("x y height", real=True)
    vertices = [(height, x, y), (x, y, height), (x, -y, -height), (height, -x, -y)]
    normalized = [act((2, -3, 1), Matrix(vertex)) for vertex in vertices]
    assert normalized[0] == Matrix([x, -y, height])
    words = (*classification["CUBIC"], C)
    assert normalized[1:] == [act(word, normalized[0]) for word in words]
    assert Rational(25, 16) * angle**2 < rho
    assert angle**2 <= rho / 16


def verify_angle_bounds():
    # In the deeper-equal-middle cases D is between x/4 and 4x.
    assert 4*angle**2 <= angle / 8  # outer depth at most half of D
    assert 16*angle < Rational(1, 2)
    assert 8*16**2*angle < Rational(1, 4)  # round outer acceleration correction
    assert 1024*4*angle < Rational(1, 1024)  # physical angular dot correction

    # In the two shallow cubic cases all endpoint depths lie in [x^2/8, 2x^2].
    assert 24*angle < Rational(1, 8)
    assert 40*angle < Rational(1, 16)
    assert 16*40*angle < Rational(1, 4)  # variation from initial physical radius
    assert 6144*angle < Rational(1, 16)
    assert 8192*angle**2 < Rational(1, 256)
    assert Rational(1, 30720) > angle**3 / 4096
    assert Rational(7, 8) / 2048 > Rational(1, 4096)

    # Projection of normals to S² and conversion from x to the outer normal angle.
    assert 4*angle < 1
    assert 4096*8**3 == 2**21


def verify_cayley_calibration():
    gamma = symbols("gamma", positive=True)
    zero = Rational(1, 2) + I*gamma
    cayley = (gamma**2 - Rational(1, 4) + I*gamma) / (gamma**2 + Rational(1, 4))
    assert cancel((zero - 1) / zero - cayley) == 0
    assert cancel((1 + cayley.as_real_imag()[0]) / 2
                  - gamma**2 / (gamma**2 + Rational(1, 4))) == 0
    assert Rational(9, 8)**2 > Rational(5, 4)
    assert Rational(9, 8) * Rational(17, 8) < 3
    assert 12*5 < 8**2
    assert 8 * Rational(1, 2**29) == angle
    assert Rational(1, 2**61) < 2 * Rational(1, 2**29)**2


def verify_cubic_waist_axis():
    radius_lower = 1 - 2048*angle**2
    rate_lower, rate_upper = Rational(999, 1000), Rational(1001, 1000)
    latitude_rate_lower, latitude_rate_upper = Rational(99, 100), Rational(101, 100)
    assert radius_lower > rate_lower
    assert rate_lower < radius_lower**2 and radius_lower**-2 < rate_upper
    assert 2**14 * angle**2 < Rational(1, 100)
    assert 8 * angle**2 < Rational(1, 1000)
    assert rate_lower**4 > latitude_rate_lower
    assert rate_upper**3 < latitude_rate_upper
    assert (rate_upper / rate_lower**2)**2 < Rational(9, 8)
    assert latitude_rate_lower**2 - Rational(3, 8)*latitude_rate_upper**2 > Rational(1, 2)
    assert Rational(7, 8*72) > Rational(1, 128)
    assert 128 * 8**4 == 2**19


def verify_off_waist():
    cubic = [Matrix(vertex) for vertex in [(R*b, 1, R**2*a), (1, R**2*a, R*b),
                                           (1, -R**2*a, -R*b), (R*b, -1, -R**2*a)]]
    comparable = [Matrix(vertex) for vertex in [(1, 1+R*a, R*b), (R*b, 1, 1+R*a),
                                                (-R*b, -1, 1+R*a), (-1, -1-R*a, R*b)]]
    for vertices, scale_bounds in ((cubic, (Rational(5, 16), Rational(9, 16))),
                                   (comparable, (Rational(9, 16), Rational(25, 16)))):
        for signs in product((-1, 1), repeat=3):
            height = Matrix(signs) / 2
            outer = [height.dot(vertices[0]-vertices[1]), height.dot(vertices[3]-vertices[2])]
            assert sorted(abs(delta.subs(R, 0)) for delta in outer) == [0, 1]
            for delta in outer:
                correction = cancel((delta - delta.subs(R, 0)) / R)
                assert coefficient_bound(correction, (*scale_bounds, angle**2)) <= 4
                if delta.subs(R, 0) == 0:
                    assert coefficient_bound(correction, (*scale_bounds, angle**2)) <= 1

    radius_error = 256*angle
    rate_factor = (1+radius_error) / (1-radius_error)
    rate_lower, rate_upper = Rational(999, 1000), Rational(1001, 1000)
    assert rate_lower < rate_factor**-2 and rate_factor**2 < rate_upper
    assert (rate_factor * rate_upper / rate_lower)**2 < Rational(9, 8)
    assert 2048*angle < Rational(1, 100)
    assert 4*angle < Rational(1, 64*100)
    integrand_lower = (1-radius_error) * (1-64*angle) * rate_lower**2
    integrand_upper = (1+radius_error) * (1+64*angle) * rate_upper**2
    assert integrand_lower > Rational(99, 100) and integrand_upper < Rational(101, 100)
    assert Rational(98, 100)*Rational(99, 100) - Rational(9, 32)*Rational(102, 100)*Rational(101, 100) > Rational(1, 2)
    assert 512 * 576 < 2**19


if __name__ == "__main__":
    verify_branches()
    verify_angle_bounds()
    verify_cayley_calibration()
    verify_cubic_waist_axis()
    verify_off_waist()
    print("Verified exact branches, induced tip and selected regular-seed inequalities, and Cayley calibration.")
