"""Exact finite checks for the uniform small-angle native triple classification."""

from collections import Counter
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, QQ, Rational, cancel, expand, fraction, gcdex, resultant, radsimp, sqrt, symbols

native = run_path(str(Path(__file__).with_name("native-short-right-stabilizer.py")))
act = native["act"]
C = native["ENDPOINT_HALF_TURN"]
actions = sorted(set(native["tetrahedral_actions"]()) - {native["IDENTITY"], C})
t, z, R = symbols("t z R", real=True)
alpha = (3 - sqrt(5)) / 2
rho = Rational(1, 2**16)
angle = Rational(1, 2**26)
COMPARABLE = ((3, 1, 2), (-3, -1, 2))
CUBIC = ((-2, -3, 1), (2, 3, 1))
COLLAPSED = (
    ((-3, -1, 2), (-1, 2, -3)),
    ((-3, -1, 2), (3, -1, -2)),
    ((-2, -3, 1), (-1, 2, -3)),
    CUBIC,
    ((1, -2, -3), (-1, 2, -3)),
)


def equations(pair):
    return native["route_equations"](*pair, Matrix([1, t, z]), R)[1]


def conjugate(pair, transform):
    return tuple(tuple(act(transform, act(word, transform))) for word in pair)


def collapsed_representative(pair):
    forms = set()
    for second_sign, third_sign in product((-1, 1), repeat=2):
        first, second = conjugate(pair, (1, 2 * second_sign, 3 * third_sign))
        forms.add((first, second))
        forms.add((tuple(act(C, second)), tuple(act(C, first))))
    return min(forms)


def radical_upper(value):
    lower = Rational(2236067977499789, 10**15)
    upper = Rational(2236067977499790, 10**15)
    assert lower**2 < 5 < upper**2
    poly = Poly(expand(radsimp(value)), sqrt(5))
    assert poly.degree() <= 1
    constant, radical = poly.nth(0), poly.nth(1)
    assert constant.is_Rational and radical.is_Rational
    return max(abs(constant + radical * lower), abs(constant + radical * upper))


def norm_bound(expression, widths):
    return sum(abs(coefficient) * widths[0]**i * widths[1]**j * widths[2]**k
               for (i, j, k), coefficient in Poly(expression, t, z, R).terms())


def check_leading_cover():
    gcd_counts = Counter()
    collapsed_counts = Counter()
    isolated = Counter()
    singular = set()
    max_residual = 0
    for pair in permutations(actions, 2):
        residuals = equations(pair)
        leading = residuals.subs({z: 0, R: 0})
        gcd = Poly(0, t, domain=QQ)
        weights = []
        for value in leading:
            current = Poly(value, t, domain=QQ)
            if current.is_zero:
                weights.append(Poly(0, t, domain=QQ))
                continue
            left, right, gcd = gcdex(gcd, current)
            weights = [left * weight for weight in weights] + [right]
        assert expand(sum(weight.as_expr() * value for weight, value in zip(weights, leading))
                      - gcd.as_expr()) == 0
        assert sum(abs(c) for weight in weights for c in weight.coeffs()) <= 1
        for residual, value in zip(residuals, leading):
            max_residual = max(max_residual,
                               norm_bound(residual - value, (1, Rational(3, 2), Rational(3, 4))))
        gcd_counts[gcd.as_expr()] += 1
        if gcd.eval(0) == 0:
            collapsed_counts[collapsed_representative(pair)] += 1
        for base in (1, alpha):
            if expand(gcd.eval(base)) != 0:
                continue
            jacobian = residuals.jacobian([t, z, R])
            center = jacobian.subs({t: base, z: 0, R: 0})
            if expand(center.det()) == 0:
                assert base == 1
                singular.add(pair)
                continue
            hessian = max(sum(norm_bound(entry.diff(coord), (2, 1, 1))
                              for entry in row for coord in (t, z, R))
                          for row in jacobian.tolist())
            assert hessian < 15000
            assert max(sum(map(radical_upper, row)) for row in center.inv().tolist()) < 3
            isolated[base] += 1
    assert gcd_counts == {
        1: 13, t**2: 13, t**2 + t: 6, t + 1: 6, t**2 - t: 6, t - 1: 6,
        t**2 + t + 1: 16, t**2 - t + 1: 16, t**2 + 3*t + 1: 4, t**2 - 3*t + 1: 4,
    }
    assert max_residual < 2**14
    assert isolated == {1: 8, alpha: 4}
    assert singular == {
        conjugate(COMPARABLE, (axes[0], axes[1], sign * 3))
        for axes in ((1, 2), (2, 1)) for sign in (-1, 1)
    }
    assert collapsed_counts == dict(zip(COLLAPSED, (8, 4, 8, 4, 1)))
    assert 2**14 * angle**2 < Rational(3, 4) * (rho / 4)**2
    assert Rational(1, 3) - 7500 * rho > Rational(1, 5)
    print(f"90 leading gcd and Bezout checks, 12 isolated bases, residual bound {max_residual}.")


def eliminate_collapsed_cases():
    expected = (
        (3, -32768, 10190848, -2*t*(t + 1)*(t**2 - t - 1)),
        (3, -4096, 307200, 4*t**3),
        (4, 16384, 3784704, -2*t**2*(t**2 - t - 1)),
    )
    for pair, (order, constant, tail, axis) in zip(COLLAPSED, expected):
        first, second, endpoint = equations(pair)
        scale = cancel(-first.subs(R, 0) / first.diff(R))
        corner = fraction(cancel(second.subs(R, scale)))[0]
        end = fraction(cancel(endpoint.subs(R, scale)))[0]
        projection = Poly(resultant(corner, end, t), z)
        assert projection.terms()[-1] == ((order,), constant)
        assert sum(abs(c) for _, c in projection.terms()[:-1]) == tail
        assert rho * tail < abs(constant)
        assert expand(corner.subs(z, 0) - axis) == 0
    first, second, endpoint = equations(COLLAPSED[-1])
    scale = cancel(-first.subs(R, 0) / first.diff(R))
    assert expand(first - second) == 0
    assert cancel(endpoint.subs(R, scale) - 4*(z**2-t**2)/(1+t**2)) == 0
    for sign in (-1, 1):
        assert cancel(scale.subs(z, sign*t) - 1/(2*(1+t**2))) == 0
    print("Three collapsed resultant exclusions and the double-collapse scale checked.")


def check_branch(pair, base, first_derivative):
    first, second, endpoint = equations(pair)
    assert expand(first - second) == 0
    residual = Matrix([first, endpoint]).subs(t, t + base)
    assert residual.subs({t: 0, z: 0, R: 0}) == Matrix([0, 0])
    derivative = residual.jacobian([t, z])
    inverse = derivative.subs({t: 0, z: 0, R: 0}).inv()
    defect = Matrix.eye(2) - inverse * derivative
    bounds = [[norm_bound(entry, (rho, rho, rho)) for entry in row] for row in defect.tolist()]
    assert max(map(sum, bounds)) < Rational(1, 2)
    center_step = -inverse * residual.subs({t: 0, z: 0})
    assert max(norm_bound(entry, (0, 0, rho/16)) for entry in center_step) < rho/2
    assert center_step.diff(R).subs(R, 0) == Matrix(first_derivative)


if __name__ == "__main__":
    check_leading_cover()
    eliminate_collapsed_cases()
    check_branch(COMPARABLE, 1, [Rational(1, 2), Rational(-3, 2)])
    check_branch(CUBIC, 0, [0, Rational(-1, 2)])
    assert 2 * Rational(3, 2) * angle**2 < rho/16
    print("Uniform branch uniqueness and existence certified for both surviving word classes.")
