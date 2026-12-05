"""Verify the coordinate-waist equal-outer middle-collapse coefficients."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational, expand, simplify, symbols


source = run_path(str(Path(__file__).with_name("native-waist-double-collapse-replay.py")))
meridian, waypoint, axis = source["basis"]
metric = source["leading_metric"](meridian)
angular = source["angular"]
pairing_coefficients = source["pairing_coefficients"]
b, c, delta, mu, nu = symbols("b c delta mu nu", real=True)
origin = {b: 0, c: 0, delta: 0, mu: 0, nu: 0}


def check(first_sign, last_sign):
    x = Matrix([first_sign*c, first_sign*b, 1])
    native_first = Matrix([b, 1, c])
    comparison = Matrix([-b, 1, -c])
    native_second = native_first + delta*Matrix([1, mu, nu])
    terminal = Matrix([last_sign*native_second[2], -last_sign*native_second[0], -native_second[1]])

    area = (x.cross(native_first) + native_first.cross(native_second) +
            native_second.cross(terminal) - x.cross(comparison) - comparison.cross(terminal))
    axial_numerator = expand((terminal-x).dot(area))
    assert axial_numerator.subs(delta, 0) == 0
    assert axial_numerator.diff(delta).subs(origin) == 2
    assert expand(area.dot(waypoint).subs(delta, 0)) == 4*b + 2*(last_sign-first_sign)*c**2

    second, fourth = pairing_coefficients(meridian, x, comparison, terminal)
    assert simplify(fourth.subs(origin) - angular) == 0
    assert second.diff(c).subs(origin) == 0
    assert simplify(second.diff(b).subs(origin) - angular*(first_sign-last_sign)) == 0
    assert simplify(second.diff(c, 2).subs(origin)/2 + Rational(first_sign*last_sign, 2) + angular) == 0
    if first_sign != last_sign:
        implied_b = (first_sign - last_sign)*c**2 / 2
        coefficient = expand(second.subs({b: implied_b, delta: 0})).coeff(c, 2)
        assert simplify(coefficient - angular - Rational(1, 2)) == 0

    native_chords = (native_first-x, terminal-native_second)
    comparison_chords = (comparison-x, terminal-comparison)
    for parameter in (b, delta):
        # The four strong limiting lengths agree, so their first derivatives
        # differ by this same signed sum of squared-length derivatives.
        squared = sum(chord.dot(metric*chord) for chord in native_chords)
        squared -= sum(chord.dot(metric*chord) for chord in comparison_chords)
        assert expand(squared).diff(parameter).subs(origin) == 0


if __name__ == "__main__":
    for first_sign, last_sign in product((-1, 1), repeat=2):
        check(first_sign, last_sign)
    print("Verified the right, area, and first-length coefficients for all four sign choices.")
