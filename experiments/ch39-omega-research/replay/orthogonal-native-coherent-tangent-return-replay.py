from fractions import Fraction
from pathlib import Path
from runpy import run_path


probe = run_path(str(Path(__file__).with_name('orthogonal-native-meridian-probe-replay.py')))
clock = probe['clock']
interval = probe['interval']
scale = interval['SCALE']
rational = interval['rational']
subtract = interval['subtract']
multiply = interval['multiply']
root = interval['root']
reciprocal = interval['reciprocal']


def check_rotation_axes():
    dot, catalogue = clock['dot'], clock['catalogue']
    pulse_coefficients, cross4 = clock['pulse_coefficients'], clock['cross4']
    for (start, latitude), (_, _, representatives) in zip(clock['EIGHT_ROWS'], clock['source']['mountings']):
        axes = set()
        for address in representatives:
            x, mixed, quadratic = pulse_coefficients(start, *catalogue[address])
            complement = pulse_coefficients(start, *catalogue[address ^ 63])
            assert complement == (x, tuple(-value for value in mixed), quadratic)
            axis = cross4((x, mixed, quadratic))
            assert dot(axis, start) == 0 and dot(axis, axis) > 0
            assert 3 * dot(axis, latitude)**2 == 2 * dot(axis, axis) * dot(latitude, latitude)
            pivot = next(value for value in axis if value)
            axes.add(tuple(value / pivot for value in axis))
        assert len(axes) == 6
    print('PASS: every mounting has six oriented-pair axes on the required latitude cone.')


def check_preparation_weights():
    one = rational(1)
    angle = multiply(multiply(rational(4), interval['pi_bounds']()),
                     subtract(one, root(rational(Fraction(2, 3)))))
    _, cosine = probe['sine_cosine'](angle)
    weight = multiply(subtract((0, 0), cosine), reciprocal(subtract(one, cosine)))
    assert Fraction(1, 3) * scale < weight[0] <= weight[1] < Fraction(1, 2) * scale
    parameter = subtract(multiply(rational(3), weight), one)
    assert 0 < parameter[0] <= parameter[1] < Fraction(1, 2) * scale
    u = Fraction(11, 36)
    axial_amplitude = (1 - 2*u*u) / (1 + 2*u*u)
    transverse_amplitude = 2*u / (1 + 2*u*u)
    assert axial_amplitude**2 + 2*transverse_amplitude**2 == 1
    trial = rational((3*axial_amplitude**2 - 1)/2)
    amplitude = multiply(subtract(one, cosine), subtract(trial, parameter))
    amplitude = multiply(rational(Fraction(1, 3)), amplitude)
    assert interval['square'](amplitude)[1] < Fraction(scale, 10**8)

    # Exact algebraic identities used before substituting the transcendental cosine.
    for c in (Fraction(-3, 5), Fraction(-2, 3), Fraction(-9, 10)):
        w = -c / (1-c)
        t = 3*w - 1
        axial, transverse = (1+2*t)/3, (1-t)/3
        assert axial + 2*transverse == 1
        assert 2*axial/3 + transverse/3 == w
        assert c + (1-c)*w == 0
        error = Fraction(1, 100)
        assert c + (1-c)*(1+t+error)/3 == (1-c)*error/3
    print('PASS: positive calibrated density, zero return amplitude, and quadratic false-click bound.')
    print('PASS: the rational setting u=11/36 has false-click probability below 10^-8.')


if __name__ == '__main__':
    check_rotation_axes()
    check_preparation_weights()
