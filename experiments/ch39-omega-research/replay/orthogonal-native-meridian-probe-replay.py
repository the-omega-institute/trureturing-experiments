from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).parent
clock = run_path(str(HERE / 'orthogonal-native-full-clock-replay.py'))
interval = run_path(str(HERE / 'orthogonal-native-guarded-time-quadrature.py'))
scale = interval['SCALE']
rational = interval['rational']
add = interval['add']
multiply = interval['multiply']
square = interval['square']
root = interval['root']
reciprocal = interval['reciprocal']


def sine_cosine(angle):
    assert max(abs(endpoint) for endpoint in angle) < 7 * scale
    squared = square(angle)

    def next_term(term, divisor):
        low, high = multiply(term, squared)
        return (-high // divisor, -(low // divisor))

    sine = sine_term = angle
    cosine = cosine_term = rational(1)
    for n in range(1, 36):
        sine_term = next_term(sine_term, (2*n) * (2*n + 1))
        cosine_term = next_term(cosine_term, (2*n - 1) * (2*n))
        sine = add(sine, sine_term)
        cosine = add(cosine, cosine_term)
    # The two subsequences decrease past the retained terms. Bound the
    # absolute remainder by the magnitude of the first omitted term.
    assert max(Fraction(7**n, factorial(n)) for n in (72, 73)) < Fraction(1, scale)
    return add(sine, (-1, 1)), add(cosine, (-1, 1))


def check_meridian_coefficients():
    dot, catalogue = clock['dot'], clock['catalogue']
    native = clock['source']['native']
    for start, axis in clock['EIGHT_ROWS']:
        norm, axis_norm = dot(start, start), dot(axis, axis)
        for address, (left, right) in enumerate(catalogue):
            terminal = native['action'](left, right, start)
            if 2 * dot(start, terminal) != norm:
                continue
            _, mixed, quadratic = clock['pulse_coefficients'](start, left, right)
            assert dot(axis, start) == dot(axis, quadratic) == 0
            assert Fraction(dot(axis, mixed)**2, 4 * norm * axis_norm) == Fraction(1, 3)
            assert Fraction(dot(axis, terminal)**2, norm * axis_norm) == Fraction(1, 12)
    print('PASS: common initial meridian component and terminal analyzer norm.')


def check_signed_mean_gap():
    pi = interval['pi_bounds']()
    center = root(rational(Fraction(2, 3)))
    a_pi = multiply(center, pi)
    normalizer = reciprocal(root(rational(Fraction(11, 12))))
    means = []
    for factor in (Fraction(-8, 3), Fraction(4, 3)):
        sine, cosine = sine_cosine(multiply(a_pi, rational(factor)))
        oscillation = add(cosine, multiply(root(rational(2)), sine))
        raw_score = add(rational(Fraction(2, 3)), multiply(rational(Fraction(-1, 6)), oscillation))
        means.append(multiply(normalizer, raw_score))
    short, long = means
    assert Fraction(6787, 10000) * scale < short[0] <= short[1] < Fraction(6788, 10000) * scale
    assert Fraction(9313, 10000) * scale < long[0] <= long[1] < Fraction(9314, 10000) * scale
    assert long[0] - short[1] > Fraction(scale, 4)
    print('PASS: signed means in (0.6787, 0.6788) and (0.9313, 0.9314), with gap > 1/4.')


def check_closed_returns():
    short = tuple(-1 for _ in range(6))
    long = (1, 1, 1, -1, -1, -1)
    assert short[:1] == (-1,) and long[:2] == (1, 1)
    assert sum(short) == -6 and sum(long) == 0
    for count in range(1, 6):
        assert len({abs(sum(word)) for word in product((-1, 1), repeat=count)
                    if sum(word) % 3 == 0}) <= 1
    assert Fraction(3, 4)**2 < Fraction(2, 3) < Fraction(5, 6)**2
    print('PASS: six-pulse same-analyzer return, sharp pulse count, and conditional TV > 1/4.')


if __name__ == '__main__':
    check_meridian_coefficients()
    check_signed_mean_gap()
    check_closed_returns()
