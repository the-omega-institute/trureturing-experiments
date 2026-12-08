"""Fixed-mode quadratic matching for the leading connected radiation phase.

Run with Python 3, NumPy and SciPy. The symbol coefficients and illustrative
Bose factors are evaluated exactly. Time ordering uses a compact bump fixture.
"""

from collections import Counter
from fractions import Fraction
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


Q = Fraction
C = 1 / sqrt(3)
PREF = (1 / (3 * C))**3 / (4 * C**3.5 * sqrt(2 * (2 * pi)**3))
GAMMA = pi / (5 * C)


def angular_average(left, right):
    return sum(
        a * b * Q(1, 2 * (i + j) + 1)
        for i, a in enumerate(left) for j, b in enumerate(right)
    )


def symbol_polynomials():
    first, transverse = (1, -3), (1, -1)
    x_forms = ((Q(1, 18), first), (-Q(1, 108), transverse))
    y_forms = ((Q(5, 18), first), (-Q(1, 18), transverse))

    def product_terms(left, right):
        coefficients = [Q(0)] * 3
        for i, (a, form_a) in enumerate(left):
            for j, (b, form_b) in enumerate(right):
                coefficients[i + j] += 8 * a * b * angular_average(form_a, form_b)
        return coefficients

    a = product_terms(y_forms, y_forms)
    b = product_terms(x_forms, x_forms)
    d = product_terms(x_forms, y_forms)
    assert a == [Q(40, 81), -Q(16, 243), Q(16, 1215)]
    assert b == [Q(8, 405), -Q(8, 3645), Q(4, 10935)]
    assert d == [Q(8, 81), -Q(44, 3645), Q(8, 3645)]
    print("Exact degree-two polynomials in K^2 t^2:", a, b, d)
    return a, b, d


def angular_signal(radius, direction_cosine_squared, time):
    angle = 1 - 3 * direction_cosine_squared
    transverse = 1 - direction_cosine_squared
    u = radius**2 * time**2
    x = 2 * PREF * sqrt(radius) * time**3 * (angle / 18 - u * transverse / 108)
    y = 2 * PREF * C / sqrt(radius) * time**2 * (5 * angle / 18 - u * transverse / 18)
    return x + 1j * y


def ladder(state, creators, annihilators):
    target = Counter(state)
    squared = 1
    for mode in annihilators:
        if target[mode] == 0:
            return (), 0
        squared *= target[mode]
        target[mode] -= 1
    for mode in creators:
        target[mode] += 1
        squared *= target[mode]
    return tuple(sorted(target.elements())), squared


def quadratic_matrix_element(omega, a, b, d, source, target):
    # Fourier components at k and -k. Each term records a creator flag,
    # its momentum, and the coefficient in the oscillator field expansion.
    unit_q, unit_p = 1 / sqrt(2 * omega), sqrt(omega / 2)
    q = lambda k: ((False, k, unit_q), (True, -k, unit_q))
    p = lambda k: ((False, k, -1j * unit_p), (True, -k, 1j * unit_p))
    element = 0j
    for mode in (-1, 1):
        for left, right, weight in (
            (q, q, a / 2), (p, p, b / 2), (q, p, d / 2), (p, q, d / 2),
        ):
            for first in left(mode):
                for other in right(-mode):
                    creators = [term[1] for term in (first, other) if term[0]]
                    annihilators = [term[1] for term in (first, other) if not term[0]]
                    result, squared = ladder(source, creators, annihilators)
                    if result == target:
                        element += weight * first[2] * other[2] * sqrt(squared)
    return element


def check_quadratic_match(polynomials):
    nodes, weights = roots_legendre(12)
    for radius in (1., sqrt(2), 5.):
        omega = C * radius
        for time in (.7, 1.25, 2.):
            u = (radius * time)**2
            a0, b0, d0 = [np.polynomial.polynomial.polyval(u, row) for row in polynomials]
            a = GAMMA * PREF**2 * C**3 * time**4 * float(a0)
            b = GAMMA * PREF**2 * time**6 / C * float(b0)
            d = -GAMMA * PREF**2 * C * time**5 * float(d0)
            signal = angular_signal(radius, nodes**2, time)
            expected_diagonal = GAMMA * np.dot(weights, np.abs(signal)**2) / 2
            expected_pair = -GAMMA * np.dot(weights, signal**2) / 2
            diagonal = quadratic_matrix_element(omega, a, b, d, (1,), (1,))
            pair = quadratic_matrix_element(omega, a, b, d, (), (-1, 1))
            reverse = quadratic_matrix_element(omega, a, b, d, (-1, 1), ())
            np.testing.assert_allclose(diagonal, expected_diagonal, rtol=4e-15)
            np.testing.assert_allclose(pair, expected_pair, rtol=4e-15)
            np.testing.assert_allclose(reverse, pair.conjugate(), rtol=4e-15)
            assert abs(pair.imag) > 0
    print("Nine quadratic ladder fixtures reproduce the connected diagonal and complex pair coefficients.")


def check_cubic_paths():
    split = 3 / 8 + 1j / 4
    stimulated = -split
    pathways = []
    for spectator, first, other in ((1, 7, -8), (-1, -7, 8)):
        assert spectator + first + other == 0
        triple, create_squared = ladder((), (spectator, first, other), ())
        pair, join_squared = ladder(triple, (-spectator,), (first, other))
        assert pair == (-1, 1) and create_squared == join_squared == 1
        pathways.append(stimulated * split)
    assert sum(pathways) == -2 * split**2
    for population in (0, 1, 4, 12):
        _, squared = ladder((1,) * population, (1, 7, -8), ())
        assert squared == population + 1
        assert squared - 1 == population
    print("Two cubic paths create the opposite pair with product -2 A_split^2.")
    print("Vacuum subtraction changes the exact stimulated factor from m+1 to m.")


def check_time_order():
    start, stop, soft_frequency = .65, 1.9, 2 * C
    radius, cosine_squared = 2, Q(2, 5)
    nodes, weights = roots_legendre(180)

    def f(t):
        z = (2 * t - start - stop) / (stop - start)
        return np.exp(-1 / (1 - z**2))

    def split(t):
        return f(t) * angular_signal(radius, float(cosine_squared), t)

    def stimulated(t):
        return -split(t)

    def correlation(lag, pairing):
        width = (stop - start - lag) / 2
        if width <= 0:
            return 0j
        times = (start + stop + lag) / 2 + width * nodes
        earlier = times - lag
        if pairing:
            kernel = 2 * np.exp(1j * soft_frequency * (times + earlier)) * split(times) * stimulated(earlier)
        else:
            kernel = (
                np.exp(1j * soft_frequency * lag) * split(times) * split(earlier).conjugate()
                + np.exp(-1j * soft_frequency * lag) * stimulated(times).conjugate() * stimulated(earlier)
            )
        return width * np.dot(weights, kernel)

    for pairing in (False, True):
        equal_time = correlation(0., pairing)
        assert abs(equal_time) > 1e-8
        previous_error = None
        for hard_frequency in (32., 128., 512.):
            def weighted(part, oscillation):
                return quad(
                    lambda lag: getattr(correlation(lag, pairing), part),
                    0., stop - start, weight=oscillation, wvar=hard_frequency,
                    epsabs=3e-18, epsrel=1e-10,
                )[0]

            dyson = complex(
                -weighted("real", "cos") - weighted("imag", "sin"),
                weighted("real", "sin") - weighted("imag", "cos"),
            )
            expected = 1j * equal_time / hard_frequency
            error = abs(dyson / expected - 1)
            if previous_error is not None:
                assert error < previous_error
            previous_error = error
        assert error < .007
        print(f"Pair transition {pairing}, time-ordered relative error at hard frequency 512 is {error:.6g}.")


if __name__ == "__main__":
    check_quadratic_match(symbol_polynomials())
    check_cubic_paths()
    check_time_order()
