"""Mixed-sign marked radiation vertex and its hard-endpoint transfer.

Run with Python 3, NumPy and SciPy. Polarization is exact over Q(ic), with
(ic)^2=-1/3, before the time integrals are evaluated numerically.
"""

from fractions import Fraction
from itertools import permutations
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import sici


SOUND_SPEED = 1 / sqrt(3)
COORDINATE_VOLUME = (2 * pi)**3
# The background fixture sets M=a_rad=1 and hence L=1/(3c).
CHART_LENGTH = 1 / (3 * SOUND_SPEED)


class Laurent:
    """Sparse powers of the high index, time, and ic."""

    def __init__(self, coefficients):
        self.coefficients = {powers: value for powers, value in coefficients.items() if value}

    def __add__(self, other):
        if not isinstance(other, Laurent):
            other = monomial(other)
        added = self.coefficients.copy()
        for powers, value in other.coefficients.items():
            added[powers] = added.get(powers, 0) + value
        return Laurent(added)

    __radd__ = __add__

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        if not isinstance(other, Laurent):
            return Laurent({powers: value * other for powers, value in self.coefficients.items()})
        terms = {}
        for (a, b, i), first in self.coefficients.items():
            for (c, d, j), second in other.coefficients.items():
                powers = a + c, b + d, (i + j) % 2
                factor = Fraction(-1, 3) if i == j == 1 else 1
                terms[powers] = terms.get(powers, 0) + factor * first * second
        return Laurent(terms)

    __rmul__ = __mul__


def monomial(coefficient=1, index=0, time=0, imaginary=0):
    return Laurent({(index, time, imaginary): Fraction(coefficient)})


def ordered_bracket(k):
    """Extract the ordered coefficient from the unsimplified local constraint."""
    n = monomial(index=1)
    ic = monomial(imaginary=1)
    spatial = (-k * ic, (n + k) * ic, -n * ic)
    temporal = (k * ic, -(n + k) * ic, -n * ic)
    u = [derivative - monomial(2, time=-1) for derivative in temporal]
    W = [monomial(-3, time=1) * (shape + monomial(time=-1)) for shape in u]
    # These are the spatial D derivatives, with D=c d/dx.
    first_u = [derivative * shape for derivative, shape in zip(spatial, u)]
    second_u = [derivative * shape for derivative, shape in zip(spatial, first_u)]
    first_W = [derivative * value for derivative, value in zip(spatial, W)]
    first_trace = [monomial(Fraction(3, 2), time=3) * value for value in second_u]
    p = [value - trace for value, trace in zip(W, first_trace)]
    cC1 = [-Fraction(2, 3) * value for value in first_W]

    trace2 = {}
    for i, j in permutations(range(3), 2):
        quadratic = (
            monomial(Fraction(1, 3), time=-3) * (W[i] * W[j] - 2 * W[i] * first_trace[j])
            + monomial(Fraction(3, 2), time=1) * (
                4 * u[i] * second_u[j] + Fraction(7, 2) * first_u[i] * first_u[j]
            )
            + monomial(Fraction(1, 6), time=-1) * first_W[i] * first_W[j]
        )
        trace2[i, j] = monomial(Fraction(-1, 2), time=2) * quadratic

    full = Laurent({})
    for i, j, ell in permutations(range(3)):
        second_trace = trace2[j, ell]
        cC2 = p[j] * first_u[ell] - Fraction(2, 3) * (spatial[j] + spatial[ell]) * second_trace
        full += (
            monomial(Fraction(-2, 3), time=-2) * first_trace[i] * second_trace
            - monomial(Fraction(3, 2), time=2) * (
                4 * u[i] * u[j] * second_u[ell] + 7 * u[i] * first_u[j] * first_u[ell]
            )
            + Fraction(3, 4) * (cC1[i] * cC2 - u[i] * cC1[j] * cC1[ell])
        )
    # Divide by two for the ordered convention and by aA/c^2 = 3t^2/2.
    return monomial(Fraction(1, 3), time=-2) * full


def check_exact_leading():
    for k in (1, 2, 5):
        bracket = ordered_bracket(k)
        terms = bracket.coefficients
        assert max(index for index, _, _ in terms) == 5
        leading = {powers: value for powers, value in terms.items() if powers[0] == 5}
        assert leading == {(5, 1, 0): Fraction(-k, 9), (5, 0, 1): Fraction(-5, 9)}
    print("Raw constraint polarization gives the exact degree-five coefficient and cancels higher powers.")


def normalized_vertex_terms(k, indices):
    # The background prefactor adds two powers of t. Keep the actual
    # finite-index oscillator normalizations in the denominator.
    frequency_product = SOUND_SPEED**3 * k * indices * (indices + k)
    normalization = CHART_LENGTH**3 / (
        4 * SOUND_SPEED**2 * sqrt(2 * COORDINATE_VOLUME) * np.sqrt(frequency_product)
    )
    terms = {}
    for (index_power, time_power, imaginary), coefficient in ordered_bracket(k).coefficients.items():
        power = time_power + 2
        factor = float(coefficient) * ((1j * SOUND_SPEED) if imaginary else 1)
        terms[power] = terms.get(power, 0) + normalization * indices**index_power * factor
    return terms


def lambda_prefactor(k):
    return CHART_LENGTH**3 / (36 * SOUND_SPEED**3.5 * sqrt(2 * COORDINATE_VOLUME * k))


def check_vertex_limits():
    indices = np.array([32, 128, 512, 2048], dtype=float)
    for k in (1, 2):
        terms = normalized_vertex_terms(k, indices)
        for time in (.5, .9, 1.7):
            vertex = sum(coefficient * time**power for power, coefficient in terms.items())
            expected = -lambda_prefactor(k) * (k * time**3 + 5j * SOUND_SPEED * time**2)
            errors = np.abs(vertex / indices**4 / expected - 1)
            assert errors[-1] < .01 and errors[-1] < errors[0] / 30
    print("The finite-index oscillator normalization gives the predicted n^4 vertex at three times.")


def oscillatory_moments(indices, start, end, minimum, maximum):
    frequency = 2 * SOUND_SPEED * indices
    i_frequency = 1j * frequency
    first, last = np.exp(i_frequency * start), np.exp(i_frequency * end)
    assert minimum >= -1
    moments = {}
    if minimum == -1:
        sin_start, cos_start = sici(frequency * start)
        sin_end, cos_end = sici(frequency * end)
        moments[-1] = cos_end - cos_start + 1j * (sin_end - sin_start)
    moments[0] = (last - first) / i_frequency
    for power in range(1, maximum + 1):
        moments[power] = (last * end**power - first * start**power - power * moments[power - 1]) / i_frequency
    return moments


def transfer_derivatives(k, indices, start, end):
    terms = normalized_vertex_terms(k, indices)
    moments = oscillatory_moments(indices, start, end, min(terms), max(terms))
    return -2j * sum(coefficient.conjugate() * moments[power] for power, coefficient in terms.items())


def check_integrals():
    start, end = .63, 1.42
    for n in (2, 7, 32):
        indices = np.array([n], dtype=float)
        terms = normalized_vertex_terms(2, indices)
        frequency = 2 * SOUND_SPEED * n

        def integrand(time):
            conjugate = sum(coefficient[0].conjugate() * time**power for power, coefficient in terms.items())
            return -2j * np.exp(1j * frequency * time) * conjugate

        expected = complex(
            quad(lambda t: integrand(t).real, start, end, epsabs=1e-10, epsrel=1e-12)[0],
            quad(lambda t: integrand(t).imag, start, end, epsabs=1e-10, epsrel=1e-12)[0],
        )
        np.testing.assert_allclose(transfer_derivatives(2, indices, start, end)[0], expected, rtol=1e-11)
    print("Independent direct quadrature agrees with the oscillatory endpoint recurrence.")


def check_hard_cutoffs():
    k = 2
    indices = np.arange(1, 4097 - k, dtype=float)
    for start, end, reciprocal in ((.65, 1.45, False), (3., 3. + pi / SOUND_SPEED, True)):
        factor = lambda_prefactor(k) / SOUND_SPEED
        first = k * start**3 - 5j * SOUND_SPEED * start**2
        last = k * end**3 - 5j * SOUND_SPEED * end**2
        phase_step = np.exp(2j * SOUND_SPEED * (end - start))
        assert (abs(phase_step - 1) < 1e-12) == reciprocal
        expected = factor**2 * (abs(last - first)**2 if reciprocal else abs(first)**2 + abs(last)**2) / 7
        exact = transfer_derivatives(k, indices, start, end)
        edge = factor * indices**3 * (
            last * np.exp(2j * SOUND_SPEED * indices * end) - first * np.exp(2j * SOUND_SPEED * indices * start)
        )
        error = np.abs(exact - edge) / (factor * indices**2 * (abs(first) + abs(last)))
        assert np.max(error[127:]) < 12
        sums = np.cumsum(np.abs(exact)**2)
        print(f"reciprocal={reciprocal}, analytic squared-sum coefficient={expected:.10g}")
        relative_errors = []
        for cutoff in (32, 64, 128, 256, 512, 1024, 2048, 4096):
            # The largest participating momentum is k+n.
            weight = sums[cutoff - k - 1] / cutoff**7
            relative_errors.append(abs(weight / expected - 1))
            print(f"R={cutoff:4d}, squared transfer sum / R^7={weight:.10g}")
        assert relative_errors[-1] < .004 and relative_errors[-1] < relative_errors[0] / 30


if __name__ == "__main__":
    check_exact_leading()
    check_vertex_limits()
    check_integrals()
    check_hard_cutoffs()
