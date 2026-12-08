"""Exact Fourier replay of the marked planar radiation cubic.

Run with Python 3. Fourier coefficients lie in Q(ic), where c=1/sqrt(3).
The replay compares the constraint jet, the reduced cubic, and its triads.
"""

from dataclasses import dataclass
from cmath import isclose
from fractions import Fraction as Q
from itertools import combinations, product
from math import pi, prod, sqrt


@dataclass(frozen=True)
class Coefficient:
    real: Q = Q(0)
    imaginary: Q = Q(0)

    def __add__(self, other):
        if isinstance(other, Coefficient):
            return Coefficient(self.real + other.real, self.imaginary + other.imaginary)
        return Coefficient(self.real + other, self.imaginary)

    __radd__ = __add__

    def __neg__(self):
        return Coefficient(-self.real, -self.imaginary)

    def __mul__(self, other):
        if isinstance(other, Coefficient):
            return Coefficient(
                self.real * other.real - self.imaginary * other.imaginary / 3,
                self.real * other.imaginary + self.imaginary * other.real,
            )
        return Coefficient(self.real * other, self.imaginary * other)

    __rmul__ = __mul__

    def conjugate(self):
        return Coefficient(self.real, -self.imaginary)

    def __complex__(self):
        return complex(float(self.real), float(self.imaginary) / sqrt(3))


IC = Coefficient(Q(0), Q(1))
C_SQUARED = Q(1, 3)
ZERO = Coefficient()


class Fourier:
    def __init__(self, terms):
        self.terms = {mode: value for mode, value in terms.items() if value != ZERO}

    def __add__(self, other):
        terms = self.terms.copy()
        for mode, value in other.terms.items():
            terms[mode] = terms.get(mode, ZERO) + value
        return Fourier(terms)

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        if not isinstance(other, Fourier):
            return Fourier({mode: value * other for mode, value in self.terms.items()})
        terms = {}
        for (mode, value), (other_mode, other_value) in product(self.terms.items(), other.terms.items()):
            summed = mode + other_mode
            terms[summed] = terms.get(summed, ZERO) + value * other_value
        return Fourier(terms)

    __rmul__ = __mul__

    def D(self):
        return Fourier({mode: mode * IC * value for mode, value in self.terms.items()})

    def average(self):
        return self.terms.get(0, ZERO)


EMPTY = Fourier({})


@dataclass(frozen=True)
class RadiationSlice:
    a: Q
    expansion: Q
    mass_squared: Q = Q(1)

    @property
    def volume(self):
        return self.a**3

    @property
    def h(self):
        return self.expansion / self.a

    @property
    def curvature_prefactor(self):
        return self.mass_squared * self.a / 2

    @property
    def pressure_enthalpy(self):
        return 4 * self.mass_squared * self.a * self.expansion**2


def trace_and_momentum(slice_, xi):
    a, expansion, mass_squared = slice_.a, slice_.expansion, slice_.mass_squared
    volume, h = slice_.volume, slice_.h
    prefactor, enthalpy = slice_.curvature_prefactor, slice_.pressure_enthalpy
    u = -xi.D() - 2 * expansion * xi
    W = 3 * mass_squared * a**2 * expansion * (xi.D() + expansion * xi)
    T1 = (prefactor / (h * C_SQUARED)) * u.D().D()
    p = W - T1
    quadratic = (
        (W * W - 2 * W * T1) * (1 / (3 * mass_squared * volume))
        + (prefactor / C_SQUARED) * (4 * u * u.D().D() + Q(7, 2) * u.D() * u.D())
        + (2 / (9 * enthalpy * a**2 * C_SQUARED)) * W.D() * W.D()
    )
    T2 = (-1 / (2 * h)) * quadratic
    cC1 = -Q(2, 3) * W.D()
    cC2 = p * u.D() - Q(2, 3) * T2.D()
    cubic = (
        (-2 / (3 * mass_squared * volume)) * T1 * T2
        - (prefactor / C_SQUARED) * (4 * u * u * u.D().D() + 7 * u * u.D() * u.D())
        + (1 / (enthalpy * a**2 * C_SQUARED)) * (cC1 * cC2 - u * cC1 * cC1)
    )
    return u, p, T1, T2, cubic


def direct_average(slice_, xi):
    return slice_.a * trace_and_momentum(slice_, xi)[-1].average()


def reduced_average(slice_, xi):
    first, second = xi.D(), xi.D().D()
    H = slice_.expansion
    reduced = (
        -Q(9, 2) * first * second * second
        - 5 * H * xi * second * second
        + (H**2 / 2) * first * first * first
        + 4 * H**3 * xi * first * first
    )
    return (slice_.a * slice_.curvature_prefactor / C_SQUARED) * reduced.average()


def jet_product(left, right):
    result = [EMPTY] * 4
    for i, first in enumerate(left):
        for j, second in enumerate(right[:4 - i]):
            result[i + j] = result[i + j] + first * second
    return tuple(result)


def constraint_jet(slice_, u, p, trace):
    a, mass_squared = slice_.a, slice_.mass_squared
    volume, h, enthalpy = slice_.volume, slice_.h, slice_.pressure_enthalpy
    exponential = (
        Fourier({0: Coefficient(Q(1))}), -2 * u, 2 * u * u, -Q(4, 3) * u * u * u
    )
    curvature = (EMPTY, 2 * u.D().D(), -Q(7, 2) * u.D() * u.D(), EMPTY)
    p_jet = (EMPTY, p, EMPTY, EMPTY)
    # The stored momentum jet is c C_x, so divide both squared-gradient terms by c^2.
    c_momentum = [
        -(Q(2, 3) * (trace_part + p_part).D()) for trace_part, p_part in zip(trace, p_jet)
    ]
    c_momentum[2] = c_momentum[2] + p * u.D()
    kinetic_p, kinetic_trace = jet_product(p_jet, p_jet), jet_product(trace, trace)
    gravity = jet_product(exponential, curvature)
    pressure = jet_product(exponential, jet_product(c_momentum, c_momentum))
    rest = Fourier({0: Coefficient(3 * mass_squared * volume * h**2)})
    residuals = [
        (1 / (3 * mass_squared * volume)) * (first - second)
        - (slice_.curvature_prefactor / C_SQUARED) * geometric
        + (1 / (2 * enthalpy * a**2 * C_SQUARED)) * material
        for first, second, geometric, material in zip(kinetic_p, kinetic_trace, gravity, pressure)
    ]
    residuals[0] = residuals[0] + rest
    return residuals


def check_constraint_jets():
    profile = Fourier({
        1: Coefficient(Q(2, 3), Q(1, 2)),
        -1: Coefficient(Q(2, 3), -Q(1, 2)),
        2: Coefficient(Q(1, 5), -Q(2, 7)),
        -2: Coefficient(Q(1, 5), Q(2, 7)),
        3: Coefficient(Q(1, 6)),
        -3: Coefficient(Q(1, 6)),
    })
    for slice_ in (RadiationSlice(Q(1), Q(1)), RadiationSlice(Q(3, 2), Q(2, 3), Q(5, 4))):
        u, p, T1, T2, cubic = trace_and_momentum(slice_, profile)
        T0 = Fourier({0: Coefficient(-3 * slice_.mass_squared * slice_.volume * slice_.h)})
        T3 = (-1 / (2 * slice_.h)) * cubic
        residuals = constraint_jet(slice_, u, p, (T0, T1, T2, T3))
        assert all(not residual.terms for residual in residuals)
        assert constraint_jet(slice_, u, p, (T0, T1, EMPTY, T3))[2].terms
        assert constraint_jet(slice_, u, p, (T0, T1, T2, EMPTY))[3].terms
        direct = direct_average(slice_, profile)
        assert direct == reduced_average(slice_, profile) and direct.imaginary == 0
    print("Two exact local constraint jets through degree three and their integrated cubic agree.")


def ordered_average(energy, slice_, modes):
    # Polarize the three legs. Dividing by two produces the ordered coefficient
    # for both equal and distinct incoming momenta.
    total = ZERO
    for count in range(4):
        for subset in combinations(modes, count):
            fields = {}
            for mode in subset:
                fields[mode] = fields.get(mode, ZERO) + 1
            total += (-1)**(3 - count) * energy(slice_, Fourier(fields))
    return total * Q(1, 2)


def bracket_terms(first, second, expansion):
    joined = first + second
    kpq = joined * first * second
    difference = joined**2 - first * second
    return (
        -Q(9, 2) * C_SQUARED**2 * kpq * difference * IC,
        Coefficient(-5 * expansion * C_SQUARED**2 * (
            first**2 * second**2 + joined**2 * (first**2 + second**2)
        )),
        Q(3, 2) * expansion**2 * C_SQUARED * kpq * IC,
        Coefficient(4 * expansion**3 * C_SQUARED * difference),
    )


def check_triads():
    speed = sqrt(float(C_SQUARED))
    coordinate_volume = (2 * pi)**3
    for first, second in ((1, 1), (1, 2), (2, 3), (4, 7)):
        joined = first + second
        modes = (first, second, -joined)
        assert sum(modes) == 0 and abs(first) + abs(second) == abs(joined)
        for slice_ in (RadiationSlice(Q(1), Q(1)), RadiationSlice(Q(8, 5), Q(5, 8))):
            terms = bracket_terms(first, second, slice_.expansion)
            expected = (slice_.a * slice_.curvature_prefactor / C_SQUARED) * sum(terms, ZERO)
            direct = ordered_average(direct_average, slice_, modes)
            assert direct == ordered_average(reduced_average, slice_, modes) == expected
            conjugate = ordered_average(direct_average, slice_, tuple(-mode for mode in modes))
            assert conjugate == expected.conjugate()
            frequencies = [speed * abs(mode) for mode in modes]
            length = 1 / (3 * sqrt(slice_.mass_squared) * speed * slice_.a * slice_.expansion)
            field_normalizations = [length / sqrt(2 * coordinate_volume * omega) for omega in frequencies]
            normalized = complex(direct) * coordinate_volume * prod(field_normalizations)
            vertex_prefactor = (
                slice_.a * slice_.curvature_prefactor * length**3
                / (2 * C_SQUARED * sqrt(2 * coordinate_volume) * sqrt(prod(frequencies)))
            )
            assert isclose(normalized, vertex_prefactor * complex(sum(terms, ZERO)), rel_tol=1e-14)
        print(f"Ordered triad {first}+{second}={joined} agrees with the trace jet and its conjugate.")

    example = sum(bracket_terms(1, 1, Q(1)), ZERO)
    assert example == Coefficient(Q(-1), Q(-2))
    print("At p=q=1 and H=1 the bracket is exactly -1-2ic.")


def check_scale_factor():
    # Along aH=1 with M fixed, L and the free Fourier normalizations are fixed.
    first = RadiationSlice(Q(1), Q(1))
    second = RadiationSlice(Q(5, 2), Q(2, 5))
    original = bracket_terms(1, 2, first.expansion)
    expanded = bracket_terms(1, 2, second.expansion)
    first_prefactor = first.a * first.curvature_prefactor
    second_prefactor = second.a * second.curvature_prefactor
    powers = (2, 1, 0, -1)
    for before, after, power in zip(original, expanded, powers):
        assert second_prefactor * after == first_prefactor * before * (second.a / first.a)**power
    print("Along aH=1 the four ordered-vertex contributions scale as a^2, a, 1, a^-1.")


if __name__ == "__main__":
    check_constraint_jets()
    check_triads()
    check_scale_factor()
