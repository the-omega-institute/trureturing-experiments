"""Exact planar trace jets and finite-amplitude radiation residuals.

Run with Python 3. The replay uses Fraction Fourier coefficients and Decimal
evaluation at rational points on the unit circle. It checks a pure momentum
cosine and a planar shape/momentum seed with two Fourier harmonics.
"""

from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product


ORDER = 4


class Fourier:
    def __init__(self, terms):
        self.terms = {mode: Q(value) for mode, value in terms.items() if value}

    def __add__(self, other):
        result = self.terms.copy()
        for mode, value in other.terms.items():
            result[mode] = result.get(mode, 0) + value
        return Fourier(result)

    def __neg__(self):
        return -1 * self

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        if not isinstance(other, Fourier):
            return Fourier({mode: value * other for mode, value in self.terms.items()})
        result = defaultdict(Q)
        for (mode, value), (other_mode, other_value) in product(self.terms.items(), other.terms.items()):
            result[mode + other_mode] += value * other_value
        return Fourier(result)

    __rmul__ = __mul__

    def derived(self):
        # Actual differentiation adds i, which the full rows insert explicitly.
        return Fourier({mode: mode * value for mode, value in self.terms.items()})

    def mean(self):
        return self.terms.get(0, Q(0))

    def __eq__(self, other):
        return self.terms == other.terms


ZERO = Fourier({})
ONE = Fourier({0: 1})


def cosine(seed):
    return Fourier({mode: Q(value, 2) for frequency, value in seed.items() for mode in (frequency, -frequency)})


def jet_product(left, right):
    result = [ZERO] * (ORDER + 1)
    for i, left_value in enumerate(left):
        for j, right_value in enumerate(right[:ORDER + 1 - i]):
            result[i + j] = result[i + j] + left_value * right_value
    return result


@dataclass(frozen=True)
class Slice:
    a: Q
    h: Q
    mass_squared: Q = Q(1)

    @property
    def mass_volume(self):
        return self.mass_squared * self.a**3

    @property
    def rest_energy(self):
        return 3 * self.mass_volume * self.h**2

    @property
    def enthalpy(self):
        return Q(4, 3) * self.rest_energy

    @property
    def curvature_weight(self):
        return self.mass_volume / (2 * self.a**2)


def rows(slice_, u, p, trace):
    a = slice_.a
    enthalpy = slice_.enthalpy
    du, ddu = u.derived(), u.derived().derived()
    exponent = [ONE]
    for degree in range(1, ORDER + 1):
        exponent.append((-Q(2, degree)) * u * exponent[-1])

    bare_curvature = [ZERO, -2 * ddu, Q(7, 2) * du * du, ZERO, ZERO]
    curvature = jet_product(exponent, bare_curvature)

    source = [-Q(2, 3) * coefficient.derived() for coefficient in trace]
    source[1] = source[1] - Q(2, 3) * p.derived()
    source[2] = source[2] + p * du
    source_squared = jet_product(source, source)
    momentum_squared = [(-1 / a**2) * value for value in jet_product(exponent, source_squared)]
    momentum_fourth = jet_product(momentum_squared, momentum_squared)
    kinetic_shape = [ZERO, ZERO, p * p, ZERO, ZERO]
    kinetic_trace = jet_product(trace, trace)
    result = [
        (p_squared - t_squared) * (1 / (3 * slice_.mass_volume))
        - slice_.curvature_weight * ricci + (1 / (2 * enthalpy)) * squared
        - (1 / (12 * enthalpy**3)) * fourth
        for p_squared, t_squared, ricci, squared, fourth in zip(
            kinetic_shape, kinetic_trace, curvature, momentum_squared, momentum_fourth
        )
    ]
    result[0] = result[0] + slice_.rest_energy * ONE
    return result


def solve_trace_jet(slice_, u, p):
    trace = [(-3 * slice_.mass_volume * slice_.h) * ONE] + [ZERO] * ORDER
    for order in range(1, ORDER + 1):
        trace[order] = (-1 / (2 * slice_.h)) * rows(slice_, u, p, trace)[order]
    assert all(coefficient == ZERO for coefficient in rows(slice_, u, p, trace))
    return trace


def explicit_quartic(slice_, u, p, trace):
    _, T1, T2, T3, _ = trace
    du, ddu = u.derived(), u.derived().derived()
    # C_i=i times the following real Laurent coefficients.
    C1 = -Q(2, 3) * (T1 + p).derived()
    C2 = p * du - Q(2, 3) * T2.derived()
    C3 = -Q(2, 3) * T3.derived()
    R4 = Q(8, 3) * u * u * u * ddu + 7 * u * u * du * du
    material_squared = (
        -2 * C1 * C3 - C2 * C2 + 4 * u * C1 * C2 - 2 * u * u * C1 * C1
    ) * (1 / (2 * slice_.enthalpy * slice_.a**2))
    fluid_fourth = C1 * C1 * C1 * C1 * (-1 / (12 * slice_.enthalpy**3 * slice_.a**4))
    terms = (
        -(2 * T1 * T3 + T2 * T2) * (1 / (3 * slice_.mass_volume)),
        -slice_.curvature_weight * R4,
        material_squared,
        fluid_fourth,
    )
    return sum(terms, ZERO), fluid_fourth


def decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def circle_powers(real, imaginary, maximum):
    powers = {0: (Q(1), Q(0))}
    for index in range(1, maximum + 1):
        x, y = powers[index - 1]
        powers[index] = (real * x - imaginary * y, real * y + imaginary * x)
        powers[-index] = (powers[index][0], -powers[index][1])
    return powers


def sampled(coefficients, powers, derivative=0):
    value = Q(0)
    for mode, coefficient in coefficients.terms.items():
        real, imaginary = powers[mode]
        multiplier = (real, -mode * imaginary, -mode**2 * real)[derivative]
        value += coefficient * multiplier
    return decimal(value)


def exact_pressure(slice_, momentum_squared):
    if momentum_squared == 0:
        return decimal(slice_.rest_energy)
    scaled = momentum_squared / decimal(slice_.enthalpy)**2
    assert 0 < scaled < Decimal(".01")
    y = scaled
    two_thirds = Decimal(2) / 3
    for _ in range(80):
        update = scaled * (two_thirds * (1 - y).ln()).exp()
        if abs(update - y) < Decimal("1e-84"):
            y = update
            break
        y = update
    else:
        raise AssertionError("radiation velocity fixed point did not converge")
    inverse_factor = (-(1 - y).ln() / 3).exp()
    return decimal(slice_.rest_energy) * (1 + y / 3) * inverse_factor


def full_residual(slice_, u, p, trace, epsilon, powers):
    u_now = epsilon * sampled(u, powers)
    u_x = epsilon * sampled(u, powers, 1)
    u_xx = epsilon * sampled(u, powers, 2)
    p_now = epsilon * sampled(p, powers)
    p_x = epsilon * sampled(p, powers, 1)
    T = sum(epsilon**j * sampled(value, powers) for j, value in enumerate(trace))
    T_x = sum(epsilon**j * sampled(value, powers, 1) for j, value in enumerate(trace))
    source = p_now * u_x - Decimal(2) / 3 * (p_x + T_x)
    inverse_factor = (-2 * u_now).exp()
    momentum_squared = inverse_factor * source**2 / decimal(slice_.a)**2
    pressure = exact_pressure(slice_, momentum_squared)
    curvature = inverse_factor * (2 * u_xx - Decimal(7) / 2 * u_x**2)
    return (
        (p_now**2 - T**2) / (3 * decimal(slice_.mass_volume))
        - decimal(slice_.curvature_weight) * curvature + pressure
    )


def check_finite_residual(slice_, u, p, trace):
    phases = ((Q(1), Q(0)), (Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)))
    powers = [circle_powers(x, y, 8) for x, y in phases]
    omitted = trace.copy()
    omitted[2] = omitted[2] - omitted[2].mean() * ONE
    exact_zero = rows(slice_, u, p, omitted)
    lower_defect = -2 * slice_.h * trace[2].mean()
    assert exact_zero[:2] == [ZERO, ZERO]
    assert exact_zero[2] == lower_defect * ONE and lower_defect != 0
    # The quartic recurrence itself changes when the homogeneous T2 is omitted.
    assert explicit_quartic(slice_, u, p, omitted)[0] != explicit_quartic(slice_, u, p, trace)[0]

    with localcontext() as context:
        context.prec = 92
        residuals, omitted_residuals = [], []
        amplitudes = [Decimal(1) / divisor for divisor in (100, 200, 400, 800, 1600)]
        for epsilon in amplitudes:
            residuals.append(max(abs(full_residual(slice_, u, p, trace, epsilon, row)) for row in powers))
            omitted_residuals.append(max(
                abs(full_residual(slice_, u, p, omitted, epsilon, row)) for row in powers
            ))
        rates = [float(first / second) for first, second in zip(residuals, residuals[1:])]
        omitted_rate = omitted_residuals[-2] / omitted_residuals[-1]
        assert 30 < rates[-1] < 34
        assert abs(omitted_rate - 4) < Decimal(".02")
        assert abs(omitted_residuals[-1] / amplitudes[-1]**2 - abs(decimal(lower_defect))) < Decimal(".001")
    print(f"Constraint residual last halving ratio {rates[-1]:.8f}. "
          f"Omitting the trace mean gives {float(omitted_rate):.8f}.")


def check_fixtures():
    for slice_, shape, momentum in (
        (Slice(Q(1), Q(1)), ZERO, cosine({1: 1})),
        (Slice(Q(3, 2), Q(2, 3), Q(5, 4)),
         cosine({1: Q(2, 5), 2: Q(1, 9)}), cosine({1: Q(3, 5), 2: -Q(2, 7)})),
    ):
        trace = solve_trace_jet(slice_, shape, momentum)
        quartic, contact = explicit_quartic(slice_, shape, momentum, trace)
        assert (-1 / (2 * slice_.h)) * quartic == trace[4]
        print(f"Trace means T2={trace[2].mean()}, T4={trace[4].mean()}.")
        if shape == ZERO:
            assert trace[2].mean() == -Q(7, 72)
            assert trace[4].mean() == Q(77, 46656)
            assert (-Q(1, 2) * contact).mean() == Q(1, 20736)
            assert -2 * trace[4].mean() == -Q(77, 23328)
        check_finite_residual(slice_, shape, momentum, trace)


def check_fluid_and_kinetic():
    # y=z-2z^2/3. E/m0=1+2y/3+y^2/3.
    background = Slice(Q(3, 2), Q(2, 3))
    mass, s = background.rest_energy, background.enthalpy
    first = mass / s**2 * Q(2, 3)
    second = mass / s**4 * (Q(2, 3) * -Q(2, 3) + Q(1, 3))
    assert first == 1 / (2 * s) and 2 * second == -1 / (6 * s**3)
    with localcontext() as context:
        context.prec = 92
        S = Decimal("1e-14")
        coefficient = (exact_pressure(background, S) - decimal(mass) - S * decimal(first)) / S**2
        assert abs(coefficient / decimal(second) - 1) < Decimal("1e-13")

    shape = (Q(2), -Q(1, 2), -Q(3, 2))
    momentum = ((Q(1), Q(2), Q(-1)), (Q(2), Q(-2), Q(3)), (Q(-1), Q(3), Q(1)))
    commutator = [[(shape[i] - shape[j]) * momentum[i][j] for j in range(3)] for i in range(3)]
    norm_squared = sum(value**2 for row in commutator for value in row)
    assert norm_squared > 0
    order_four = sum(
        commutator[i][j] * commutator[j][i] / 4
        + momentum[i][j] * (shape[j] - shape[i]) * commutator[j][i] / 6
        for i, j in product(range(3), repeat=2)
    )
    # The symmetric-frame factor x/sinh(x)=1-x^2/6+... gives this independently.
    symmetrized = -sum(
        (shape[i] - shape[j])**2 * momentum[i][j]**2 / 12
        for i, j in product(range(3), repeat=2)
    )
    assert 2 * order_four == 2 * symmetrized == -norm_squared / 6
    print(f"Fluid second S derivative and logarithmic kinetic correction agree, commutator norm^2={norm_squared}.")


if __name__ == "__main__":
    check_fluid_and_kinetic()
    check_fixtures()
