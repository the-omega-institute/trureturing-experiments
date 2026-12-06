"""Exact joint-shell test of the second-order staggered Ward action."""

from fractions import Fraction as Q
from itertools import product


AXES = range(4)
COMPONENTS = tuple(product(AXES, repeat=2))
PERIOD = 4
SIGNATURE = (-1, 1, 1, 1)
SPACINGS = (Q(1), Q(3), Q(3, 2), Q(3, 2))
P = (1, 1, 0, 2)
Q_MODE = (1, 1, 2, 0)
R = tuple(p + q for p, q in zip(P, Q_MODE))
COS = (1, 0, -1, 0)
SIN = (0, 1, 0, -1)
SIGNS = tuple(product((-1, 1), repeat=2))


def sites(*staggered_axes):
    ranges = [
        range(staggered_axes.count(axis) % 2, 2 * PERIOD, 2) for axis in AXES
    ]
    return product(*ranges)


def shift(site, axis, offset):
    moved = list(site)
    moved[axis] = (moved[axis] + offset) % (2 * PERIOD)
    return tuple(moved)


def character(wave, site, values):
    phase = sum(coefficient * coordinate for coefficient, coordinate in zip(wave, site))
    assert phase % 2 == 0
    return Q(values[(phase // 2) % PERIOD])


def difference(field, site, axis):
    return (field(shift(site, axis, 1)) - field(shift(site, axis, -1))) / SPACINGS[axis]


def box(field, site):
    center = field(site)
    return sum(
        SIGNATURE[axis]
        * (field(shift(site, axis, 2)) - 2 * center + field(shift(site, axis, -2)))
        / SPACINGS[axis] ** 2
        for axis in AXES
    )


def stress(bilinear, site, mu, nu, trace_correction):
    opposite = Q(0)
    simultaneous = Q(0)
    for left_sign, right_sign in SIGNS:
        forward = shift(shift(site, mu, left_sign), nu, right_sign)
        backward = shift(shift(site, mu, -left_sign), nu, -right_sign)
        opposite += left_sign * right_sign * bilinear(forward, backward)
        simultaneous += left_sign * right_sign * bilinear(forward, forward)
    scale = SPACINGS[mu] * SPACINGS[nu]
    result = (simultaneous - opposite) / (4 * scale)
    if mu == nu:
        result -= SIGNATURE[mu] * box(lambda point: bilinear(point, point), site) / 4
        result += SIGNATURE[mu] * trace_correction(site) / 2
    return result


def check_joint_shell():
    def phi(site):
        return character(P, site, COS) + character(Q_MODE, site, SIN)

    def tangent(site):
        return (phi(shift(site, 0, 2)) - phi(shift(site, 0, -2))) / (2 * SPACINGS[0])

    def nyquist(site):
        return character(R, site, COS)

    euler = {site: box(phi, site) for site in sites()}
    tangent_euler = {site: box(tangent, site) for site in sites()}
    assert all(value == 0 for value in euler.values())
    assert all(value == 0 for value in tangent_euler.values())
    assert all(
        tangent(site) == -character(P, site, SIN) + character(Q_MODE, site, COS)
        for site in sites()
    )

    first = (0, 0, 1, -1)
    second = (0, 4, -1, -1)
    polarization = {
        (mu, nu): Q(first[mu] * first[nu], 2) - Q(second[mu] * second[nu], 18)
        for mu, nu in COMPONENTS
    }

    def metric(mu, nu, site):
        return polarization[mu, nu] * nyquist(site)

    assert all(
        sum(SIGNATURE[mu] * metric(mu, mu, site) for mu in AXES) == 0 for site in sites()
    )
    for nu in AXES:
        for site in sites(nu):
            assert sum(
                SIGNATURE[mu] * difference(lambda point: metric(mu, nu, point), site, mu)
                for mu in AXES
            ) == 0
    for mu, nu in COMPONENTS:
        for site in sites(mu, nu):
            assert box(lambda point: metric(mu, nu, point), site) == 0

    symbol = tuple(2 / spacing for spacing in SPACINGS)
    opposite_symbol = (Q(0), Q(0), -1 / SPACINGS[2], 1 / SPACINGS[3])
    assert sum(sign * value**2 for sign, value in zip(SIGNATURE, symbol)) == 0

    def square(left, right):
        return phi(left) * phi(right)

    def polarized(left, right):
        return phi(left) * tangent(right) + tangent(left) * phi(right)

    def trace_term(site):
        return phi(site) * euler[site]

    def trace_derivative(site):
        return tangent(site) * euler[site] + phi(site) * tangent_euler[site]

    cell_count = PERIOD ** len(AXES)
    action_derivative = Q(0)
    for mu, nu in COMPONENTS:
        projection = Q(0)
        derivative_projection = Q(0)
        for site in sites(mu, nu):
            mode = nyquist(site)
            assert mode in (-1, 1)
            assert character(R, site, SIN) == 0
            projection += mode * stress(square, site, mu, nu, trace_term)
            derivative_projection += mode * stress(polarized, site, mu, nu, trace_derivative)
        assert projection == 0
        kernel = opposite_symbol[mu] * opposite_symbol[nu] - symbol[mu] * symbol[nu] / 4
        assert derivative_projection == 2 * cell_count * kernel
        raised_derivative = SIGNATURE[mu] * SIGNATURE[nu] * derivative_projection
        action_derivative += polarization[mu, nu] * raised_derivative / 2

    assert action_derivative == Q(2048, 9)
    assert action_derivative / cell_count == Q(8, 9)
    print("Scalar and transverse trace-free metric satisfy their free stencil equations.")
    print("All staggered stress projections onto the Nyquist mode are exactly zero.")
    print(f"Ward coupling variation: {action_derivative} on {cell_count} cells, or 8/9 per cell.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_joint_shell()
