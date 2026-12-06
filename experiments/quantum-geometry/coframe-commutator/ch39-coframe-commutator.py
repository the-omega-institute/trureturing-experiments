"""Replay the flat scalar commutator correction by unsymmetrized coframe shifts."""

from fractions import Fraction
from itertools import product


AXES = range(4)
SPACINGS = (Fraction(5, 4), Fraction(2), Fraction(3, 2), Fraction(7, 3))
PERIODS = (5, 7, 5, 5)
ZERO = (0, 0, 0, 0)


def shift(site, axis, offset):
    moved = list(site)
    moved[axis] += offset
    return tuple(moved)


def periodic(site):
    return tuple(c % (2 * n) for c, n in zip(site, PERIODS))


def variation(label, field, site):
    result = Fraction()
    for axis in AXES:
        plus = label(axis, shift(site, axis, 1))
        minus = label(axis, shift(site, axis, -1))
        outgoing = field(shift(site, axis, 2)) - field(site)
        incoming = field(site) - field(shift(site, axis, -2))
        result += (plus * outgoing + minus * incoming) / (2 * SPACINGS[axis])
    return result


def commutator(xi, zeta, field, site):
    return (
        variation(xi, lambda p: variation(zeta, field, p), site)
        - variation(zeta, lambda p: variation(xi, field, p), site)
    )


def gradient(label, mu, nu, midpoint):
    return (label(nu, shift(midpoint, mu, 1)) - label(nu, shift(midpoint, mu, -1))) / SPACINGS[mu]


def integrated(coframe, vertex, nu, destination):
    """Start at the outgoing nu-edge and walk in coordinate order."""
    current = shift(vertex, nu, 1)
    result = Fraction()
    for mu in AXES:
        difference = destination[mu] - current[mu]
        assert difference % 2 == 0
        direction = 1 if difference >= 0 else -1
        for _ in range(abs(difference) // 2):
            midpoint = shift(current, mu, direction)
            result += direction * SPACINGS[mu] * coframe(mu, nu, midpoint)
            current = shift(current, mu, 2 * direction)
    assert current == destination
    return result


def split(label, site):
    constants = {axis: label(axis, shift(site, axis, 1)) for axis in AXES}

    def constant(axis, _p):
        return constants[axis]

    def deviation(axis, p):
        return label(axis, p) - constants[axis]

    return constant, deviation


def correction(coframe, label, field, site):
    constant, deviation = split(label, site)

    def reconstructed(axis, p):
        return integrated(coframe, site, axis, p)

    def weight(axis, p):
        return constant(axis, p) + deviation(axis, p) / 2

    return commutator(reconstructed, weight, field, site)


def check_repair(xi, zeta, field, site):
    shift_xi = lambda mu, nu, p: gradient(xi, mu, nu, p)
    shift_zeta = lambda mu, nu, p: gradient(zeta, mu, nu, p)
    _, deviation_zeta = split(zeta, site)

    scalar_locations = [site]
    scalar_locations.extend(shift(site, mu, side) for mu, side in product(AXES, (-2, 2)))
    for vertex in scalar_locations:
        for nu, side in product(AXES, (-1, 1)):
            edge = shift(vertex, nu, side)
            assert integrated(shift_zeta, site, nu, edge) == deviation_zeta(nu, edge)

    before = commutator(xi, zeta, field, site)
    correction_difference = correction(shift_xi, zeta, field, site) - correction(
        shift_zeta, xi, field, site
    )
    assert correction_difference == before
    return before


def fixture(site, salt):
    code = sum((i + 3) ** 3 * value for i, value in enumerate(periodic(site)))
    return Fraction((code ** 2 + salt * code + salt ** 2) % 31 - 15, salt + 3)


def replay():
    xi = lambda nu, p: fixture(p, nu + 1)
    zeta = lambda nu, p: fixture(p, nu + 6)
    phi = lambda p: fixture(p, 11)
    vertices = [
        (0, 0, 0, 0), (2, 0, 8, 4), (8, 12, 0, 2),
        (4, 2, 6, 8), (6, 8, 2, 0),
    ]
    results = [check_repair(xi, zeta, phi, p) for p in vertices]
    assert all(results)

    translation = lambda nu, _p: Fraction(nu == 1)

    def rotation(nu, p):
        if nu == 1:
            return -p[2] * SPACINGS[2] / 2
        if nu == 2:
            return p[1] * SPACINGS[1] / 2
        return Fraction()

    def diagonal_delta(p):
        return Fraction(p == (0, 2, 2, 0))

    antisymmetric_xy = gradient(rotation, 1, 2, (0, 1, 1, 0))
    antisymmetric_yx = gradient(rotation, 2, 1, (0, 1, 1, 0))
    assert antisymmetric_xy == 1 and antisymmetric_yx == -1
    rotation_value = check_repair(translation, rotation, diagonal_delta, ZERO)
    assert rotation_value == Fraction(1, 6)
    print(f"{len(results)} rational commutators cancel under the coframe correction.")
    print(f"Translation–rotation witness {rotation_value} cancels with zero metric shift.")


def check_affine_action_limit():
    # The phase advances by one site under either a unit time or x shift.
    values = (Fraction(1), Fraction(1, 2), Fraction(-1, 2),
              Fraction(-1), Fraction(-1, 2), Fraction(1, 2))

    def phi(n):
        return values[n % len(values)]

    def translate(n):
        return (phi(n + 1) - phi(n - 1)) / 2

    def euler(n, field):
        time_second = field(n + 1) - 2 * field(n) + field(n - 1)
        space_second = field(n + 1) - 2 * field(n) + field(n - 1)
        return space_second - time_second

    assert all(euler(n, phi) == euler(n, translate) == 0 for n in range(len(values)))

    def stress_00(field, n):
        bilocal = (field(n) ** 2 - field(n + 1) * field(n - 1)) / 2
        spatial_trace = (field(n + 1) ** 2 - 2 * field(n) ** 2 + field(n - 1) ** 2) / 4
        return bilocal + spatial_trace

    plus = lambda n: phi(n) + translate(n)
    minus = lambda n: phi(n) - translate(n)
    # The stress is quadratic, so this symmetric difference gives its derivative.
    change = (stress_00(plus, 1) - stress_00(minus, 1)) / 2
    assert change == Fraction(9, 16)
    print(f"A constant label with zero coframe shift leaves cubic action variation {change}.")


if __name__ == "__main__":
    replay()
    check_affine_action_limit()
