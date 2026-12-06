"""Check the staggered scalar Ward identity with a nonzero Euler residual."""

from fractions import Fraction
from itertools import product


AXES = range(4)
SIGNATURE = (-1, 1, 1, 1)
SPACINGS = (Fraction(1, 2), Fraction(2, 3), Fraction(3, 4), Fraction(4, 5))
PERIODS = (5, 3, 3, 3)
MASS = Fraction(2, 3)
COMPONENTS = tuple((mu, nu) for mu in AXES for nu in range(mu, 4))


def sites(*staggered_axes):
    ranges = [
        range(staggered_axes.count(axis) % 2, 2 * PERIODS[axis], 2)
        for axis in AXES
    ]
    return product(*ranges)


def shift(site, axis, offset):
    moved = list(site)
    moved[axis] = (moved[axis] + offset) % (2 * PERIODS[axis])
    return tuple(moved)


def difference(field, site, axis):
    return (field(shift(site, axis, 1)) - field(shift(site, axis, -1))) / SPACINGS[axis]


def second_difference(field, site, mu, nu):
    return difference(lambda p: difference(field, p, nu), site, mu)


def box(field, site):
    return sum(SIGNATURE[mu] * second_difference(field, site, mu, mu) for mu in AXES)


def stress(field, site, mu, nu):
    bilocal = Fraction(0)
    for s, t in product((-1, 1), repeat=2):
        left = shift(shift(site, mu, s), nu, t)
        right = shift(shift(site, mu, -s), nu, -t)
        bilocal += s * t * field(left) * field(right)
    bilocal /= 4 * SPACINGS[mu] * SPACINGS[nu]

    def square(p):
        return field(p) ** 2

    improvement = second_difference(square, site, mu, nu)
    if mu == nu:
        improvement -= SIGNATURE[mu] * box(square, site)
    return -bilocal + improvement / 4


def scalar_variation(field, label, site, corrected):
    center = field(site) if corrected else 0
    result = Fraction(0)
    for axis in AXES:
        plus = label(axis, shift(site, axis, 1)) * (field(shift(site, axis, 2)) - center)
        minus = label(axis, shift(site, axis, -1)) * (field(shift(site, axis, -2)) - center)
        result += (plus - minus) / (2 * SPACINGS[axis])
    return result


def fixture_value(site, salt):
    flat_index = sum((i + 2) ** 3 * x for i, x in enumerate(site))
    return Fraction((flat_index ** 2 + salt * flat_index + 2 * salt) % 23 - 11, salt + 2)


def check_ward_identity():
    phi = {p: fixture_value(p, 5) for p in sites()}
    euler = {p: box(phi.__getitem__, p) - MASS ** 2 * phi[p] for p in phi}
    assert any(euler.values())
    labels = {(mu, p): fixture_value(p, mu + 7) for mu in AXES for p in sites(mu)}

    def label(axis, site):
        return labels[axis, site]

    original = {
        (mu, nu, p): stress(phi.__getitem__, p, mu, nu)
        for mu, nu in COMPONENTS for p in sites(mu, nu)
    }
    improved = {
        (mu, nu, p): value + (SIGNATURE[mu] * phi[p] * euler[p] / 2 if mu == nu else 0)
        for (mu, nu, p), value in original.items()
    }

    def divergence(tensor, nu, p):
        return sum(
            SIGNATURE[mu] * difference(
                lambda q: tensor[min(mu, nu), max(mu, nu), q], p, mu
            )
            for mu in AXES
        )

    for nu, p in labels:
        left, right = shift(p, nu, -1), shift(p, nu, 1)
        expected = (euler[left] * phi[right] - euler[right] * phi[left]) / (2 * SPACINGS[nu])
        assert divergence(original, nu, p) == expected
        chain_rule = (phi[right] - phi[left]) * (euler[right] + euler[left])
        assert divergence(improved, nu, p) == chain_rule / (2 * SPACINGS[nu])

    for tensor, corrected in ((original, False), (improved, True)):
        matter_variation = sum(
            euler[p] * scalar_variation(phi.__getitem__, label, p, corrected) for p in phi
        )
        metric_variation = Fraction(0)
        for mu, nu in COMPONENTS:
            symmetry_factor = 1 if mu == nu else 2
            for p in sites(mu, nu):
                # The stored labels are contravariant. Lower them for the metric shift.
                h_shift = SIGNATURE[nu] * difference(lambda q: label(nu, q), p, mu)
                h_shift += SIGNATURE[mu] * difference(lambda q: label(mu, q), p, nu)
                metric_variation += (
                    symmetry_factor * SIGNATURE[mu] * SIGNATURE[nu]
                    * tensor[mu, nu, p] * h_shift / 2
                )
        assert matter_variation != 0
        assert matter_variation + metric_variation == 0
    assert all(scalar_variation(lambda _p: 1, label, p, True) == 0 for p in phi)
    assert any(scalar_variation(lambda _p: 1, label, p, False) != 0 for p in phi)
    print(f"Exact Ward cancellation and {len(labels)} edge identities for both stresses.")


def check_commutator():
    first = (0, 0, 0, 0)
    last = shift(first, 0, 4)

    def phi(p):
        return int(p == last)

    def xi(axis, p):
        return int(axis == 0 and p == shift(first, 0, 1))

    def zeta(axis, p):
        return int(axis == 0 and p == shift(first, 0, 3))

    def apply(label, field, p):
        return scalar_variation(field, label, p, True)

    composition = apply(xi, lambda p: apply(zeta, phi, p), first)
    reverse = apply(zeta, lambda p: apply(xi, phi, p), first)
    assert composition - reverse == 1 / (4 * SPACINGS[0] ** 2)
    assert reverse == 0
    assert phi(first) == 0 and all(
        phi(shift(first, axis, offset)) == 0 for axis in AXES for offset in (-2, 2)
    )
    print(f"Two-edge commutator at a vertex outside single-step support is {composition}.")


if __name__ == "__main__":
    check_ward_identity()
    check_commutator()
