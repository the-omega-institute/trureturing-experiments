"""Exact staggered-lattice witnesses for the local closure obstruction."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product


ORIGIN = (0, 0, 0, 0)
TIME, X, Y, Z = range(4)
AXES = (TIME, X, Y, Z)
SPACINGS = (Q(5, 4), Q(2), Q(3, 2), Q(7, 3))
SIGNATURE = (-1, 1, 1, 1)
COMPONENTS = tuple(combinations_with_replacement(AXES, 2))


def shift(point, axis, distance):
    moved = list(point)
    moved[axis] += distance
    return tuple(moved)


def mask(point):
    return tuple(coordinate % 2 for coordinate in point)


def component_mask(first_axis, second_axis):
    return tuple(int(axis == first_axis) ^ int(axis == second_axis) for axis in AXES)


def flat_scalar_action(label, field, point):
    assert mask(point) == ORIGIN
    center = field(point)
    return sum(
        (
            label(axis, shift(point, axis, 1)) * (field(shift(point, axis, 2)) - center)
            + label(axis, shift(point, axis, -1)) * (center - field(shift(point, axis, -2)))
        )
        / (2 * SPACINGS[axis])
        for axis in AXES
    )


def metric_shift(label, first_axis, second_axis, point):
    assert mask(point) == component_mask(first_axis, second_axis)

    def derivative(direction, component):
        plus = label(component, shift(point, direction, 1))
        minus = label(component, shift(point, direction, -1))
        return SIGNATURE[component] * (plus - minus) / SPACINGS[direction]

    return derivative(first_axis, second_axis) + derivative(second_axis, first_axis)


def wave_operator(field, point):
    center = field(point)
    return sum(
        SIGNATURE[axis]
        * (field(shift(point, axis, 2)) - 2 * center + field(shift(point, axis, -2)))
        / SPACINGS[axis] ** 2
        for axis in AXES
    )


def check_radius(radius):
    # One doubled coordinate unit is a half-step. The period is in full steps.
    patch_radius = 2 * (radius + 2)
    period = 2 * (radius + 2) + 3
    assert patch_radius + 2 < period

    def representative(point):
        return tuple((coordinate + period) % (2 * period) - period for coordinate in point)

    def in_patch(point):
        return max(map(abs, point)) <= patch_radius

    def translation(axis, edge):
        assert mask(edge) == tuple(int(index == axis) for index in AXES)
        return Q(axis == X and in_patch(representative(edge)))

    def rotation(axis, edge):
        assert mask(edge) == tuple(int(index == axis) for index in AXES)
        point = representative(edge)
        if not in_patch(point):
            return Q(0)
        if axis == X:
            return -point[Y] * SPACINGS[Y] / 2
        if axis == Y:
            return point[X] * SPACINGS[X] / 2
        return Q(0)

    # Inspect all ten metric components at their own staggered locations.
    checked_components = 0
    for first_axis, second_axis in COMPONENTS:
        location_mask = component_mask(first_axis, second_axis)
        coordinates = (
            range(-2 * radius + parity, 2 * radius + 1, 2) for parity in location_mask
        )
        for point in product(*coordinates):
            assert metric_shift(translation, first_axis, second_axis, point) == 0
            assert metric_shift(rotation, first_axis, second_axis, point) == 0
            checked_components += 1

    # The supported extensions do vary the metric at the edge of the patch.
    boundary_vertex = shift(ORIGIN, X, patch_radius)
    boundary_midpoint = shift(shift(boundary_vertex, X, 1), Y, 1)
    assert metric_shift(translation, X, X, boundary_vertex) == -2 / SPACINGS[X]
    assert metric_shift(rotation, X, Y, boundary_midpoint) == -Q(radius + 2)

    diagonal = shift(shift(ORIGIN, X, 2), Y, 2)

    def delta(point):
        assert mask(point) == ORIGIN
        return Q(representative(point) == diagonal)

    def harmonic(point):
        assert mask(point) == ORIGIN
        point = representative(point)
        if not in_patch(point):
            return Q(0)
        x = point[X] * SPACINGS[X] / 2
        y = point[Y] * SPACINGS[Y] / 2
        return x * x * y - y**3 / 3 + SPACINGS[Y] ** 2 * y / 3

    def commutator_at_origin(field):
        first = flat_scalar_action(
            translation, lambda point: flat_scalar_action(rotation, field, point), ORIGIN
        )
        second = flat_scalar_action(
            rotation, lambda point: flat_scalar_action(translation, field, point), ORIGIN
        )
        return first - second

    flat_stencil = (ORIGIN,) + tuple(
        shift(ORIGIN, axis, direction) for axis in AXES for direction in (-2, 2)
    )
    assert all(delta(point) == harmonic(point) == 0 for point in flat_stencil)
    assert commutator_at_origin(delta) == 1 / (4 * SPACINGS[Y]) == Q(1, 6)
    assert commutator_at_origin(harmonic) == SPACINGS[X] ** 2 == 4

    # Verify the shell equation throughout the interior of the cutoff patch.
    interior = range(-patch_radius + 2, patch_radius, 2)
    for point in product(interior, repeat=len(AXES)):
        assert wave_operator(harmonic, point) == 0

    print(
        f"Radius {radius}, period {period}: {checked_components} staggered locations "
        "tested for each metric shift. Diagonal witness 1/6, harmonic witness 4."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    for radius in (0, 1, 3):
        check_radius(radius)
