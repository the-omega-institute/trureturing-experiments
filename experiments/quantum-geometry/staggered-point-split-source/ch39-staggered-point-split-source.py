"""Exact staggered midpoint scalar stress and compact metric response."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


AXES = range(4)
SPACE = range(1, 4)
SPACINGS = (1, 2, 2, 2)
ETA = (-1, 1, 1, 1)
ORIGIN = (0, 0, 0)
SIGNS = (-1, 1)
ZERO = Fraction(0)
COMPONENTS = tuple((mu, nu) for mu in AXES for nu in range(mu, 4))


def shift(site, axis, distance):
    moved = list(site)
    moved[axis] += distance
    return tuple(moved)


def combine(*terms):
    sums = defaultdict(Fraction)
    for field, coefficient in terms:
        for site, value in field.items():
            sums[site] += value * coefficient
    return {site: value for site, value in sums.items() if value}


def space_difference(field, axis):
    step = Fraction(1, SPACINGS[axis])
    forward = {shift(site, axis - 1, -1): value for site, value in field.items()}
    backward = {shift(site, axis - 1, 1): value for site, value in field.items()}
    return combine((forward, step), (backward, -step))


def positive_laplacian(field):
    return combine(*((space_difference(space_difference(field, axis), axis), -1)
                     for axis in SPACE))


def evolve_scalar(first, last):
    slices = {0: {ORIGIN: Fraction(1)}, 1: {}}
    for centers, direction in ((range(0, first, -1), -1), (range(1, last), 1)):
        for time in centers:
            current = slices[time]
            other = slices[time - direction]
            slices[time + direction] = combine(
                (current, 2), (other, -1), (positive_laplacian(current), -1)
            )
    return {(2 * time, *site): value for time, field in slices.items()
            for site, value in field.items()}


def double_difference(field, site, mu, nu):
    return sum(
        first * second * field(shift(shift(site, mu, first), nu, second))
        for first, second in product(SIGNS, repeat=2)
    ) / (SPACINGS[mu] * SPACINGS[nu])


def source_at(field, site, mu, nu):
    def square(location):
        return field(location)**2

    bilocal = sum(
        first * second *
        field(shift(shift(site, mu, first), nu, second)) *
        field(shift(shift(site, mu, -first), nu, -second))
        for first, second in product(SIGNS, repeat=2)
    ) / (4 * SPACINGS[mu] * SPACINGS[nu])
    improvement = double_difference(square, site, mu, nu)
    if mu == nu:
        improvement -= ETA[mu] * sum(
            ETA[axis] * double_difference(square, site, axis, axis) for axis in AXES
        )
    return -bilocal + improvement / 4


def build_source(amplitudes):
    def field(site):
        return amplitudes.get(site, ZERO)

    source = {}
    for mu, nu in COMPONENTS:
        candidates = {
            shift(shift(site, mu, first), nu, second)
            for site in amplitudes for first, second in product(SIGNS, repeat=2)
        }
        if mu == nu:
            candidates.update(shift(site, axis, sign * 2) for site in amplitudes
                              for axis, sign in product(AXES, SIGNS))
        for site in candidates:
            value = source_at(field, site, mu, nu)
            if value:
                source.setdefault((site[0], mu, nu), {})[site[1:]] = value
    return source


def component(tensor, time, mu, nu):
    return tensor.get((time, min(mu, nu), max(mu, nu)), {})


def divergence(tensor, time, nu):
    temporal = combine(
        (component(tensor, time + 1, 0, nu), -1),
        (component(tensor, time - 1, 0, nu), 1),
    )
    return combine((temporal, 1), *((space_difference(component(tensor, time, axis, nu), axis), 1)
                                    for axis in SPACE))


def spatial_initializer(source, i, j):
    # This is L S applied to the input momentum row at t = 1/2.
    trace = combine(*((space_difference(component(source, 1, 0, axis), axis), 1)
                      for axis in SPACE))
    return combine(
        (space_difference(component(source, 1, 0, j), i), -1),
        (space_difference(component(source, 1, 0, i), j), -1),
        (trace, int(i == j)),
    )


def build_metric_image(source):
    # K = L H has finite support even when H has nonzero total energy charge.
    image = {}
    for mu, nu in COMPONENTS:
        if mu == 0 < nu:
            first, second = -1, 1
            image[first, mu, nu] = image[second, mu, nu] = {}
        else:
            first, second = 0, 2
            image[first, mu, nu] = component(source, 0, 0, 0) if mu == 0 else {}
            image[second, mu, nu] = (
                component(source, 0, 0, 0) if mu == 0 else spatial_initializer(source, mu, nu)
            )
        for centers, direction in ((range(first, -3, -2), -2), (range(second, 7, 2), 2)):
            for time in centers:
                current = image[time, mu, nu]
                other = image[time - direction, mu, nu]
                forcing = positive_laplacian(component(source, time, mu, nu))
                image[time + direction, mu, nu] = combine(
                    (current, 2), (other, -1), (positive_laplacian(current), -1), (forcing, 1)
                )
    return image


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    source = build_source(evolve_scalar(-4, 5))
    for (time, mu, nu), field in source.items():
        location = [0, 0, 0, 0]
        location[mu] ^= 1
        location[nu] ^= 1
        assert all(tuple(coordinate % 2 for coordinate in (time, *point)) == tuple(location)
                   for point in field)

    for time in range(-4, 9, 2):
        assert sum(component(source, time, 0, 0).values()) == Fraction(1, 2)
    assert component(source, 0, 0, 0)[ORIGIN] == Fraction(1, 8)
    assert component(source, 2, 0, 0)[ORIGIN] == Fraction(1, 2)

    image = build_metric_image(source)
    for nu in AXES:
        for time in range(-3 if nu == 0 else -2, 7, 2):
            assert not divergence(source, time, nu)
            assert not divergence(image, time, nu)
    equations = 0
    for mu, nu in COMPONENTS:
        is_mixed_time = mu == 0 < nu
        for time in range(-1 if is_mixed_time else -2, 7, 2):
            current = component(image, time, mu, nu)
            second_time = combine(
                (component(image, time + 2, mu, nu), 1),
                (current, -2),
                (component(image, time - 2, mu, nu), 1),
            )
            wave = combine((second_time, 1), (positive_laplacian(current), 1))
            assert wave == positive_laplacian(component(source, time, mu, nu))
            equations += 1
    assert equations == 47
    assert component(source, 1, 0, 1)
    assert component(image, 2, 1, 1)
    print("The staggered scalar stress has zero exact divergence and total energy 1/2.")
    print("Verified 47 full wave-component equations and both time grids of the gauge divergence.")


if __name__ == "__main__":
    main()
