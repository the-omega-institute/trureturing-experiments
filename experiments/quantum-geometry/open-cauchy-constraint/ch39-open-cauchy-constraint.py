"""Exact open-lattice check in the compact variable K = L H."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product


ORIGIN = (0, 0, 0)
AXES = range(4)
SPACE = range(1, 4)
ETA = (-1, 1, 1, 1)
HALF = Fraction(1, 2)
TIME_STEP = HALF
WAVE_FACTOR = 4 * TIME_STEP**2
PARITIES = tuple(product(range(2), repeat=3))
COMPONENTS = tuple((mu, nu) for mu in AXES for nu in range(mu, 4))


def linear_combination(*terms):
    result = defaultdict(Fraction)
    for field, coefficient in terms:
        if coefficient:
            for site, value in field.items():
                result[site] += coefficient * value
    return {site: value for site, value in result.items() if value}


def shifted(site, axis, offset):
    target = list(site)
    target[axis - 1] += offset
    return tuple(target)


def spatial_difference(field, axis):
    forward = {shifted(site, axis, -1): value for site, value in field.items()}
    backward = {shifted(site, axis, 1): value for site, value in field.items()}
    return linear_combination((forward, HALF), (backward, -HALF))


def difference(field, n, axis):
    if axis == 0:
        return linear_combination((field(n + 1), HALF / TIME_STEP), (field(n - 1), -HALF / TIME_STEP))
    return spatial_difference(field(n), axis)


def laplacian(field):
    return linear_combination(
        *((spatial_difference(spatial_difference(field, axis), axis), -1) for axis in SPACE)
    )


def box(field, n):
    time_second = difference(lambda step: difference(field, step, 0), n, 0)
    return linear_combination((time_second, -1), (laplacian(field(n)), -1))


def pulse(n):
    coefficient = {1: 1, 2: 2, 3: 4}.get(n)
    return {ORIGIN: Fraction(coefficient)} if coefficient else {}


@cache
def stress(n, mu, nu):
    second = difference(lambda step: difference(pulse, step, nu), n, mu)
    trace_coefficient = -ETA[mu] if mu == nu else 0
    dust = {ORIGIN: Fraction(1)} if mu == nu == 0 else {}
    return linear_combination((second, 1), (box(pulse, n), trace_coefficient), (dust, 1))


def divergence(tensor, n, nu):
    return linear_combination(
        *((difference(lambda step: tensor(step, mu, nu), n, mu), ETA[mu]) for mu in AXES)
    )


def initial_tensor_image(n, i, j):
    source_time, sign = (1, -2 * TIME_STEP) if n == 0 else (2, 2 * TIME_STEP)
    first = spatial_difference(stress(source_time, 0, j), i)
    second = spatial_difference(stress(source_time, 0, i), j)
    trace = linear_combination(
        *((spatial_difference(stress(source_time, 0, axis), axis), 1) for axis in SPACE)
    )
    return linear_combination((first, -sign), (second, -sign), (trace, sign if i == j else 0))


def evolve(first, last):
    images = {}
    for n in range(4):
        for mu, nu in COMPONENTS:
            value = {}
            if mu == nu == 0:
                value = stress(1 if n % 2 else 2, 0, 0)
            elif mu != 0 and n in (0, 3):
                value = initial_tensor_image(n, mu, nu)
            images[n, mu, nu] = value

    for centers, direction in ((range(1, first + 1, -1), -2), (range(2, last - 1), 2)):
        for n in centers:
            for mu, nu in COMPONENTS:
                present = images[n, mu, nu]
                other = images[n - direction, mu, nu]
                images[n + direction, mu, nu] = linear_combination(
                    (present, 2), (laplacian(present), -WAVE_FACTOR),
                    (other, -1), (laplacian(stress(n, mu, nu)), WAVE_FACTOR),
                )
    return images


def parity_sums(field):
    sums = defaultdict(Fraction)
    for site, value in field.items():
        parity = tuple(coordinate % 2 for coordinate in site)
        sums[parity] += value
    return tuple(sums[parity] for parity in PARITIES)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the exact checks.")

    first, last = -5, 8
    images = evolve(first, last)

    def image(n, mu, nu):
        return images[n, min(mu, nu), max(mu, nu)]

    assert [image(n, 0, 0)[ORIGIN] for n in range(4)] == [-2, -HALF, -2, -HALF]
    assert image(0, 1, 1)[ORIGIN] == 1
    assert image(3, 1, 1)[ORIGIN] == Fraction(-3, 2)
    assert image(4, 1, 1)[ORIGIN] == Fraction(-7, 2)
    assert image(5, 1, 1)[ORIGIN] == Fraction(-31, 8)
    assert stress(1, 0, 1)[1, 0, 0] == -1
    assert stress(2, 0, 1)[1, 0, 0] == Fraction(-3, 2)

    for n in range(first + 1, last):
        assert parity_sums(stress(n, 0, 0)) == (1, 0, 0, 0, 0, 0, 0, 0)
        for nu in AXES:
            assert not divergence(stress, n, nu)
            assert not divergence(image, n, nu)

    for n in range(first + 2, last - 1):
        for mu, nu in COMPONENTS:
            wave = box(lambda step: image(step, mu, nu), n)
            expected = laplacian(stress(n, mu, nu))
            assert linear_combination((wave, -1)) == expected

    print("Verified 96 exact source and gauge divergence equations.")
    print("Verified all 100 component equations of L E(H) = L T.")
    print("The time-dependent source has parity charges (1, 0, 0, 0, 0, 0, 0, 0).")
    print("The mixed source component T01(1,e_1) = -1 and T01(2,e_1) = -3/2.")


if __name__ == "__main__":
    main()
