"""Exact compact Ward completion for a signed lattice density."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb

AXES = range(1, 4)


def add(*polys):
    result = Counter()
    for poly in polys:
        result.update(poly)
    return {key: val for key, val in result.items() if val}


def scale(poly, weight):
    return {key: weight * val for key, val in poly.items() if weight * val}


def delta(poly, axis):
    def shifted(key):
        return tuple(x + (axis == i) for i, x in enumerate(key))
    return add({shifted(key): val for key, val in poly.items()}, scale(poly, -1))


def moments(poly):
    result = {}
    for (time, *position), value in poly.items():
        row = result.setdefault(time, [Q(0)] * 4)
        for i, coordinate in enumerate((1, *position)):
            row[i] += coordinate * value
    return {time: tuple(row) for time, row in result.items() if any(row)}


def spatial_potentials(density):
    if moments(density):
        raise ValueError("nonzero spatial mass or dipole at some time")
    if not density:
        return {(i, j): {} for i in AXES for j in AXES}
    origin = tuple(min(key[axis] for key in density) for axis in AXES)
    centered = Counter()
    for (time, *site), value in density.items():
        position = tuple(x - offset for x, offset in zip(site, origin))
        for powers in product(*(range(n + 1) for n in position)):
            term = value
            for n, power in zip(position, powers):
                term *= comb(n, power)
            centered[(time, *powers)] += term
    ordered = {(i, j): Counter() for i in AXES for j in AXES}
    for (time, *powers), value in centered.items():
        if not value:
            continue
        moves = [i for i, count in zip(AXES, powers) for _ in range(count)]
        assert len(moves) >= 2
        i, j = moves[:2]
        powers[i - 1] -= 1
        powers[j - 1] -= 1
        for position in product(*(range(n + 1) for n in powers)):
            term = value
            for n, k in zip(powers, position):
                term *= comb(n, k) * (-1)**(n - k)
            site = tuple(x + offset for x, offset in zip(position, origin))
            ordered[i, j][(time, *site)] += term
    return {(i, j): scale(add(ordered[i, j], ordered[j, i]), Q(1, 2))
            for i in AXES for j in AXES}


def completed_source(density):
    potential = spatial_potentials(density)
    assert density == add(*(delta(delta(potential[i, j], i), j)
                            for i in AXES for j in AXES))
    current = {j: scale(delta(add(*(delta(potential[i, j], i) for i in AXES)), 0), -1)
               for j in AXES}
    stress = {(i, j): delta(delta(potential[i, j], 0), 0) for i in AXES for j in AXES}
    return current, stress


def check_ward(density, current, stress):
    assert not add(delta(density, 0), *(delta(current[i], i) for i in AXES))
    for j in AXES:
        assert not add(delta(current[j], 0), *(delta(stress[i, j], i) for i in AXES))
        assert all(stress[i, j] == stress[j, i] for i in AXES)


def evaluate(poly, symbols):
    return sum(val * product_power(key, symbols) for key, val in poly.items())


def product_power(powers, symbols):
    result = 1
    for exponent, symbol in zip(powers, symbols):
        result *= symbol**exponent
    return result


def main():
    drive = {(0, 0, 0, 0): Q(36, 169), (1, 0, 0, 0): Q(-36, 169)}
    pulse = delta(delta(drive, 1), 1)
    # The second term is at a different time and changes the spatial profile.
    density = add(pulse, delta(delta({(2, 1, 0, 1): Q(3, 7)}, 1), 2))
    assert not moments(density)
    current, stress = completed_source(density)
    check_ward(density, current, stress)
    for poly in (*current.values(), *stress.values()):
        assert all(0 <= t <= 4 and 0 <= x <= 2 and 0 <= y <= 1 and 0 <= z <= 1
                   for t, x, y, z in poly)
    shifted_density = delta(delta({(5, 2, 3, 4): Q(1)}, 2), 2)
    shifted_current, shifted_stress = completed_source(shifted_density)
    check_ward(shifted_density, shifted_current, shifted_stress)
    for poly in (*shifted_current.values(), *shifted_stress.values()):
        assert all(5 <= t <= 7 and x == 2 and 3 <= y <= 5 and z == 4
                   for t, x, y, z in poly)

    for bad in (drive, delta(drive, 1)):
        assert moments(bad)
        try:
            completed_source(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("uncompensated density accepted")

    current, stress = completed_source(pulse)
    extra = {key: {} for key in stress}
    extra[1, 1] = delta(delta(drive, 2), 2)
    extra[2, 2] = delta(delta(drive, 1), 1)
    extra[1, 2] = extra[2, 1] = scale(delta(delta(drive, 1), 2), -1)
    alternate = {key: add(stress[key], extra[key]) for key in stress}
    check_ward(pulse, current, stress)
    check_ward(pulse, current, alternate)
    # This is a polynomial symbol evaluation, independent of any choice of propagator.
    symbols = (-1, -1, 1, 1)
    def plus_projection(source):
        return evaluate(add(source[2, 2], scale(source[3, 3], -1)), symbols) / 2

    assert plus_projection(stress) == 0
    assert plus_projection(alternate) == Q(144, 169)
    print("exact compact Ward identities pass on a time-dependent signed density")
    print("translated source retains its spatial bounding box")
    print("uncompensated monopole and pure dipole fail the moment test")
    print("same density and current, plus stress symbol 0 versus 144/169")


if __name__ == "__main__":
    main()
