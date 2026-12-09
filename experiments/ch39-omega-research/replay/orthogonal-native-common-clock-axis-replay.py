"""Exact checks for the four-axis common scalar clock construction."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


full_clock = run_path(str(Path(__file__).with_name("orthogonal-native-full-clock-replay.py")))
history = full_clock["source"]["native"]["history"]
dot, add, scale = (history[name] for name in ("dot", "add", "scale"))
one, axis_i, _, _ = history["native"]["basis"]
bridge = add(one, axis_i)
axes = (one, axis_i, bridge, history["multiply"](axis_i, bridge))
cube = tuple(product((-1, 1), repeat=3))


def advance(address, vector):
    return history["action"](*full_clock["catalogue"][address], vector)


def check_signed_permutation_transitivity():
    image_pairs = set()
    for order in permutations(range(3)):
        inversions = sum(a > b for a, b in combinations(order, 2))
        determinant_sign = (-1) ** inversions
        for signs in cube:
            if signs[0] * signs[1] * signs[2] != determinant_sign:
                continue
            second = tuple(signs[k] * (-1 if index == 2 else 1)
                           for k, index in enumerate(order))
            image_pairs.add((signs, second))
    assert image_pairs == {(left, right) for left, right in product(cube, repeat=2)
                           if dot(left, right) == 1}
    assert len(image_pairs) == 24


def check_exceptional_row_pairs():
    # Zero-level rows with four matches have coordinates of the form
    # (±1, ±1, 0) times sqrt(3/2). Their mutual dot is never ±1.
    edge_directions = {(x, y, z) for x, y, z in product((-1, 0, 1), repeat=3)
                       if x*x + y*y + z*z == 2}
    assert {abs(Q(3, 2) * dot(x, y)) for x, y in
            combinations(edge_directions, 2)} == {0, Q(3, 2), 3}

    # Represent g and 1/g in Q(sqrt(5)) using g=(1+sqrt(5))/2.
    golden = (Q(1, 2), Q(1, 2))
    inverse = (Q(-1, 2), Q(1, 2))
    rows = [tuple(scale(sign, value) for sign, value in zip(signs, values))
            for signs in product((-1, 1), repeat=2)
            for values in ((golden, inverse), (inverse, golden))]
    for left, right in combinations(rows, 2):
        constant = sum(a*c + 5*b*d for (a, b), (c, d) in zip(left, right))
        radical = sum(a*d + b*c for (a, b), (c, d) in zip(left, right))
        assert radical != 0 or abs(constant) != 1


def check_clock_construction():
    menus = []
    for axis in axes:
        squared = dot(axis, axis)
        levels = [4 * dot(axis, advance(address, axis)) / squared - 1
                  for address in range(64)]
        assert sum(levels) == 0 and sum(level**2 for level in levels) == 64 * 3
        assert Counter(levels) == {-3: 8, -1: 24, 1: 24, 3: 8}
        menus.append({address for address, level in enumerate(levels) if level == 1})
    odd_addresses = {address for address in range(64) if bin(address).count("1") % 2}
    assert menus[0] | menus[1] == odd_addresses
    assert menus[2] | menus[3] == set(range(64)) - odd_addresses
    assert all(len(menu) == 24 for menu in menus)
    assert 2**16 * 3**12 > 5**15

    for address in range(64):
        axis = next(axis for axis, menu in zip(axes, menus) if address in menu)
        squared = dot(axis, axis)
        inverse = address ^ 63
        fixed = scale(Q(1, 3), add(axis, add(advance(address, axis), advance(inverse, axis))))
        rotating = add(axis, scale(-1, fixed))
        assert 3 * dot(fixed, fixed) == 2 * squared
        assert 3 * dot(rotating, rotating) == squared
        center = scale(Q(6, squared), full_clock["cross4"](
            (fixed, rotating, advance(address, rotating))
        ))
        radial = add(advance(address, rotating), scale(-1, advance(inverse, rotating)))
        assert dot(center, center) == 2 * squared and dot(radial, radial) == squared
        assert dot(center, radial) == dot(axis, center) == dot(axis, radial) == 0
        assert advance(address, center) == center
        assert add(radial, add(advance(address, radial), advance(inverse, radial))) == (0, 0, 0, 0)
        start = add(center, radial)
        assert 2 * dot(start, advance(address, start)) == dot(start, start) == 3 * squared

        # Dividing the raw normal by sqrt(3N), the axis by sqrt(N),
        # and the sine numerator by sqrt(3) gives the h sine value.
        sine = add(advance(address, radial), scale(-1, advance(inverse, radial)))
        assert dot(axis, sine) == -squared
    print("PASS. Four fixed axes cover all 64 exact-half circles with the same signed latitude.")
    print("PASS. Each axis covers 24 addresses, with identical level variance and exact regular-belt amplitudes.")


if __name__ == "__main__":
    check_signed_permutation_transitivity()
    check_exceptional_row_pairs()
    check_clock_construction()
