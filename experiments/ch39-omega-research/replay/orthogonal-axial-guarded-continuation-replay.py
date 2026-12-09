from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    history = run_path(str(Path(__file__).with_name(
        "orthogonal-native-history-record-replay.py"
    )))
action = history["action"]
catalogue = history["catalogue"]
dot = history["dot"]
pulse_coefficients = history["pulse_coefficients"]
scale = history["scale"]
basis = history["native"]["basis"]

ENDPOINT_MENU = {1, 2, 59, 56, 8, 11}
INTERIOR_MENU = {62, 61, 59, 56}
LOWER_BOUND_PAIRS = (
    ((0, 0, -2, 0), (0, 0, 0, 2)),
    ((0, 0, -2, 0), (0, 0, 0, -2)),
    ((-1, 1, -1, -1), (-1, 1, 1, 1)),
    ((-1, -1, -1, -1), (-1, -1, 1, 1)),
    ((-1, -1, -1, 1), (-1, -1, 1, -1)),
    ((-1, 1, -1, 1), (-1, 1, 1, -1)),
)


def axial_difference(left, right):
    return tuple(a - b for a, b in zip(left[:2], right[:2]))


def continuation_data(first, second):
    guarded = {}
    for index, (left, right) in enumerate(catalogue):
        first_endpoint, second_endpoint = (action(left, right, x) for x in (first, second))
        if dot(first, first_endpoint) != Fraction(1, 2):
            continue
        if dot(second, second_endpoint) != Fraction(1, 2):
            continue
        _, first_tangent, first_quadratic = pulse_coefficients(first, left, right)
        _, second_tangent, second_quadratic = pulse_coefficients(second, left, right)
        tangent = axial_difference(first_tangent, second_tangent)
        quadratic = axial_difference(first_quadratic, second_quadratic)
        squared_chord = (dot(tangent, tangent), 2 * dot(tangent, quadratic),
                         dot(quadratic, quadratic))
        guarded[index] = squared_chord
    return guarded


def at(polynomial, argument):
    constant, linear, quadratic = polynomial
    return constant + argument * (linear + argument * quadratic)


def verify_lower_bounds():
    endpoint_masks = []
    interior_masks = []
    for scaled_first, scaled_second in LOWER_BOUND_PAIRS:
        first, second = (scale(Fraction(1, 2), point)
                         for point in (scaled_first, scaled_second))
        data = continuation_data(first, second)
        endpoint_masks.append({gate for gate, poly in data.items() if at(poly, 1)})
        interior_masks.append({gate for gate, poly in data.items() if any(poly)})
    for masks, expected in ((endpoint_masks, 6), (interior_masks[:4], 4)):
        assert len(masks) == expected and all(masks)
        assert all(first.isdisjoint(second) for first, second in combinations(masks, 2))


def verify_four_gate_margin(guard_tables):
    masks = {
        gate: sum(1 << index for index, table in enumerate(guard_tables)
                  if any(table.get(gate, ())))
        for gate in range(len(catalogue))
    }
    full_mask = (1 << len(guard_tables)) - 1
    menus = 0
    for menu in combinations([gate for gate, mask in masks.items() if mask], 4):
        covered = 0
        for gate in menu:
            covered |= masks[gate]
        if covered != full_mask:
            continue
        menus += 1
        # On at least one pair every common gate is zero or the same limiting polynomial.
        assert any(all(table[gate] in ((0, 0, 0), (8, -16, 8))
                       for gate in menu if gate in table)
                   for table in guard_tables)
    assert menus == 4096


def main():
    axial_units = {scale(sign, axis) for sign, axis in product((-1, 1), basis)}
    half_units = {tuple(Fraction(sign, 2) for sign in row)
                  for row in product((-1, 1), repeat=4)}
    pairs = [(first, second) for first, second in combinations(sorted(axial_units | half_units), 2)
             if first[:2] == second[:2]]
    assert len(pairs) == 30
    types = Counter()
    best_at_optimum = []
    endpoint_gains = Counter()
    guard_tables = []
    for first, second in pairs:
        data = continuation_data(first, second)
        guard_tables.append(data)
        assert any(at(poly, 1) for gate, poly in data.items() if gate in ENDPOINT_MENU)
        interior = {poly for gate, poly in data.items() if gate in INTERIOR_MENU}
        types[tuple(sorted(interior))] += 1
        best_at_optimum.append(max(at(poly, Fraction(1, 3)) for poly in interior))
        full_distance = sum((x - y)**2 for x, y in zip(first, second))
        best_endpoint = max(at(poly, 1) for poly in data.values()) / 16
        endpoint_gains[best_endpoint / full_distance] += 1
    assert types == Counter({
        ((4, 0, 4), (8, 0, 0)): 8,
        ((0, 0, 8), (8, 0, 0)): 4,
        ((0, 0, 0), (8, -16, 8)): 4,
        ((0, 0, 0), (8, 16, 8)): 4,
        ((0, 0, 8), (4, 0, 4)): 4,
        ((0, 0, 0), (16, 0, 16)): 4,
        ((0, 0, 32), (16, 0, 16)): 2,
    })
    assert min(best_at_optimum) / 16 == Fraction(2, 9)
    assert endpoint_gains == Counter({Fraction(1, 2): 18, Fraction(1): 12})
    verify_lower_bounds()
    verify_four_gate_margin(guard_tables)
    print("PASS: 30 axial collisions separated, six endpoint and four interior gates are minimal.")
    print("PASS: sharp chord across 4,096 four-gate menus and optimal single-pair endpoint gains.")


if __name__ == "__main__":
    main()
