"""Construct fully guarded triangle and identity lifts on identical normal paths."""

from collections import deque
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    quaternion = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))
one, *axes = quaternion["BASIS"]
roots = quaternion["ROOTS"]
action, conjugate, dot, gate, multiply = (
    quaternion[name] for name in ("action", "conjugate", "dot", "gate", "multiply")
)
half = Fraction(1, 2)
negative_one = tuple(-entry for entry in one)
vertices = {tuple(sign * entry for entry in unit)
            for sign, unit in product((1, -1), [one, *axes, *roots])}
vertices -= {axes[0], tuple(-entry for entry in axes[0])}
edges = {(x, y) for x, y in product(vertices, repeat=2) if dot(x, y) == half}
gates = [gate(address) for address in range(64)]
inverse = [gates.index((conjugate(a), conjugate(b))) for a, b in gates]
steps = {(x, address): action(a, b, x)
         for x in vertices for address, (a, b) in enumerate(gates)}
calibrated_end = {"+": roots[0], "-": conjugate(roots[0])}


def conjugating_words(destination):
    initial = (one, destination)
    words = {initial: ()}
    pending = deque([initial])
    while pending:
        x, y = pending.popleft()
        for address in range(64):
            end = (steps[x, address], steps[y, address])
            if end not in words and (x, end[0]) in edges and (y, end[1]) in edges:
                words[end] = (*words[x, y], address)
                pending.append(end)
    return words


def canonical_step(x, y, value):
    assert (x, y) in edges
    increment = multiply(conjugate(x), y)
    numerator = tuple(a + b for a, b in zip(one, increment))
    left = action(x, x, numerator)
    return tuple(entry / 3 for entry in multiply(multiply(left, value), numerator))


def calibrated_word(edge, conjugators):
    direction, word = conjugators[edge]
    return (*(inverse[address] for address in reversed(word)), direction, *word)


def advance(letter, value):
    if letter in calibrated_end:
        return canonical_step(one, calibrated_end[letter], value)
    return action(*gates[letter], value)


def identity_word(trajectory):
    lifts = {(one, one): ()}
    for x, y in zip(trajectory, trajectory[1:]):
        allowed = [address for address in range(64) if steps[x, address] == y]
        lifts = {(multiply(gates[address][0], a), multiply(gates[address][1], b)):
                 (*word, address)
                 for (a, b), word in lifts.items() for address in allowed}
    return lifts.get((one, one), lifts.get((negative_one, negative_one)))


orbits = {direction: conjugating_words(end) for direction, end in calibrated_end.items()}
conjugators = {edge: (direction, word)
               for direction, orbit in orbits.items() for edge, word in orbit.items()}
assert len(edges) == len(conjugators) == 160
assert {len(orbit) for orbit in orbits.values()} == {80}
assert max(len(word) for _, word in conjugators.values()) == 3
print("PASS: the two guarded conjugating-word orbits cover all 160 regular directed edges.")


def native_midpoint(address, point):
    a, b = gates[address]
    left = tuple(x + y for x, y in zip(one, a))
    right = tuple(x + y for x, y in zip(one, b))
    return tuple(value / 3 for value in action(left, right, point))


midpoint_pairs = 0
for source, destination in edges:
    midpoints = [native_midpoint(address, source) for address in range(64)
                 if steps[source, address] == destination]
    assert len(midpoints) == 3
    for i, first in enumerate(midpoints):
        for second in midpoints[:i]:
            assert sum((a - b) ** 2 for a, b in zip(first, second)) == Fraction(2, 9)
            midpoint_pairs += 1
assert midpoint_pairs == 480
print("PASS: all 480 same-edge native midpoint pairs have squared separation 2/9.")

best = {}
for x_index, x in enumerate(roots):
    for y_index, y in enumerate(roots):
        if (x, y) not in edges:
            continue
        triangle = ((one, x), (x, y), (y, one))
        word = tuple(letter for edge in triangle for letter in calibrated_word(edge, conjugators))
        assert sum(letter in calibrated_end for letter in word) == 3
        trajectory = [one]
        for letter in word:
            if letter in calibrated_end:
                assert trajectory[-1] == one
            end = advance(letter, trajectory[-1])
            assert (trajectory[-1], end) in edges
            trajectory.append(end)
        assert trajectory[-1] == one
        idle = identity_word(trajectory)
        assert idle is not None
        assert all(steps[x, letter] == y
                   for x, letter, y in zip(trajectory, idle, trajectory[1:]))
        columns = []
        for value in (one, *axes):
            direct = played = inert = value
            for edge in triangle:
                direct = canonical_step(*edge, direct)
            for letter, idle_letter in zip(word, idle):
                played = advance(letter, played)
                inert = advance(idle_letter, inert)
            assert played == direct and inert == value
            columns.append(played)
        rotation = tuple(zip(*columns))
        assert sum(rotation[i][i] for i in range(1, 4)) == 1 + 2 * Fraction(23, 27)
        assert max(entry.denominator for column in columns for entry in column) == 27
        skew = (rotation[3][2] - rotation[2][3],
                rotation[1][3] - rotation[3][1],
                rotation[2][1] - rotation[1][2])
        axis = tuple((entry > 0) - (entry < 0) for entry in skew)
        representative = tuple(entry * next(sign for sign in axis if sign) for entry in axis)
        record = (len(word), x_index, y_index, axis, word, idle)
        if representative not in best or record[:3] < best[representative][:3]:
            best[representative] = record

assert len(best) == 6
print("PASS: 24 guarded triangles agree with their canonical maps and have a matched identity lift.")
for face, record in sorted(best.items()):
    print(face, record)

with redirect_stdout(StringIO()):
    preparation = run_path(str(Path(__file__).with_name(
        "orthogonal-shortest-guarded-tangent-preparation-replay.py"
    )))

costs = []
for sequence, weight in preparation["menu"]:
    original = [one]
    for letter in sequence:
        original.append(multiply(original[-1], roots[letter]))
    assert original[-1] == one
    for permutation, signs in preparation["relabelings"]:
        trajectory = [
            (x[0], *(signs[i] * x[1 + permutation[i]] for i in range(3)))
            for x in original
        ]
        path = tuple(zip(trajectory, trajectory[1:]))
        word = tuple(letter for edge in path for letter in calibrated_word(edge, conjugators))
        point = one
        for letter in word:
            if letter in calibrated_end:
                assert point == one
            successor = advance(letter, point)
            assert (point, successor) in edges
            point = successor
        assert point == one
        for axis in axes:
            nominal = implemented = axis
            for edge in path:
                nominal = canonical_step(*edge, nominal)
            for letter in word:
                implemented = advance(letter, implemented)
            assert nominal == implemented
        costs.append((len(word), weight / len(preparation["relabelings"])))

assert len(costs) == 40 and sum(weight for _, weight in costs) == 1
print("PASS: all 40 preparation draws have exact fully guarded implementations.")
print("Preparation pulse cap and mean:", max(length for length, _ in costs),
      sum(length * weight for length, weight in costs))


def native_coefficients(letter, point):
    left, right = gates[letter]
    a = (0, *(2 * entry for entry in left[1:]))
    b = (0, *(2 * entry for entry in right[1:]))
    ax, xb = multiply(a, point), multiply(point, b)
    return (point, tuple(u - v for u, v in zip(ax, xb)),
            tuple(-entry for entry in multiply(ax, b)))


def nonnegative_on_unit_interval(constant, linear, quadratic):
    if min(constant, constant + linear + quadratic) < 0:
        return False
    if quadratic > 0 and -2 * quadratic < linear < 0:
        return 4 * quadratic * constant >= linear ** 2
    return True


native_steps = 0
for x, y in edges:
    for letter in range(64):
        if steps[x, letter] == y:
            alpha, beta, gamma = [item[1] for item in native_coefficients(letter, x)]
            for sign in (-1, 1):
                assert nonnegative_on_unit_interval(
                    Fraction(2, 3) + sign * alpha, sign * beta, 2 + sign * gamma
                )
            native_steps += 1
assert native_steps == 480
print("PASS: all 480 raw literal curves stay within equatorial axial height 2/3.")


def reflect(point):
    return (point[0], point[1], point[3], point[2])


def reflected_letter(letter):
    if letter in calibrated_end:
        assert reflect(calibrated_end[letter]) == calibrated_end[letter]
        return letter
    a, b = gates[letter]
    return gates.index((reflect(conjugate(b)), reflect(conjugate(a))))


def play(word, value):
    for letter in word:
        value = advance(letter, value)
    return value


seed = best[(1, -1, 0)][4]
reflected_seed = tuple(reflected_letter(letter) for letter in seed)
assert seed == ("+", 26, "+", 37, 37, "+", 26)
assert reflected_seed == ("+", 52, "+", 11, 11, "+", 52)
x, reflected_x = one, one
for letter, partner in zip(seed, reflected_seed):
    if letter in calibrated_end:
        assert x == reflected_x == one and letter == partner
    else:
        assert tuple(map(reflect, native_coefficients(letter, x))) == native_coefficients(
            partner, reflected_x
        )
    x, reflected_x = advance(letter, x), advance(partner, reflected_x)
    assert reflect(x) == reflected_x
assert x == reflected_x == one

u_lift = (5, -1, 1, 0)
v_lift = (5, 1, 0, -1)
assert multiply(v_lift, conjugate(u_lift)) == (24, 9, -6, -6)
for vector in (one, *axes):
    assert play(seed, vector) == tuple(value / Fraction(27) for value in
                                      action(u_lift, u_lift, vector))
    assert play(reflected_seed, vector) == tuple(value / Fraction(27) for value in
                                                action(v_lift, v_lift, vector))

diagonal_words = ((1, 62), (1, 11), (1, 32), (2, 22))
relative_rotors = (*roots, (Fraction(12, 13), Fraction(5, 13), 0, 0), one)
readout_cases = 0
for rotation, coordinate in product(relative_rotors, range(1, 4)):
    expectation = 0
    for mask, word in zip((one, *axes), diagonal_words):
        midpoint = advance(word[0], one)
        assert (one, midpoint) in edges and (midpoint, one) in edges
        assert play(word, one) == one
        dressing = (*word, *seed, *(inverse[letter] for letter in reversed(word)))
        reflected = (*word, *reflected_seed, *(inverse[letter] for letter in reversed(word)))
        assert all(play(word, axis) == action(mask, mask, axis) for axis in axes)
        p = action(mask, mask, (0, 3, -2, -2))
        multiplier = -p[coordinate] / (9 if coordinate == 1 else 4)
        signed_trace = sum(
            dot(play(dressing, axis), action(rotation, rotation, play(reflected, axis)))
            - dot(play(reflected, axis), action(rotation, rotation, play(dressing, axis)))
            for axis in axes
        ) / 6
        expectation += multiplier * signed_trace / 4
    assert expectation == Fraction(32, 243) * 2 * rotation[0] * rotation[coordinate]
    readout_cases += 1
print(f"PASS: reflected raw reference paths match and all {readout_cases} signed gains agree.")
