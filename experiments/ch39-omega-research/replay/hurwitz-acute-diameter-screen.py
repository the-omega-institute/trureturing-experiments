"""Generate exact Hurwitz transitions and run the finite diameter screen."""

from collections import deque
from itertools import product
from pathlib import Path
import importlib.util

directory = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("clock", directory / "zero-pis-four-call-clock-lattice.py")
clock = importlib.util.module_from_spec(spec)
spec.loader.exec_module(clock)
identity = clock.ONE, clock.ONE


def action_group():
    group = [identity]
    known = {identity}
    for action in group:
        for key in clock.KEYS.values():
            joined = clock.compose(action, key)
            if joined not in known:
                known.add(joined)
                group.append(joined)
    assert len(group) == 288
    return group


def transitions():
    group = action_group()
    indices = {g: i for i, g in enumerate(group)}
    for action in group:
        yield [indices[clock.compose(action, clock.KEYS[gate.address])] for gate in clock.GATES]
    diagonal = [v for v in clock.SIGNS if v[0] * v[1] * v[2] == 1]
    gate_indices = {(g.left[1:], g.right[1:]): index for index, g in enumerate(clock.GATES)}
    for left, right in product(diagonal, repeat=2):
        ml, mr = clock.scale(left, -1), clock.scale(right, -1)
        yield [gate_indices[pair] for pair in ((ml, right), (left, mr), (left, right), (ml, mr))]


def orbit_radius(state, *, bounded_overlap=True):
    norm = clock.register.norm(state)
    floor = norm if bounded_overlap else 1
    palette = [g for g in clock.GATES if floor <= clock.dot(state, g.numerator(state)) < 4 * norm]
    distances = {identity: 0}
    agenda = deque([identity])
    while agenda:
        action = agenda.popleft()
        for gate in palette:
            child = clock.compose(action, clock.KEYS[gate.address])
            if child not in distances:
                distances[child] = distances[action] + 1
                agenda.append(child)
    orbit = {}
    for (left, right), distance in distances.items():
        image = clock.multiply(clock.multiply(left, state), clock.conjugate(right))
        orbit[image] = min(orbit.get(image, 288), distance)
    return len(distances), orbit


def three_step_ball(indices, bits, table, full):
    ball = 1
    for first in indices:
        ball |= bits[0][first]
        row = bits[table[0][first]]
        for second in indices:
            ball |= row[second]
    reached = ball
    while ball and reached != full:
        low = ball & -ball
        ball ^= low
        row = bits[low.bit_length()-1]
        for gate in indices:
            reached |= row[gate]
    return reached


def minimal_hit_sets(requirements):
    candidates = {frozenset()}
    for positions in requirements:
        extended = {chosen if chosen.intersection(positions) else chosen | {position}
                    for chosen in candidates for position in positions}
        candidates = {chosen for chosen in extended if not any(other < chosen for other in extended)}
    return candidates


def verify_strictly_acute():
    data = list(transitions())
    table, options = data[:288], data[288:]
    bits = [[1 << action for action in row] for row in table]
    full = (1 << 288) - 1
    lines = [tuple(range(4*i, 4*i+4)) for i in range(4)]
    lines += [tuple(i+4*j for j in range(4)) for i in range(4)]
    failures = [0, 0]
    for mask in range(1 << 16):
        signs = [(mask >> position) & 1 for position in range(16)]
        totals = [sum(signs[position] for position in line) for line in lines]
        if any(total in (0, 4) for total in totals):
            continue
        first = [gate for position, row in enumerate(options)
                 for gate in row[2*signs[position]:2*signs[position]+2]]
        if three_step_ball(first, bits, table, full) == full:
            continue
        extra = [row[2*(1-sign):2*(1-sign)+2] for row, sign in zip(options, signs)]
        requirements = [tuple(position for position in line if signs[position] == (total == 3))
                        for line, total in zip(lines, totals) if total in (1, 3)]
        if requirements:
            selections = minimal_hit_sets(requirements)
            failures[0] += 1
        else:
            selections = [{position} for position in range(16)]
            failures[1] += 1
        for selected in selections:
            additional = [gate for position in selected for gate in extra[position]]
            assert three_step_ball(first + additional, bits, table, full) == full
    assert failures == [120, 90]
    print(f"All {sum(failures)} unaligned exceptions close with the forced acute pairs.")

    group = action_group()
    indices = {action: index for index, action in enumerate(group)}
    unit = clock.register.fixed((1, 1, 1), (1, 1, 1))
    u = clock.KEYS[unit.address]
    stabilizer = (identity, u, clock.compose(u, u))
    vertices = [v for v in clock.SIGNS if v[0] * v[1] * v[2] == 1]
    aligned = (1, 1, 1)
    first = next(v for v in vertices if v != aligned)
    cycle = (first, (first[2], first[0], first[1]), (first[1], first[2], first[0]))
    for pattern in product((False, True), repeat=3):
        palette = []
        for i, left in enumerate(vertices):
            for j, right in enumerate(vertices):
                if left == right == aligned:
                    continue
                sign = left != aligned and right != aligned and pattern[(cycle.index(left)-cycle.index(right)) % 3]
                palette.extend(options[4*i+j][2*sign:2*sign+2])
        reached = three_step_ball(palette, bits, table, full)
        saturated = 0
        for index, action in enumerate(group):
            if (reached >> index) & 1:
                for h in stabilizer:
                    saturated |= 1 << indices[clock.compose(action, h)]
        assert saturated == full
    print("All single-alignment cyclic patterns close modulo the order-three stabilizer.")


def verify_ball_sizes():
    data = list(transitions())
    table, assignments = data[:288], data[288:]
    mask_for_gate = [1 << action for action in table[0]]
    mask_for_pair = [[1 << table[action][g] for g in range(64)] for action in table[0]]
    minima = [288, 288]
    patterns = [0, 0]
    for mask in range(1 << 16):
        rows = [(mask >> (4*i)) & 15 for i in range(4)]
        cols = [sum(((rows[i] >> j) & 1) << i for i in range(4)) for j in range(4)]
        if any(row in (0, 15) for row in rows + cols):
            continue
        choices = []
        for i, pair in enumerate(assignments):
            sign = (mask >> i) & 1
            choices.append(pair[2*sign:2*sign+2])
        alignments = [i for i in range(16)
                      if all(((mask >> j) & 1) != ((mask >> i) & 1)
                             for j in range(16)
                             if i != j and (i//4 == j//4 or i%4 == j%4))]
        for omitted in [-1, *alignments]:
            palette = [g for i, pair in enumerate(choices) if i != omitted for g in pair]
            ball = 1
            for first in palette:
                ball |= mask_for_gate[first]
                products = mask_for_pair[first]
                for second in palette:
                    ball |= products[second]
            kind = int(omitted >= 0)
            minima[kind] = min(minima[kind], ball.bit_count())
            patterns[kind] += 1
    assert patterns == [22874, 8480] and minima == [164, 164]
    print(f"Verified pattern counts {patterns} and two-step ball minima {minima}.")


def verify_clock_divergence():
    table = list(transitions())[:288]
    bits = [[1 << action for action in row] for row in table]
    indices = {gate.address: index for index, gate in enumerate(clock.GATES)}
    limit = (5, 0, 3, 2)
    limiting_palette = [i for i, gate in enumerate(clock.GATES)
                        if clock.dot(limit, gate.numerator(limit)) > 0]
    full = (1 << 288) - 1
    reached = three_step_ball(limiting_palette, bits, table, full)
    word = (1, 390, 3)
    action = 0
    for address in word:
        action = table[action][indices[address]]
    assert (reached >> action) & 1 == 0
    # The three numerator polynomials have degree at most two.
    for t in (0, 1, 2):
        state = (5+t, 0, 3, 2)
        actual = [clock.dot(state, clock.GATES_BY_ADDRESS[address].numerator(state))
                  for address in word]
        assert actual == [4*(t*t+10*t+31), 4*(3*t+19), 2*t*(t+6)]
    print("The limiting palette misses the target action in three steps. One edge opens linearly.")


def main():
    verify_ball_sizes()
    for state in ((1, 0, 0, 0), (1, 1, 0, 0)):
        size, orbit = orbit_radius(state)
        assert size == 96 and len(orbit) == 24 and max(orbit.values()) == 3
    size, orbit = orbit_radius((3, 3, 2, 2))
    assert size == 288 and len(orbit) == 144 and orbit[(-3, -2, -2, -3)] == 4
    print("Both signed-permutation representatives have radius 3. Exact radius-4 witness verified.")
    verify_strictly_acute()
    _, orbit = orbit_radius((1, 0, 0, 0), bounded_overlap=False)
    assert orbit[(-1, 0, 0, 0)] == 3
    print("The strictly acute radius is exactly 3, attained at antipodal coordinate spinors.")
    verify_clock_divergence()


if __name__ == "__main__":
    main()
