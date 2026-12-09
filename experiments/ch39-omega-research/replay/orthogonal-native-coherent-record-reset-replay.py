from collections import deque
from contextlib import redirect_stdout
from io import StringIO
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    native = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))


def apply_pulse(state, pulse):
    a, b, direction = pulse
    first, second = state[a], state[b]
    values = list(state)
    values[a], values[b] = ((first ^ second, first) if direction == 1
                            else (second, first ^ second))
    return tuple(values)


def execute(state, word, check_clocks=False):
    for pulse in word:
        if check_clocks:
            a, b, _ = pulse
            assert state[a] or state[b]
        state = apply_pulse(state, pulse)
    return state


def verify_native_actions():
    pair_basis = tuple(product((0, 1), repeat=2))
    quaternion_basis = native["BASIS"]
    for index, direction in ((0, 1), (63, -1)):
        left, right = native["gate"](index)
        assert left == right
        for state, quaternion in zip(pair_basis, quaternion_basis):
            expected = quaternion_basis[pair_basis.index(apply_pulse(state, (0, 1, direction)))]
            assert native["action"](left, right, quaternion) == expected


def main():
    verify_native_actions()
    block = ((0, 1, 1), (0, 2, 1), (0, 1, -1), (1, 2, -1))
    calibration = ((0, 1, 1), (0, 1, -1), (0, 1, 1), (0, 1, -1))
    basis = tuple(product((0, 1), repeat=3))
    target = tuple((c, a ^ c, b ^ c) for c, a, b in basis)
    assert tuple(execute(state, block) for state in basis) == target
    assert execute((0, 1, 0), block, check_clocks=True) == (0, 1, 0)
    assert execute((1, 0, 1), block, check_clocks=True) == (1, 1, 0)
    for arm in (0, 1):
        assert execute((arm, 1, 0), calibration, check_clocks=True) == (arm, 1, 0)

    pulses = tuple((a, b, direction)
                   for a, b in combinations(range(3), 2) for direction in (-1, 1))
    frontier = deque([basis])
    distance = {basis: 0}
    while frontier:
        mapping = frontier.popleft()
        for pulse in pulses:
            successor = tuple(apply_pulse(state, pulse) for state in mapping)
            if successor not in distance:
                distance[successor] = distance[mapping] + 1
                frontier.append(successor)
    assert len(distance) == 168 and distance[target] == 4
    full_word = tuple(((0, a, b)[i], (0, a, b)[j], direction)
                      for a, b in ((1, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11, 12))
                      for i, j, direction in block)
    assert len(full_word) == 24
    for arm in (0, 1):
        for record in product((0, 1), repeat=12):
            assert execute((arm, *record), full_word) == (arm, *(bit ^ arm for bit in record))
    print("PASS: literal coordinate maps, shortest four-pulse block, equal active clock traces, and 8,192 basis states.")


if __name__ == "__main__":
    main()
