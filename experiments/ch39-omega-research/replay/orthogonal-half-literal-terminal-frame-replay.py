"""Verify signed-normal reachability together with the moving tangent rotation."""

from collections import deque
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from random import Random
from runpy import run_path


with redirect_stdout(StringIO()):
    arithmetic = run_path(str(Path(__file__).with_name(
        "orthogonal-half-literal-denominator-replay.py"
    )))
base = arithmetic["base"]
one, i, j, k = base["basis"]
roots, mul, star = (base[key] for key in ("roots", "multiply", "conjugate"))
vertices, regular = (sorted(base[key]) for key in ("vertices", "regular"))
action, dot = base["action"], base["dot"]
matmul, tangent_numerator, eye3 = (
    arithmetic[key] for key in ("matmul", "tangent_numerator", "eye3")
)


def projective(q):
    return q if next(entry for entry in q if entry) > 0 else tuple(-entry for entry in q)


projective_classes = sorted({projective(q) for q in vertices})
q8 = [tuple(sign * entry for entry in unit)
      for sign in (-1, 1) for unit in (one, i, j, k)]
cyclic_class = {
    mul(rep, unit): index
    for index, rep in enumerate((one, roots[0], star(roots[0])))
    for unit in q8
}
assert len(cyclic_class) == 24

tangent_steps = [tangent_numerator(tuple(int(-2 * entry) for entry in d[1:])) for d in roots]


def native_frame(b):
    return tuple(zip(*(tuple(int(entry) for entry in action(b, b, axis)[1:])
                       for axis in (i, j, k))))


native_rotors = {native_frame(b): b for b in projective_classes}
positions = {(x, index): mul(x, d) for x in vertices for index, d in enumerate(roots)}
rotors = {(b, index): projective(mul(star(d), b))
          for b in projective_classes for index, d in enumerate(roots)}


def square_paths(source, belt):
    ready = set(belt)
    paths = {(source, one): ()}
    pending = deque(paths)
    while pending:
        normal, rotor = pending.popleft()
        for index in range(8):
            middle = positions[normal, index]
            end = positions[middle, index]
            successor = (end, rotors[rotor, index])
            if middle in ready and end in ready and successor not in paths:
                paths[successor] = (*paths[normal, rotor], index)
                pending.append(successor)
    expected = {(y, b) for y in belt for b in projective_classes
                if cyclic_class[y] == (cyclic_class[source] + cyclic_class[b]) % 3}
    assert paths.keys() == expected
    return paths


full = {x: square_paths(x, vertices) for x in vertices}
belt = {x: square_paths(x, regular) for x in regular}
assert all(len(paths) == 96 for paths in full.values())
assert all(len(paths) == 88 for paths in belt.values())
assert max(len(word) for paths in full.values() for word in paths.values()) == 4
assert max(len(word) for paths in belt.values() for word in paths.values()) == 5
assert belt[one][tuple(-entry for entry in one), one] == (0, 2, 0, 2)
print("PASS: all 1936 compatible regular and 2304 full square-block states are reachable.")


def construct(source, target, numerator, exponent):
    suffix = []
    for _ in range(exponent):
        line = next(column for column in zip(*numerator) if any(v % 3 for v in column))
        axis = tuple((v * line[0]) % 3 for v in line)
        for index, gate in enumerate(tangent_steps):
            d = roots[index]
            direction = tuple(int(2 * entry) for entry in d[1:])
            line_matches = all((direction[j] * direction[0]) % 3 == axis[j] for j in range(3))
            predecessor = mul(target, star(d))
            if line_matches and predecessor in belt:
                pulled_back = matmul(tuple(zip(*gate)), numerator)
                assert all(value % 9 == 0 for row in pulled_back for value in row)
                numerator = tuple(tuple(value // 9 for value in row) for row in pulled_back)
                target = predecessor
                suffix.append(index)
                break
        else:
            raise AssertionError("No regular predecessor for the required final half pulse")
    blocks = belt[source][target, native_rotors[numerator]]
    return (*(index for block in blocks for index in (block, block)), *reversed(suffix))


rng = Random(1729)
cases = 0
for length in range(16):
    for _ in range(32):
        source = rng.choice(regular)
        frame = rng.choice(projective_classes)
        numerator = native_frame(frame)
        terminal_class = (cyclic_class[source] + cyclic_class[frame]) % 3
        exponent = length
        for _ in range(length):
            index = rng.randrange(8)
            numerator = matmul(tangent_steps[index], numerator)
            terminal_class = (terminal_class + cyclic_class[roots[index]]) % 3
        while exponent and all(value % 3 == 0 for row in numerator for value in row):
            numerator = tuple(tuple(value // 3 for value in row) for row in numerator)
            exponent -= 1
        target = rng.choice([x for x in regular if cyclic_class[x] == terminal_class])
        word = construct(source, target, numerator, exponent)
        assert len(word) <= exponent + 10
        normal, tangent = source, eye3
        for index in word:
            successor = positions[normal, index]
            assert successor in belt and dot(normal, successor) == base["half"]
            normal, tangent = successor, matmul(tangent_steps[index], tangent)
        assert normal == target
        assert arithmetic["scale"](tangent, 3 ** exponent) == arithmetic["scale"](
            numerator, 3 ** len(word)
        )
        cases += 1
print(f"PASS: all {cases} exact joint targets realize m+10 or fewer regular pulses.")


def double_block_trace(word):
    trace = [one]
    frame = one
    for index in word:
        for _ in range(2):
            successor = positions[trace[-1], index]
            assert successor in belt and dot(trace[-1], successor) == base["half"]
            trace.append(successor)
        frame = rotors[frame, index]
    return trace, frame


positive, positive_frame = double_block_trace((0, 2, 3, 1))
negative, negative_frame = double_block_trace((0, 2, 0, 2))
assert positive[-1] == one and negative[-1] == tuple(-entry for entry in one)
assert positive_frame == negative_frame == one
assert positive[:5] == negative[:5]
for index in range(8):
    projection = (*positive[index][:2], *positive[index + 1][:2])
    other = (*negative[index][:2], *negative[index + 1][:2])
    assert projection == other or projection == tuple(-entry for entry in other)
print("PASS: eight-arc paths match axial profiles and moving frames with opposite ambient signs.")
