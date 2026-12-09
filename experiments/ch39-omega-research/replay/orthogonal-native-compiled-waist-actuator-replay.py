"""Check the deterministic physical words, clock data and checkpoints."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path


static = run_path(str(Path(__file__).with_name("orthogonal-native-static-waist-clock-replay.py")))
dot, rotate, advance = (static[name] for name in ("dot", "rotate", "advance"))
reference = static["d"]
reference_start = static["standard_x"]
normals = (reference_start, advance(0, reference_start), advance(63, reference_start))
latitude = tuple(dot(reference, vector) for vector in normals)
cos_phase = (1, Q(-1, 2), Q(-1, 2))
sin_phase_over_sqrt3 = (0, Q(1, 2), Q(-1, 2))
parameter = Q(1, 256)
sin_delta = 2 * parameter / (1 + parameter**2)
cos_delta = (1 - parameter**2) / (1 + parameter**2)


def registry_steps(address, elementary):
    steps = tuple((1 if address >> bit & 1 else -1) * 2**bit for bit in range(6))
    if elementary:
        return tuple(step // abs(step) for step in steps for _ in range(abs(step)))
    return steps


def arc_word(address, orientation, retraced, elementary):
    register = registry_steps(address, elementary)
    inverse = tuple(-step for step in reversed(register))
    exponent = sum(register)
    assert exponent == 2 * address - 63
    phase, angle_steps = 0, exponent
    history = []
    steps = (1, 1, 1, -1, -1, -1) if retraced else (-1,) * 6
    for sign in steps:
        for step in inverse:
            history.append(("R", phase, angle_steps, step))
            angle_steps += step
        assert angle_steps == 0
        step = sign * orientation
        history.append(("G", phase, 0, step))
        phase = (phase + step) % 3
        for step in register:
            history.append(("R", phase, angle_steps, step))
            angle_steps += step
        assert angle_steps == exponent
    assert phase == 0
    return tuple(history)


def clock_coefficients(history):
    signature = []
    for gate, phase, _, step in history:
        if gate == "R":
            # Shared fixed-reference latitude and angular magnitude
            # give both the reset overlap and the physical speed.
            signature.append((gate, latitude[phase], abs(step)))
        else:
            # Coefficients of cos(alpha) and sqrt(3) sin(alpha) in
            # the fixed-reference dot along the canonical arc.
            signature.append((gate, cos_phase[phase], -step * sin_phase_over_sqrt3[phase]))
    return tuple(signature)


def simplify(history):
    pending = []
    for arc in history:
        gate, phase, angle_steps, step = arc
        if gate == "R":
            inverse = (gate, phase, angle_steps + step, -step)
        else:
            inverse = (gate, (phase + step) % 3, 0, -step)
        if pending and pending[-1] == inverse:
            pending.pop()
        else:
            pending.append(arc)
    return pending


def check_words():
    for elementary in (False, True):
        signatures = set()
        for address, orientation, retraced in product(range(64), (-1, 1), (False, True)):
            arc_list = arc_word(address, orientation, retraced, elementary)
            assert len(arc_list) == (762 if elementary else 78)
            signatures.add(clock_coefficients(arc_list))
            simplified = simplify(arc_list)
            canonical = tuple(step for gate, _, _, step in simplified if gate == "G")
            assert canonical == (() if retraced else (-orientation,) * 6)
            if retraced:
                assert not simplified
        assert len(signatures) == 1
    print("PASS. Both physical alphabets give one complete clock signature and the specified transport cancellation.")


def check_checkpoints():
    assert latitude == (Q(4, 3), 1, 1)
    assert dot(normals[1], normals[2]) - latitude[1] * latitude[2] == 0
    assert (Q(2, 3) * sin_delta)**2 > Q(1, 256)**2
    assert Q(1, 18) > Q(1, 256)**2
    assert cos_delta > 0 and 126 * (2 * parameter) < 1
    assert 0 < latitude[0]**2 / 2 < 1
    seen = set()
    for raw in normals:
        point = raw
        for _ in range(63):
            point = rotate(point, -parameter)
        for _ in range(64):
            assert point not in seen
            seen.add(point)
            assert dot(point, point) == 2
            point = rotate(rotate(point, parameter), parameter)
    assert len(seen) == 192
    print("PASS. All 192 exact registered checkpoint normals are distinct.")


if __name__ == "__main__":
    check_words()
    check_checkpoints()
