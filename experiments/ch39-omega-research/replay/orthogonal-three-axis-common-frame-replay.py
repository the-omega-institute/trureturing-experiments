from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from itertools import product
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    existing = run_path(str(Path(__file__).with_name(
        "orthogonal-central-joint-program-readout-replay.py"
    )))
one, axis_i, axis_j, axis_k = existing["basis"]
gate = existing["gate"]
action = existing["action"]
dot = existing["dot"]
multiply = existing["multiply"]
conjugate = existing["conjugate"]
native_projection = existing["native_projection"]
catalogue = tuple(gate(index) for index in range(64))


def neg(quaternion):
    return tuple(-entry for entry in quaternion)


def verify_word(word):
    normal = left_total = right_total = one
    signature = []
    for index in word:
        left, right = catalogue[index]
        signature.append(native_projection(index, normal))
        u = (0, *(2 * entry for entry in left[1:]))
        v = (0, *(2 * entry for entry in right[1:]))
        ux = multiply(u, normal)
        axial_b = ux[1] - multiply(normal, v)[1]
        axial_t = -multiply(ux, v)[1]
        for sign in (-1, 1):
            m00 = 1 + sign * normal[1]
            m11 = 1 + sign * axial_t / 3
            assert m00 > 0 and m00 * m11 > axial_b**2 / 12
        successor = action(left, right, normal)
        assert dot(successor, normal) == Q(1, 2)
        normal = successor
        left_total = multiply(left, left_total)
        right_total = multiply(right, right_total)
    assert normal == one and left_total == right_total
    return left_total, signature


@lru_cache(None)
def guarded_moves(normal):
    moves = []
    for index, (left, right) in enumerate(catalogue):
        successor = action(left, right, normal)
        if dot(successor, normal) == Q(1, 2):
            moves.append((successor, left, right, native_projection(index, normal)))
    return moves


def check_shorter_slots():
    paths = {(one, one, one, ())}
    for depth in range(1, 4):
        paths = {
            (successor, multiply(left, left_total), multiply(right, right_total),
             signature + (clock,))
            for normal, left_total, right_total, signature in paths
            for successor, left, right, clock in guarded_moves(normal)
        }
        closed = defaultdict(set)
        for normal, left, right, signature in paths:
            if normal == one:
                assert left == right
                closed[signature].add(left)
        relative = {multiply(conjugate(ref), sig)
                    for factors in closed.values() for ref, sig in product(factors, repeat=2)}
        assert not relative.intersection((axis_j, neg(axis_j), axis_k, neg(axis_k)))
        if depth == 1:
            assert not closed
        if depth == 2:
            assert axis_i in relative


def main():
    rows = (
        ((37, 52), (1, 62), neg(axis_i), one, neg(axis_i)),
        ((1, 13, 1, 13), (1, 13, 62, 31), neg(one), neg(axis_j), neg(axis_j)),
        ((1, 61, 61, 41), (1, 19, 44, 32), neg(axis_i), axis_j, neg(axis_k)),
    )
    signal = reference = one
    for signal_word, ref_word, signal_factor, ref_factor, relative_factor in rows:
        actual_signal, signal_profile = verify_word(signal_word)
        actual_ref, ref_profile = verify_word(ref_word)
        assert signal_profile == ref_profile
        assert actual_signal == signal_factor and actual_ref == ref_factor
        assert multiply(conjugate(actual_ref), actual_signal) == relative_factor
        signal = multiply(actual_signal, signal)
        reference = multiply(actual_ref, reference)
    assert signal == reference == one
    for vector in (one, axis_i, axis_j, axis_k):
        assert action(signal, signal, vector) == action(reference, reference, vector) == vector
    check_shorter_slots()
    print("PASS: ten matched native pulses per arm, regular arcs, and the identity Spin(4) return.")
    print("PASS: shorter closed slots cannot supply relative j or k under the axial matching rule.")


if __name__ == "__main__":
    main()
