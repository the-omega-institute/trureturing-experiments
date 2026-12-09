"""Verify the Hurwitz phase restrictions and the guarded seam stabilizers."""

from itertools import product
from pathlib import Path
from runpy import run_path


proof = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
compose = proof['compose']
one = (2, 0, 0, 0)
i, j, k = (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2)


def negate(q):
    return tuple(-value for value in q)


def inverse(q):
    return q[0], *(-value for value in q[1:])


def representative(pair):
    return min(pair, tuple(map(negate, pair)))


trigrams = list(product((-1, 1), repeat=3))
registered_moves = [((1, *left), (1, *right)) for left, right in product(trigrams, repeat=2)
                    if sum(a != b for a, b in zip(left, right)) == 1]
registered_group = {representative((one, one))}
while True:
    enlarged = registered_group | {
        representative(tuple(map(compose, pair, move)))
        for pair, move in product(registered_group, registered_moves)
    }
    if enlarged == registered_group:
        break
    registered_group = enlarged
assert len(registered_group) == 96
assert {pair for pair in registered_group if pair[0] == pair[1]} == {
    representative((axis, axis)) for axis in (one, i, j, k)
}

common = set(proof['letters'])
assert len(common) == 6
intersection_sizes = []
for axis in (i, j, k):
    rotated = {tuple(compose(compose(inverse(axis), q), axis) for q in pair) for pair in common}
    intersection_sizes.append(len(common & rotated))
assert intersection_sizes == [0, 0, 4]
assert compose(compose(k, i), inverse(k)) == negate(i)
print('PASS. The crossed guards exclude the two other half-turn stabilizers at the marked seam.')

hurwitz = list(product((-1, 1), repeat=4))
hurwitz.extend(tuple(sign * q for q in axis) for axis, sign in product((one, i, j, k), (-1, 1)))
assert len(set(hurwitz)) == 24
for q in hurwitz:
    scalar, *axis = q
    if not any(axis):
        assert abs(scalar) == 2
    elif scalar == 0:
        assert compose(q, q) == negate(one)
        assert sorted(map(abs, axis)) == [0, 0, 2]
    else:
        assert all(abs(value) == 1 for value in axis)
        assert compose(compose(q, q), q) in (one, negate(one))
print('PASS. Oriented left-axis stabilizers carry only signs or cube-root phases.')
