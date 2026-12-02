"""Determine all three modulation scales from two labeled all-shared reference means.

The fixed unknown starting frame is one of the twelve native projective
Hurwitz rays. The physical gain is positive and common across settings.
Frame indices follow depth-four-frame-gap.py. Requires python-flint 0.9.0.
"""

from importlib import import_module
from itertools import combinations, product

from flint import acb, arb, ctx

amplitude = import_module("height-partition-unknown-amplitude")
three = amplitude.replay
gate = three.gate
SHARED = (0,) * 6


def rotate(triple):
    return (triple[2], triple[0], triple[1])


def rotate_ray(q):
    return gate.ray((q[0], *rotate(q[1:])))


def reference_vectors():
    cells = [(cell, gate.side_word(*cell))
             for cell in product(range(gate.CELLS), repeat=3)]
    endpoints = sorted({word for _, word in cells})
    words = [(cell, endpoints.index(word)) for cell, word in cells]
    accepts = [[(i, j) for i, left in enumerate(endpoints)
                for j, right in enumerate(endpoints) if gate.accepts(frame, left, right)]
               for frame in gate.FRAMES]
    # A simultaneous cyclic permutation preserves these two acceptance tables
    # and permutes the Fourier modes. Each of the two gate coefficients is
    # therefore constant across modes, with all height factors common to frames.
    fixed = [gate.FRAMES.index(q) for q in ((1, 0, 0, 0), (1, 1, 1, 1))]
    assert all(gate.side_word(*rotate(cell)) == rotate_ray(word) for cell, word in cells)
    for i in fixed:
        pairs = {(endpoints[j], endpoints[k]) for j, k in accepts[i]}
        assert {(rotate_ray(left), rotate_ray(right)) for left, right in pairs} == pairs
    assert {(*rotate(mode[:3]), *rotate(mode[3:])) for mode in three.MODES} == set(three.MODES)

    g, h = (z.imag for z in acb.zeta_zeros(1, 2))
    logs = [arb(p).log() for p in three.PRIMES]
    columns = []
    for mode in three.MODES:
        left = three.side_measure(mode[:3], words)
        right = three.side_measure(mode[3:], words)
        coefficients = [sum(left[j] * right[k] for j, k in pairs) for pairs in accepts]
        values = amplitude.scores(mode, [SHARED], coefficients, logs, (g + h) / 2, (h - g) / 2)
        columns.append([values[i, SHARED] for i in range(len(gate.FRAMES))])
    return list(zip(*columns, strict=True)), tuple(fixed)


def main():
    ctx.prec = 192
    rows, proportional = reference_vectors()
    assert all(not x.contains(0) for row in rows for x in row)
    assert arb("0.76989065466871") < rows[proportional[1]][0] / rows[proportional[0]][0] < arb("0.76989065466873")
    for first, second in combinations(range(3), 2):
        distinct = 0
        for i, j in combinations(range(len(rows)), 2):
            if (i, j) == proportional:
                continue
            x, y = rows[i], rows[j]
            if (x[first] > 0) == (y[first] > 0):
                assert not (x[first] * y[second] - x[second] * y[first]).contains(0)
            distinct += 1
        assert distinct == 65
        print("Reference modes", first + 1, second + 1, "separate 11 positive rays")
    # Each pair below can match its singleton reference within [eta, 2 eta],
    # yet at least one other mode gives different scales.
    for k, j in enumerate((3, 1, 2)):
        pivot, other = rows[0], rows[j]
        ratio = other[k] / pivot[k]
        assert 1 < ratio < arb(3) / 2
        assert any(not (other[t] - ratio * pivot[t]).contains(0) for t in range(3))
        print("Singleton", k + 1, "colliding frames", 0, j, "gain ratio", ratio)


if __name__ == "__main__":
    main()
