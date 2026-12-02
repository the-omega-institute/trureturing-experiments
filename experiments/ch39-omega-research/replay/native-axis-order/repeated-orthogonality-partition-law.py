"""Ranks for populations of repeated native orthogonality bits (python-flint 0.9.0).

A batch keeps a partition of six labeled clocks and a known initial ray. Each
trial resets the ray and independently redraws the offsets and the equiprobable
block heights. The three possible modulation settings are those of the
three-readout replay in this directory. Counts here are trials per batch.
"""

from collections import Counter
from importlib import import_module
from itertools import product
from math import prod

from flint import acb, arb, arb_mat, ctx

three = import_module("three-readout-height-partition")


def partition_coordinates(partitions):
    g, h = (zero.imag for zero in acb.zeta_zeros(1, 2))
    gate = three.gate
    cells = [(cell, gate.side_word(*cell))
             for cell in product(range(gate.CELLS), repeat=3)]
    endpoints = sorted({word for _, word in cells})
    words = [(cell, endpoints.index(word)) for cell, word in cells]
    coordinates, restrictions = [], []
    for mode in three.MODES:
        axes = tuple(i for i, n in enumerate(mode) if n)
        frequencies = [mode[i] * arb(three.PRIMES[i]).log() for i in axes]
        common = ((g + h) * sum(frequencies) / 2).cos()
        left = three.side_measure(mode[:3], words)
        right = three.side_measure(mode[3:], words)
        for frame in gate.FRAMES:
            coefficient = sum(left[i] * right[j]
                              for i, lword in enumerate(endpoints)
                              for j, rword in enumerate(endpoints)
                              if gate.accepts(frame, lword, rword))
            assert not (coefficient * common).contains(0)

        values = {}
        for part in three.partitions(len(axes)):
            sums = [sum(x for x, block in zip(frequencies, part) if block == j)
                    for j in range(max(part) + 1)]
            values[part] = prod(((h - g) * x / 2).cos() for x in sums)
        local = [three.restrict(part, axes) for part in partitions]
        restrictions.append(local)
        coordinates.append([values[key] for key in local])
    return coordinates, restrictions


def certified_rank(coordinates, exponents):
    powers = [[[value**k for k in range(1 + max(e[axis] for e in exponents))]
               for value in column] for axis, column in enumerate(coordinates)]
    rows = [[powers[0][i][a] * powers[1][i][b] * powers[2][i][c]
             for a, b, c in exponents] for i in range(len(coordinates[0]))]
    matrix = arb_mat(rows)
    gram = (matrix * matrix.transpose() if matrix.nrows() <= matrix.ncols()
            else matrix.transpose() * matrix)
    determinant = gram.det()
    assert determinant > 0
    return gram.nrows(), determinant.log() / arb(10).log()


def main():
    ctx.prec = 384
    partitions = three.partitions(6)
    assert len(partitions) == 203
    coordinates, restrictions = partition_coordinates(partitions)
    for degree, expected in ((8, 165), (9, 203)):
        exponents = [(a, b, c) for a in range(degree + 1)
                     for b in range(degree + 1 - a)
                     for c in range(degree + 1 - a - b)]
        rank, logdet = certified_rank(coordinates, exponents)
        assert rank == expected
        print("Variable schedules, budget", degree, "columns", len(exponents),
              "rank", rank, "log10 Gram determinant", logdet)

    for axis in range(3):
        others = [table for j, table in enumerate(restrictions) if j != axis]
        fibers = Counter(zip(*others, strict=True))
        # In one fiber all readings in the two other settings are constant.
        # With s uses of this setting only s+1 univariate moments are available.
        assert max(fibers.values()) == 7
    exponents = list(product(range(7), repeat=3))
    rank, logdet = certified_rank(coordinates, exponents)
    assert rank == 203
    print("Single fixed schedule (6, 6, 6), rank", rank,
          "log10 Gram determinant", logdet)


if __name__ == "__main__":
    main()
