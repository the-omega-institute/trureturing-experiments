"""Verify the stopping-path bounds for cumulative native clock endpoints."""
from collections import Counter
from fractions import Fraction
from itertools import accumulate, product
from operator import xor
from pathlib import Path
from runpy import run_path

native = run_path(str(Path(__file__).with_name("time-decimation.py")))


def stopping_counts(ticks):
    if ticks < 3:
        raise ValueError("the root at native gate six requires three ticks")
    depth = (ticks // 6).bit_length()
    width = 2 ** depth
    shortest = (6 * width - ticks + 2) // 3
    return Counter({depth: shortest, depth + 1: 2 * (width - shortest)})


def enumerate_tree(ticks):
    leaves = Counter()
    pending = [(6, 0)]
    while pending:
        gate, depth = pending.pop()
        if gate > ticks:
            leaves[depth] += 1
        else:
            pending.extend(((2 * gate - 3, depth + 1), (2 * gate, depth + 1)))
    return leaves


def native_counts(ticks):
    counts = Counter()
    transpose = Counter()
    for decisions in product((0, 1), repeat=2 * ticks - 2):
        bits = (0, 0, 0, *decisions)
        axes = native["word"]((1, 2), decisions)
        coarse = native["grouped"](axes)
        fine_ends = accumulate(axes[:ticks], xor)
        paired_ends = accumulate(coarse, xor)
        aligned = len({a ^ b for a, b in zip(fine_ends, paired_ends, strict=True)}) == 1
        blocks = all(not (bits[2*j-1] and bits[2*j]) for j in range(2, ticks+1))
        parity = all(bits[j] == bits[2*j-3] ^ bits[2*j] for j in range(4, ticks+1))
        expected = bits[4] == 0 and bits[6] == 1 and blocks and parity
        assert aligned == expected
        weight = sum(decisions)
        if aligned:
            counts[weight] += 1
        # The initial ordered fine pair fixes the unique transposition.
        relabel = {1: 3, 2: 2, 3: 1}
        if all(relabel[a] == b for a, b in zip(axes[:ticks], coarse, strict=True)):
            transpose[weight] += 1
    return counts, transpose


def evaluate(counts, odds):
    return sum(size * odds**power for power, size in counts.items())


if __name__ == "__main__":
    for ticks in range(3, 1025):
        assert stopping_counts(ticks) == enumerate_tree(ticks)
    for ticks in range(3, 10):
        paths = stopping_counts(ticks)
        depth = min(paths)
        counts, transpose = native_counts(ticks)
        assert min(counts) == depth + 1 and counts[depth+1] == paths[depth]
        for odds in (Fraction(1, 64), Fraction(1, 3), Fraction(1), Fraction(2)):
            path_sum = odds * evaluate(paths, odds)
            assert path_sum <= evaluate(counts, odds) <= evaluate(transpose, odds) * path_sum
        print(ticks, depth + 1, paths[depth], sum(counts.values()))
    assert stopping_counts(64) == Counter({4: 11, 5: 10})
