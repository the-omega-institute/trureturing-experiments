"""Compare both clocks on identical native axis words, including all global labelings."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb
from pathlib import Path
from runpy import run_path


# Use the experiment's existing single-trajectory generator and pair product.
clock = run_path(str(Path(__file__).with_name("time-decimation.py")))
pairs, word, grouped = clock["PAIRS"], clock["word"], clock["grouped"]
labels = tuple(permutations((1, 2, 3)))


def relabel(axis, permutation):
    return permutation[axis - 1]


def first_return_envelope(bits):
    """The exceptional cylinders in the proof, indexed by the native gate of first return."""
    if 1 not in bits:
        return False
    index = bits.index(1)
    gate = index + 3
    return (gate <= 4 or index >= len(bits) - 2
            or (gate % 2 == 1 and any(bits[index + 1:index + 4])))


def check_records(length):
    n = 2 * length - 2
    # Axis permutations transport the first pair (1,2) to each of the six pairs.
    # Exhaustively classify the word up to this symmetry and expand the class counts.
    by_count = Counter()
    for bits in product((0, 1), repeat=n):
        axes = word((1, 2), bits)
        coarse = grouped(axes)
        fine = axes[:length]
        permutations_ok = [p for p in labels if all(relabel(c,p) == a for a,c in zip(fine,coarse,strict=True))]
        if permutations_ok:
            assert len(permutations_ok) == 1
            assert not any(bits) or first_return_envelope(bits)
            perm = permutations_ok[0]
            fixed_points = sum(i == axis for i, axis in enumerate(perm, 1))
            by_count[bits.count(1), fixed_points] += 1
        if not any(bits):
            assert permutations_ok == [(3, 2, 1)]
    return by_count


def exact_probabilities(length, rate, histogram):
    n = 2 * length - 2
    types = Counter()
    for (k, fixed_points), size in histogram.items():
        types[fixed_points] += size * rate**k * (1-rate)**(n-k)
    # Class sizes for the identity, transpositions and three-cycles.
    per_permutation = {f: types[f]/d for f,d in ((3,1),(1,3),(0,2))}
    baseline = (1-rate)**n
    adaptive = sum(types.values())
    assert baseline <= adaptive <= baseline + 7*rate
    for f, prob in per_permutation.items():
        lower = baseline/3 if f == 1 else 0
        assert lower <= prob <= lower+7*rate
    return adaptive, max(per_permutation.values())


def verify_phase_envelope(length, denominator):
    """Confirm interval counts and masses in the actual lexicographic preparation at r=1/4."""
    n = 2*length-2
    # Scale atom masses by 4^n, conditional on one fixed initial pair.
    scale = 4**n
    left = 0
    exact_hits = envelope_runs = 0
    in_envelope = False
    baseline_cells = 0
    for common in product((0,1), repeat=n):
        bits = tuple(1-x for x in common)
        axes = word((1,2), bits)
        coarse = grouped(axes)
        fine = axes[:length]
        width = 3**sum(common)
        right = left + width
        assert width > 0
        accepted = any(all(relabel(c,p) == a for c,a in zip(coarse,fine,strict=True)) for p in labels)
        upper = not any(bits) or first_return_envelope(bits)
        assert not accepted or upper
        envelope_runs += upper and not in_envelope
        in_envelope = upper
        baseline_cells += not any(bits)
        if accepted:
            # Count grid points h/denominator in [left/scale,right/scale).
            exact_hits += (right*denominator + scale-1)//scale - (left*denominator + scale-1)//scale
        left=right
    assert left == scale and baseline_cells == 1 and envelope_runs <= length+3
    return Fraction(exact_hits, denominator), envelope_runs


if __name__ == "__main__":
    for m in range(4,9):
        counts = check_records(m)
        for r in map(Fraction, ("0", "1/100", "1/4", "1/2", "1")):
            result = exact_probabilities(m,r,counts)
            if r == Fraction(1,4):
                grid, runs = verify_phase_envelope(m,257)
                print(f"m={m}, r={r}, adaptive={result[0]}, best common={result[1]}, "
                      f"conditional 257-point grid={grid}, envelope intervals={runs}")
