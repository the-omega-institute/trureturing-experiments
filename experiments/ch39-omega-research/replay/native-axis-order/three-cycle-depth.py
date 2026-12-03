"""Count whole-record three-cycle calibrations and bound their odds."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path


def leaf_counts(m):
    """Number of stopping leaves at each depth, indexed from the root at 4."""
    if m < 4:
        raise ValueError("the comparison uses at least four paired ticks")
    internal = 1
    depth = 0
    leaves = Counter()
    while internal:
        depth += 1
        width = 2**depth
        # The complete level starts at width + 3 and has spacing three.
        next_internal = min(width, max(0, (m - width) // 3))
        leaf_count = 2 * internal - next_internal
        if leaf_count:
            leaves[depth] = leaf_count
        internal = next_internal
    return leaves


def explicit_leaves(m):
    counts = Counter()
    pending = [(4, 0)]
    while pending:
        node, depth = pending.pop()
        if node > m:
            counts[depth] += 1
        else:
            pending.extend(((2*node-3, depth+1), (2*node, depth+1)))
    return counts


def path_sum(leaves, odds):
    return sum(count * odds**(depth+1) for depth, count in leaves.items())


if __name__ == "__main__":
    native_counts = run_path(str(Path(__file__).with_name("clock-survival-rate.py")))["checked_counts"]
    for m in range(4, 1025):
        counts = leaf_counts(m)
        assert counts == explicit_leaves(m)
        shortest = (m//4).bit_length()
        assert min(counts) == shortest
        assert counts[shortest] == (4 * 2**shortest - m + 2)//3
        assert sum(count * Fraction(1, 2)**d for d, count in counts.items()) == 1
    for m in range(4, 10):
        counts = native_counts(m)
        shortest = min(leaf_counts(m))
        assert min(k for (k, trans) in counts if not trans) == shortest+1
        assert counts[shortest+1, False] == leaf_counts(m)[shortest]
        for x in (Fraction(1, 7), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3)):
            tr = sum(n*x**k for (k, trans), n in counts.items() if trans)
            cycle = sum(n*x**k for (k, trans), n in counts.items() if not trans)
            bound = path_sum(leaf_counts(m), x)
            assert cycle/tr <= bound
            if 2*x <= 1:
                assert bound <= x*(2*x)**shortest
    m = 64
    x = Fraction(1, 7)
    print("m=64 leaves by depth", sorted(leaf_counts(m).items()))
    print("three-cycle/transposition odds at r=1/8 at most", path_sum(leaf_counts(m), x))
