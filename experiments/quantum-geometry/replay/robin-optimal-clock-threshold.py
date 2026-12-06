"""Optimize two accepted Robin bits sharing an erased depth 0, 1 or 2."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

reader = run_path(str(Path(__file__).with_name("robin-erased-clock-bit.py")))


def threshold_changes():
    parents = [(1, reader["root"])]
    margins = {}
    changes = defaultdict(list)
    depth_two_hits = []
    for depth in range(3):
        count = 0
        for address, k, margin, area, contrast in reader["clock_rows"](parents):
            count += 1
            endpoint = address * 64**k
            margins[endpoint] = margin
            changes[endpoint].append((depth, area, contrast))
            if depth == 2:
                if margin < 1:
                    depth_two_hits.append((address, k))
                else:
                    assert margin > 1
        assert count == 64 * 2**depth
        if depth < 2:
            parents = [(64 * address + d, reader["frame"](triangle, d))
                       for address, triangle in parents for d in (0, 21)]
    assert depth_two_hits == [(263520, 0)]
    # Floating-point midpoints propose an order. Every neighbor must separate in Arb.
    order = sorted(margins, key=lambda e: float(margins[e]))
    assert all(margins[a] < margins[b] for a, b in zip(order, order[1:]))
    return margins, changes, order


def main():
    ctx.prec = 192
    margins, changes, order = threshold_changes()
    means = [arb(0) for _ in range(3)]
    contrasts = [arb(0) for _ in range(3)]
    winners = []
    for left, right in zip(order, order[1:] + [None]):
        # On (R(left), R(right)] the strict threshold includes this entire tie group.
        for depth, area, contrast in changes[left]:
            means[depth] += area
            contrasts[depth] += contrast
        for i, j in combinations(range(3), 2):
            u, v = contrasts[i], contrasts[j]
            if u * v > 0:
                continue
            if not u * v < 0:
                # If a feasible pair exists, |w*u| = |(1-w)*v| is no larger
                # than either absolute contrast. Equal or zero cases are covered.
                assert 4 * min(abs(u).upper(), abs(v).upper()) < arb("0.002735")
                continue
            weight = v / (v - u)
            success = arb(1) / 2 + abs(4 * weight * u * (means[i] - means[j]))
            if success < arb("0.502735"):
                continue
            assert arb("0.50282633154057962520") < success < arb("0.50282633154057962522")
            winners.append((left, right, i, j))
            print("interval endpoints", left, right, "depth pair", i, j,
                  "weight on first depth", weight.str(19), "success", success.str(21))
    assert winners == [(265344, 16866432, 0, 1), (16866432, 262464, 0, 1)]
    # Crossing the common boundary changes only depth 2. Both winning points
    # use the same probabilities at depths 0 and 1, hence the exact same gain.
    assert {depth for depth, _, _ in changes[16866432]} == {2}
    print("legal minimizing endpoints", len(order), "range",
          margins[265344].str(19), margins[262464].str(19))


if __name__ == "__main__":
    main()
