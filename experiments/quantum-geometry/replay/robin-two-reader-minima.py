"""Certify the least joint Robin margins on the 4096 two-frame octant cells.

A uses the §30.12 arithmetic child order. B writes the §39.11 blueprint
digits directly. Each starts with sentinel 1. A frame has three substeps.
Run with python-flint 0.9.0.
"""

from functools import cache, reduce
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpz


blueprint = run_path(str(Path(__file__).with_name("blueprint-eight-state-recovery.py")))
root = blueprint["ROOT"]
split_a = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))["children"]
split_b = blueprint["children"]
ctx.prec = 144
euler_factor = arb.const_euler().exp()


def cells(split):
    layer = {1: root}
    for _ in range(6):
        layer = {4 * q + d: child for q, tri in layer.items()
                 for d, child in enumerate(split(tri))}
    result = {tuple(sorted(tri)): (q, tri) for q, tri in layer.items()}
    assert len(result) == 4096
    return result


@cache
def margin(n):
    assert n > 5040
    return euler_factor * arb(n).log().log() - arb(fmpz(n).divisor_sigma(1)) / n


def legal_depths(q):
    # For k >= 1 the step in the divisor ratio is less than
    # (1 + ln(8192))/64^k < 11/64^k, by the harmonic bound on the odd part.
    # The step in the ruler exceeds ln(64)/(ln(q)+(k+1)ln(64)) > 1/(k+4).
    # Already 11/64 < 1/5, and the inequality persists for all later k.
    return (0, 1) if q > 5040 else (1,)


def physical_path(q, tri, other_q, other_tri, split, other_split):
    """Follow this reader's zero child and identify it in the other ordering."""
    for k in range(1, 9):
        for _ in range(3):
            tri = split(tri)[0]
            target = tuple(sorted(tri))
            matches = [(digit, child) for digit, child in enumerate(other_split(other_tri))
                       if tuple(sorted(child)) == target]
            (digit, other_tri), = matches
            other_q = 4 * other_q + digit
        q *= 64
        # The runner-up of each physical comparison is proved below 5/2.
        if margin(q) > arb(5) / 2:
            break
        yield k, q, other_q


def report(name, rows, expected):
    # Floats only suggest the two smallest rows. Arb certifies the order
    # against every remaining row before any result is reported.
    rows.sort(key=lambda row: float(row[0]))
    first, second, *others = rows
    assert first[0] < second[0] < arb(5) / 2
    assert all(second[0] < row[0] for row in others)
    assert first[1:] == expected
    for rank, row in enumerate((first, second), 1):
        value, parents, depths, endpoints = row
        print(f"{name} #{rank}: {parents}, zero frames {depths}, endpoints {endpoints}, {value}")


def main():
    a_cells, b_cells = cells(split_a), cells(split_b)
    assert a_cells.keys() == b_cells.keys()
    tail = reduce(arb.min, (margin(q * 64**9) for q in range(4096, 8192)))
    assert tail > arb("2.50757")
    print(f"Smallest tracked zero-ray margin at k = 9: {tail}")
    separate, common, physical, forced = [], [], [], []
    for cell, (a, tri_a) in a_cells.items():
        b, tri_b = b_cells[cell]
        parents = (a, b)
        # Resolve both minima rigorously whenever a parent itself is legal.
        depths = []
        for q in parents:
            ks = legal_depths(q)
            k = min(ks, key=lambda i: float(margin(q * 64**i)))
            assert all(k == i or margin(q * 64**k) < margin(q * 64**i) for i in ks)
            depths.append(k)
        endpoints = tuple(q * 64**k for q, k in zip(parents, depths))
        separate.append((margin(endpoints[0]).max(margin(endpoints[1])),
                         parents, tuple(depths), endpoints))
        for k in legal_depths(min(a, b)):
            n, m = a * 64**k, b * 64**k
            row = (margin(n).max(margin(m)), parents, k, (n, m))
            common.append(row)
            if k == 0:
                physical.append((row[0], parents, ("start", 0), parents))
        for label, path in (
            ("A", physical_path(a, tri_a, b, tri_b, split_a, split_b)),
            ("B", physical_path(b, tri_b, a, tri_a, split_b, split_a)),
        ):
            for k, tracked, other in path:
                ends = (tracked, other) if label == "A" else (other, tracked)
                forced.append((margin(tracked).max(margin(other)), parents, (label, k), ends))

    report("separate numerical rays", separate, ((7488, 4725), (0, 1), (7488, 302400)))
    report("common numerical depth", common, ((4230, 5610), 1, (270720, 359040)))
    report("same physical path", physical + forced, ((5928, 6390), ("start", 0), (5928, 6390)))
    report("same path, at least one frame", forced, ((7569, 4798), ("A", 1), (484416, 307125)))


if __name__ == "__main__":
    main()
