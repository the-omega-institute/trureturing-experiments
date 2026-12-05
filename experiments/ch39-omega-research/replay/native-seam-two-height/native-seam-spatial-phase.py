"""Certify the supporting planes of all acute literal short arcs."""

from collections import defaultdict, deque
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


orbit = run_path(str(Path(__file__).with_name("seam-fibre-clock-optimum.py")))
START, transitions = (orbit[name] for name in ("START", "transitions"))


def antipode(vertex):
    return tuple(tuple(-coordinate for coordinate in part) for part in vertex)


def sample(vertex):
    return tuple(2 * intercept + slope for intercept, slope in zip(*vertex))


def supporting_plane(left, right):
    p, q = sample(left), sample(right)
    wedge = tuple(p[i] * q[j] - p[j] * q[i] for i, j in combinations(range(4), 2))
    divisor = gcd(*wedge)
    assert divisor, "sampled supporting plane is degenerate at t=1/2"
    if next(value for value in wedge if value) < 0:
        divisor = -divisor
    return tuple(value // divisor for value in wedge)


def acute_chords():
    ctx.prec = 120
    slope = (arb.pi() * (1 - 1 / arb(2).sqrt()) / 2).tan()
    assert arb(str(orbit["LOWER"])) < slope < arb(str(orbit["UPPER"]))

    seen = {START}
    todo = deque(seen)
    chords = {}
    while todo:
        source = todo.popleft()
        for _, target, overlap in transitions(source):
            chord = tuple(sorted((source, target)))
            value = tuple(overlap.all_coeffs())
            assert chords.setdefault(chord, value) == value
            if target not in seen:
                seen.add(target)
                todo.append(target)
    assert len(seen) == 144 and len(chords) == 2304
    return chords


def certify():
    chords = acute_chords()

    by_plane = defaultdict(set)
    for source, target in chords:
        by_plane[supporting_plane(source, target)].add((source, target))
    assert len(by_plane) == 1152
    for group in by_plane.values():
        assert len(group) == 2
        source, target = next(iter(group))
        opposite = tuple(sorted((antipode(source), antipode(target))))
        assert opposite in group and opposite != (source, target)
    print("144 vertices, 2304 acute undirected arcs, 1152 sample planes.")
    print("Every sample-plane group is exactly one antipodal pair of arcs.")


if __name__ == "__main__":
    certify()
