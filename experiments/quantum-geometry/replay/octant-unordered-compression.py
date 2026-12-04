"""Bound the classical side information for ordered octant frames in bits/frame.

Run with Python and python-flint 0.9.0:
    python3 octant-unordered-compression.py [--frames 2|3]

O_i is the ordered gate and Y_i its unordered pair of slots. With three frames
we bound the rate below by h(O) - H(Y_3 | Y_1,Y_2) and above by
H(O_2 | O_1,Y_2,Y_3). The two-frame version drops Y_3 in the upper bound.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

children = run_path(str(Path(__file__).with_name("first-frame-qubit-minimum.py")))["children"]
ROOT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
AXES = tuple(permutations(range(3)))


def ordered_cells(frames, vertices=ROOT, word=()):
    if len(word) == frames:
        yield word, vertices
        return
    level = [vertices]
    for _ in range(3):
        level = [child for parent in level for child in children(parent)]
    for gate, child in enumerate(level):
        yield from ordered_cells(frames, child, word + (gate,))


def ball(value):
    return arb(value.numerator) / value.denominator


@cache
def edge_integral(start, end):
    """Integrate the Green primitive along an oriented projected edge."""
    if end < start:
        return -edge_integral(end, start)
    x0, y0 = start
    x1, y1 = end
    if x0 == x1:
        return arb(0)
    dx, dy = ball(x1 - x0), ball(y1 - y0)
    x0, y0 = ball(x0), ball(y0)

    def integrand(t, analytic):
        x, y = x0 + t * dx, y0 + t * dy
        return ((x + y) / (1 - y)).log(analytic=analytic) / (1 - x*x)

    return -dx * acb.integral(integrand, 0, 1).real


@cache
def stationary_mass(vertices):
    """Integrate 4/[π²(1−x)(1−y)(x+y)] over the triangle."""
    scale = 4 / arb.pi()**2
    sums = [sum(v) for v in vertices]
    if 1 in sums:
        # Only a repeated root corner retains a coordinate vertex. Its largest
        # coordinate runs from n/(n+1) to 1 after n subdivisions. Integrate
        # the marginal −8 log(x)/[π²(1−x²)] analytically at the endpoint.
        n = max(sums) - 1
        x = arb(n) / (n + 1)
        dilog_odd = (x.polylog(2) - (-x).polylog(2)) / 2
        return 2 * scale * (arb.pi()**2 / 8 + x.log()*x.atanh() - dilog_odd)

    points = [(Fraction(v[0], s), Fraction(v[1], s)) for v, s in zip(vertices, sums)]
    boundary = sum(edge_integral(points[i], points[(i + 1) % 3]) for i in range(3))
    # The symmetry cache orders vertices independently of orientation.
    return scale * abs(boundary)


def ordered_rate():
    """Compute the ordered entropy per full frame in bits from the marginal."""
    half = arb(1) / 2
    ln2 = arb(2).log()
    odd1, odd2, odd3 = [(half.polylog(k) - (-half).polylog(k)) / 2 for k in (1, 2, 3)]
    # I_j = integral from 1/2 to 1 of (−log x)^j/(1−x²). Integrate the
    # geometric series from 0 to 1 and subtract its integral up to 1/2.
    i1 = arb.pi()**2 / 8 - ln2*odd1 - odd2
    i2 = 7 * arb(3).zeta() / 4 - ln2**2*odd1 - 2*ln2*odd2 - 2*odd3
    central_probability = 1 - 24 * i1 / arb.pi()**2
    return 3 * (central_probability * 2 * ln2 + 72 * i2 / arb.pi()**2) / ln2


def entropy(distribution):
    return -sum(p * p.log() for p in distribution.values()) / arb(2).log()


def certify(frames):
    ctx.prec = 96
    slot = [min(gate, 8 * (gate % 8) + gate // 8) for gate in range(64)]
    unordered, prefix = defaultdict(arb), defaultdict(arb)
    mixed, mixed_with_target = defaultdict(arb), defaultdict(arb)
    count = 0
    for word, vertices in ordered_cells(frames):
        # The invariant density is symmetric in the three spatial coordinates.
        key = min(tuple(sorted(tuple(v[i] for i in axes) for v in vertices)) for axes in AXES)
        p = stationary_mass(key)
        assert p > 0
        visible = tuple(slot[gate] for gate in word)
        unordered[visible] += p
        prefix[visible[:-1]] += p
        # The upper bound conditions on O_1 and all visible slots from frame 2.
        mixed[(word[0], visible[1:])] += p
        mixed_with_target[(word[:2], visible[2:])] += p
        count += 1

    assert count == 64**frames and len(unordered) == 36**frames
    assert 1 in sum(unordered.values())
    lower = ordered_rate() - (entropy(unordered) - entropy(prefix))
    upper = entropy(mixed_with_target) - entropy(mixed)
    assert 0 < lower and lower < upper and upper < 1
    if frames == 3:
        assert lower > arb("0.54830424822") and upper < arb("0.57783782261")
    print(f"{frames} frames, {count} ordered cells, {len(unordered)} unordered records")
    print(f"Lower bound (bits/frame) {lower.str(15)}")
    print(f"Upper bound (bits/frame) {upper.str(15)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frames", type=int, choices=(2, 3), default=3)
    certify(parser.parse_args().frames)
