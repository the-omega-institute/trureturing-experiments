#!/usr/bin/env python3
"""Replay the gauge bound, low-spectrum constants, spin masks and Haar areas."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
WINDOW = "ch39-uniform-collision-gauge-window-on-interior"
COLLISION = "ch39-instantonic-collision-twist-spectrum"
SOURCES = {
    f"{WINDOW}.md": "c0fb8d8266de7a706451937fea380ec3ac4065c50f611620eaadb5fdd7322255",
    f"{WINDOW}.py": "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    f"{COLLISION}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    f"{COLLISION}.py": "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
}
LOW = F(1, 3000)
GAUGE = F(1, 3560)
LOW_RADIUS = F("0.01828")
GAUGE_RADIUS = F("0.016776")


def to_steps(four):
    return (*four, -sum(four))


def rotate(values, k):
    return values[k:] + values[:k]


def combine(values, k, sign):
    return tuple(x + sign*y for x, y in zip(values, rotate(values, k), strict=True))


def relaxed_gap_minimum(offset, slope, balanced):
    """Minimize the sum of coordinate circle distances squared for 0 <= t <= 1."""
    cuts = {F(0), F(1)}
    for c, a in zip(offset, slope, strict=True):
        if a:
            lo, hi = sorted((c, c+a))
            cuts.update((n + F(1, 2) - c) / a
                        for n in range(floor(lo), ceil(hi))
                        if lo < n + F(1, 2) < hi)
    cuts = sorted(cuts)
    curvature = sum(a*a for a in slope)
    assert curvature > 0
    minima = []
    for left, right in zip(cuts, cuts[1:]):
        mid = (left+right)/2
        lifts = tuple(balanced(c+a*mid)-a*mid for c, a in zip(offset, slope, strict=True))
        stationary = -sum(a*c for c, a in zip(lifts, slope, strict=True))/curvature
        t = min(right, max(left, stationary))
        minima.append(sum((c+a*t)**2 for c, a in zip(lifts, slope, strict=True)))
    return min(minima)


def verify_spin_masks(source):
    short = to_steps(source["SHORT"])
    assert short == (0, 0, 1, -1, 0)
    balanced = source["balanced"]
    norm_squared = source["norm_squared"]
    # Basis vectors and pairwise differences determine a quadratic form.
    assert all(norm_squared(step) == sum(x*x for x in to_steps(step))
               for step in source["STEPS"])
    for left, right in combinations(source["STEPS"], 2):
        vector = tuple(x-y for x, y in zip(left, right, strict=True))
        assert norm_squared(vector) == sum(x*x for x in to_steps(vector))

    surviving = []
    rejected = []
    for bits in source["SPINS"]:
        spin = to_steps(tuple(F(bit, 2) for bit in bits))
        minimum = min(relaxed_gap_minimum(combine(spin, 1, sign), combine(short, 1, sign),
                                         balanced) for sign in (-1, 1))
        if minimum < F("0.054")**2:
            surviving.append(bits)
            assert minimum == 0
        else:
            rejected.append(minimum)
    assert surviving == [(0, 0, 0, 0), (0, 0, 1, 1)] and len(rejected) == 14
    assert min(rejected) == F(1, 8)
    for bits in surviving:
        offset = to_steps(tuple(F(bit, 2) for bit in bits))
        assert all((x-offset[2]*e) % 1 == 0 for x, e in zip(offset, short, strict=True))
    # With two opposite pairs, shortest lifts can be chosen with real sum zero.
    assert all(tuple(sorted(combine(short, 2, sign))) == (-1, -1, 0, 1, 1)
               for sign in (-1, 1))
    print("k=1 masks: 0000, 0011; rejected relaxed squared gaps >= 1/8")
    print("k=2: both scalar gap squares equal 4 dist(z,Z)^2")


def verify_constants(window):
    ball = window["ball"]
    positive, j0 = window["verify_sources_and_weights"]()
    winding, momentum = window["lattice_shells"]()
    assert momentum[0] == 1 and momentum[2] == 20
    split = F(15, 4)
    uv, trace, uv_tail, trace_tail = window["trace_bounds"](split, winding, momentum)
    assert max(uv_tail, trace_tail) < ball("1e-15")
    for gap, ceiling in ((LOW, "-0.99202"), (GAUGE, "-0.01491")):
        # The imported expression is also the one-sided bound when only Q,L have gap >= s.
        delta = window["projected_bound"](positive, uv, trace, split, gap, jensen=False)
        assert j0 + delta < ball(ceiling)
        print(f"Q,L gaps >= {gap}: J < {ceiling}")

    def heat_ceiling(t, s):
        finite = sum(k*(-t*q).exp() for q, k in momentum.items())
        tail = window["gaussian_cube_tail"](t)
        assert tail < ball("1e-90")
        return (t*ball(s)).exp() * (finite + tail)

    # Time t here is the time in the squared eigenfunction bound.
    assert heat_ceiling(arb(3), LOW) < ball("1.053")
    assert 8*LOW/(2-F("1.053")) < F("0.054")**2
    assert 2*LOW/(2-F("1.053")) < F("0.027")**2
    for gap, ceiling, radius in ((LOW, F("1.002126"), LOW_RADIUS),
                                 (GAUGE, F("1.001810"), GAUGE_RADIUS)):
        assert heat_ceiling(arb(6), gap) < ball(ceiling)
        assert 4*gap/(2-ceiling) < F("0.054")**2
        assert gap/(2-ceiling) < radius**2
        print(f"s <= {gap}: B^2 < {float(ceiling):.6f}, phase radius < {float(radius):.6f}")


def arc_segments(q, a, radius):
    width = radius / abs(q)
    for j in range(abs(q)):
        center = ((j-a)/q) % 1
        lo, hi = center-width, center+width
        if lo < 0:
            yield (F(0), hi)
            yield (lo+1, F(1))
        elif hi > 1:
            yield (lo, F(1))
            yield (F(0), hi-1)
        else:
            yield (lo, hi)


def union_length(segments):
    total = right = F(0)
    for lo, hi in sorted(segments):
        total += max(F(0), hi-max(lo, right))
        right = max(right, hi)
    return total


def verify_clocks_and_arcs(source):
    cosines = tuple(1-F(label, 1734) for label in (244, 724, 804))
    assert cosines == tuple(F(n, 867) for n in (745, 505, 465))
    discriminants = tuple(867**2-(867*c)**2 for c in cosines)
    assert discriminants == (196664, 496664, 535464)
    discriminants = tuple(int(d) for d in discriminants)
    assert all((2*c).denominator > 1 for c in cosines)
    assert all(isqrt(a*b)**2 != a*b for a, b in combinations(discriminants, 2))

    fields = {name: charge for name, charge, _ in source["source_fields"]()}
    charges = (fields["Q"], fields["L"])
    assert charges == (1, -3)
    arcs = [list(arc_segments(q, a, GAUGE_RADIUS)) for a in (F(0), F(1, 2))
            for q in charges]
    for start in (0, 2):
        assert union_length(arcs[start]) == union_length(arcs[start+1]) == 2*GAUGE_RADIUS
        assert union_length(arcs[start]+arcs[start+1]) == F(699, 12500)
    assert union_length(sum(arcs, [])) == F(699, 6250)
    print("source clocks: (244,724,804), d=x-y; Q,L charges: (1,-3)")
    print("Haar necessary arcs: 699/12500 per surviving spin; 699/6250 for either")
    print("Haar excluded: 11801/12500 per surviving spin; 5551/6250 for both")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    window = run_path(str(HERE / f"{WINDOW}.py"))
    source = run_path(str(HERE / f"{COLLISION}.py"))
    verify_constants(window)
    verify_spin_masks(source)
    verify_clocks_and_arcs(source)


if __name__ == "__main__":
    main()
