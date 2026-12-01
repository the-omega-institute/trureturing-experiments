#!/usr/bin/env python3
"""Interval certificate for uniform curved SU(2) Dirac-window exclusion."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-instantonic-collision-twist-spectrum.md":
        "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    "ch39-instantonic-collision-twist-spectrum.py":
        "bb4d3b5bbe69069643aa52f867a647919edae99a1e028051265355424b25c739",
    "ch39-cyclic-serre-integer-phase-bubbling.md":
        "b740378480da9a87d731b8f20257524b68c6e1cf99b6c32035fe8bb95b7c418b",
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
CUBE = 8
SM_BETA = (F(41, 10), -F(19, 6), -F(7))
G = (F("0.467453"), F("0.63811"), F("1.0583"))


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def verify_sources_and_weights():
    for name, digest in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    source = run_path(str(HERE / "ch39-instantonic-collision-twist-spectrum.py"))
    source["check_fixed_characters"]()
    fields = source["source_fields"]()
    assert tuple((name, charge) for name, charge, _ in fields) == (
        ("Q", 1), ("U", -4), ("D", 2), ("L", -3), ("E", 6), ("N", 0)
    )
    endpoint = min(source["spin_minimum"](1, bits, True) for bits in source["SPINS"])
    assert endpoint == F(7, 40) > F(1, 8)
    print("Actual endpoint charged gap =", endpoint)
    weights = []
    b12, b23 = SM_BETA[0] - SM_BETA[1], SM_BETA[1] - SM_BETA[2]
    for (_, charge, _), color, weak in zip(
        fields[:5], (3, 3, 3, 1, 1), (2, 1, 1, 2, 1), strict=True
    ):
        index = (
            F(charge**2 * color * weak, 60),
            F(color, 2) if weak == 2 else F(0),
            F(weak, 2) if color == 3 else F(0),
        )
        b1, b2, b3 = (F(4, 3) * value for value in index)
        weights.append(b23 * (b1 - b2) - b12 * (b2 - b3))
    assert tuple(weights) == (-12, F(134, 15), F(88, 15), -F(88, 15), F(46, 15))
    assert sum(weights) == 0
    positive = sum(weight for weight in weights if weight > 0)
    assert positive == F(268, 15)
    a1, a2, a3 = (4 * arb.pi() / ball(g**2) for g in G)
    j0 = ball(b23) * (a1 - a2) - ball(b12) * (a2 - a3)
    return positive, j0


def lattice_shells():
    winding, momentum = Counter(), Counter()
    for v in product(range(-CUBE, CUBE + 1), repeat=4):
        squared = sum(x*x for x in v)
        total = sum(v)
        if squared:
            numerator = 5*squared - total**2
            # 5 Q(v) is the sum of squared differences among (v, 0).
            assert numerator >= 4
            winding[numerator] += 1
        momentum[squared + total**2] += 1
    assert min(winding) == 4 and winding[4] == 10
    assert min(q for q in momentum if q) == 2
    return winding, momentum


def gaussian_cube_tail(rate):
    # At max |v_i|=k, there are 64 k^3 + 16 k <= 80 k^3 points.
    # Bound successive 80 k^3 exp(-rate k^2) by a geometric series.
    k = CUBE + 1
    ratio = ball(F(k + 1, k)**3) * (-rate * (2*k + 1)).exp()
    assert 0 < ratio < 1
    return 80*k**3 * (-rate*k**2).exp() / (1 - ratio)


def trace_bounds(split, winding, momentum):
    t = ball(split)
    pi = arb.pi()
    scale = 4*pi**2 / arb(5).sqrt()
    short = arb(0)
    for numerator, multiplicity in sorted(winding.items()):
        c = pi**2 * numerator / 5
        short += multiplicity * (1+c/t) * (-c/t).exp() / c**2
    short *= scale
    # Outside the cube Q(v) >= |v|^2/5 >= k^2/5.
    c0 = pi**2 * (CUBE + 1)**2 / 5
    short_tail = scale * (1+c0/t) / c0**2 * gaussian_cube_tail(pi**2/(5*t))
    k_trace = 4 * sum(multiplicity * (-t*q).exp()
                      for q, multiplicity in sorted(momentum.items()))
    k_tail = 4 * gaussian_cube_tail(t)
    return short.union(short + short_tail), k_trace.union(k_trace + k_tail), short_tail, k_tail


def certify(name, value, lower, upper):
    assert ball(lower) < value < ball(upper), (name, value)
    print(f"{name} in ({lower}, {upper})")


def projected_bound(positive, short, k_trace, split, gap, *, jensen):
    x = ball(split * gap)
    long_factor = (1+1/x).log() if jensen else x.exp() * x.expint(1)
    return ball(positive) * (2*short + k_trace*long_factor) / (4*arb.pi())


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads, ctx.prec = 1, 192
    positive, j0 = verify_sources_and_weights()
    certify("J0", j0, "-40.581901", "-40.581900")
    winding, momentum = lattice_shells()
    for split, gap, use_jensen, short_interval, trace_interval, bound_interval in (
        (F(2), F(1, 8), True, ("0.317624", "0.317625"),
         ("5.507009", "5.507010"), ("13.50472", "13.50474")),
        (F(3), F(1, 8), False, ("0.991543", "0.991544"),
         ("4.199041", "4.199042"), ("9.30131", "9.30132")),
        (F(15, 4), F(1, 3000), False, ("1.554606", "1.554608"),
         ("4.044283", "4.044284"), ("39.58987", "39.58988")),
    ):
        short, k_trace, short_tail, k_tail = trace_bounds(split, winding, momentum)
        assert short_tail < ball("1e-15")
        assert k_tail < ball("1e-15")
        print(f"T={split}, gap={gap}, method={'Jensen' if use_jensen else 'E1'}")
        certify("  short integral bound", short, *short_interval)
        certify("  K(T) bound", k_trace, *trace_interval)
        print("  each omitted tail < 1e-15")
        bound = projected_bound(positive, short, k_trace, split, gap, jensen=use_jensen)
        certify("  |Delta J| bound", bound, *bound_interval)
        if split == 2:
            assert bound < -j0/3
            assert j0 + bound < ball("-27.07716")
        elif split == 3:
            assert bound < -j0 * ball(F(23, 100))
            assert j0 + bound < ball("-31.28058")
        else:
            assert j0 + bound < ball("-0.99202")
    print("Verified: J < -27.07716 (T=2); J < -31.28058 (T=3); J < -0.99202 (gap=1/3000).")


if __name__ == "__main__":
    main()
