"""Recompute the transverse box bound and exact synthetic flip counts."""

from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from flint import acb, arb, ctx


CATALOG = Path(__file__).with_name("ch39-prime-two-zero-heights.u96be")
CATALOG_SHA256 = "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"


def certify_height(data, index):
    offset = 12 * (index - 1)
    code = int.from_bytes(data[offset:offset + 12], "big")
    left = arb(2 * code - 1) / 2**81
    right = arb(2 * code + 1) / 2**81
    assert left.zeta_nzeros().unique_fmpz() == index - 1
    assert right.zeta_nzeros().unique_fmpz() == index

    def hardy(t):
        theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
        value = acb(0, theta).exp() * acb(arb(1) / 2, t).zeta()
        assert value.imag.contains(0)
        return value.real

    assert hardy(left) * hardy(right) < 0
    return left.union(right)


def theta(index):
    return (1 - arb(index) / 1734).acos()


def verify_box_geometry():
    data = CATALOG.read_bytes()
    assert len(data) == 72152 * 12
    assert sha256(data).hexdigest() == CATALOG_SHA256
    left, right = (certify_height(data, n) for n in (48067, 48068))
    assert left < right
    period = 2 * arb.pi()
    a, b = (theta(n) - theta(244) for n in (724, 804))
    assert a > 0 and b > 0
    radius = arb(3) / 500
    first = (a * left - 2561 * period, b * left - 2907 * period)
    last = (a * right - 2561 * period, b * right - 2907 * period)
    # Both swept boxes and their mirrors lie in the same unwrapped chart.
    assert all(abs(z) + radius < arb.pi() for z in (*first, *last))
    # The normal coordinate is constant on each lifted flow line.
    transverse_center = a * first[1] - b * first[0]
    half_width = radius * (a + b)
    assert transverse_center < -half_width
    gap = 2 * (-transverse_center - half_width)
    # Two transverse strips, each with two crossings on almost every line.
    lower_bound = 8 * half_width / period**2
    assert gap > arb("0.00924")
    assert lower_bound > arb("0.00106982110")
    print("catalog SHA-256", CATALOG_SHA256)
    print("certified consecutive gap", (right - left).str(18))
    print("disjoint transverse projections, gap", gap.str(18))
    print("certified flux lower bound operand", lower_bound.str(18))


def verify_exact_samples(blocks, scheduled_hits):
    # Time is in units of one turn of the first clock.
    samples = [Fraction(-1, 8)]
    for block in range(blocks):
        subdivisions = 2 * ((block + 2).bit_length() + 2)
        midpoints = [
            block + Fraction(2 * j + 1, 2 * subdivisions)
            for j in range(subdivisions)
        ]
        if block in scheduled_hits:
            midpoints[0] = Fraction(block)
        samples.extend(midpoints)
    samples.append(blocks + Fraction(1, 8))
    assert all(left < right for left, right in pairwise(samples))
    turn_fractions = [t % 1 for t in samples]
    seam = [f == 0 for f in turn_fractions]
    strip = [Fraction(1, 4) <= f <= Fraction(3, 4) for f in turn_fractions]
    labels = {
        "curve_only": seam,
        "crack": [not hit for hit in seam],
        "open_strip": [Fraction(1, 4) < f < Fraction(3, 4) for f in turn_fractions],
        "closed_strip": strip,
        "closed_strip_with_curve": [inside or hit for inside, hit in zip(strip, seam)],
    }
    flips = {
        name: sum(left != right for left, right in pairwise(values))
        for name, values in labels.items()
    }
    hits = len(scheduled_hits)
    assert sum(seam) == hits
    assert flips == {
        "curve_only": 2 * hits,
        "crack": 2 * hits,
        "open_strip": 2 * blocks,
        "closed_strip": 2 * blocks,
        "closed_strip_with_curve": 2 * blocks + 2 * hits,
    }
    print("synthetic turns, samples, exact hits, flips", blocks, len(samples), hits, flips)


def main():
    ctx.prec = 192
    verify_box_geometry()
    verify_exact_samples(128, set())
    verify_exact_samples(128, set(range(128)))
    verify_exact_samples(128, set(range(0, 128, 3)))


if __name__ == "__main__":
    main()
