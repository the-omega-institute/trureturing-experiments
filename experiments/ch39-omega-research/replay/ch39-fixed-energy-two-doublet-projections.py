"""Certify an angular exclusion from two fixed-energy gauge projections."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
COVER = (
    1091, 1390, 895, 3596, 3020, 3021, 2460, 3597, 1916, 3022, 1917,
    1702, 3599, 2239, 3948, 3365, 3366, 2240, 3950, 991, 3367, 992, 527,
)


def check_projections(source, weights, mu, target):
    for numerators, factors in (
        ((-5, 3, 2), (2, -1, 0, 0, -1)),
        ((5, 9, -14), (0, -1, -2, 2, 1)),
    ):
        projection = tuple(Fraction(v, 8) for v in numerators)
        assert sum(projection) == 0
        for name, factor in zip(("Q", "U", "D", "L", "E"), factors, strict=True):
            assert 2 * source["dot"](projection, weights[name]) == factor
        boundary = tuple(4 * arb.pi() / arb(g)**2 for g in source["GAUGE_INPUT"])
        elapsed = (mu / source["MU0"]).log()
        sm = [a - arb(str(b)) * elapsed / (2 * arb.pi())
              for a, b in zip(boundary, source["SM"], strict=True)]
        value = 2 * arb.pi() * sum(arb(str(v)) * a for v, a in zip(projection, sm, strict=True))
        assert value.overlaps(target)


def check_angular_bound():
    mass = run_path(str(HERE / "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses.py"))
    source = run_path(str(HERE / (mass["MOVING"] + ".py")))
    window = run_path(str(HERE / (mass["WINDOW"] + ".py")))
    weights, mu, a, target = mass["crossing_inputs"](source)
    check_projections(source, weights, mu, target)
    _, shell = window["lattice_shells"]()

    def theta(time):
        t = arb(time)
        return sum(n * (-t * k).exp() for k, n in shell.items()) + window["gaussian_cube_tail"](t)

    theta6 = theta(6)
    g = arb("0.999") * arb("0.00075")**2
    assert (6 * g).exp() * theta6 < arb("1.001")
    assert (2 - (3 * arb("0.1")).exp() * theta(3)) * arb("0.4955")**2 > arb("0.1")
    assert 4 * theta6 < arb("4.001") and a > 891

    def exposure_cap(gap):
        return arb("4.001") / 2 * (6 * gap).exp() * (891 * gap).expint(1)

    doublet = exposure_cap(g)
    singlet = exposure_cap(arb("0.1"))
    assert doublet < arb("14.04920") and singlet < arb("1e-38")
    bound_q = (target - doublet) / (2 * arb.pi() * arb("5/8"))
    bound_l = (target - doublet - singlet / 2) / (2 * arb.pi() * arb("7/4"))
    assert bound_q > arb("0.0565") and bound_l > arb("0.02021")
    print("lower bounds on spread outside the two arcs:", bound_q, bound_l)


def check_prefix():
    slope = ((1 - arb(724) / 1734).acos() - (1 - arb(804) / 1734).acos()) / (2 * arb.pi())
    radius = arb("0.00025")
    remaining = []
    cover_distances = {}
    zeros = acb.zeta_zeros(1, 4096)
    assert len(zeros) == 4096
    for n, zero in enumerate(zeros, 1):
        phase = slope * zero.imag
        distance = abs(phase - phase.floor() - arb(1) / 2)
        if distance < radius:
            remaining.append(n)
        else:
            assert distance > radius, n
        if n in COVER:
            cover_distances[n] = distance
    assert remaining == [12, 1090] and len(cover_distances) == len(COVER) == 23
    best = cover_distances[3366]
    assert arb("0.00028651") < best < arb("0.00028652")
    assert all(distance > best for n, distance in cover_distances.items() if n != 3366)
    print("pass angular cut in first 4096:", remaining)
    print("closest to half a turn in the 23-element cover: 3366", best)


if __name__ == "__main__":
    ctx.prec, ctx.threads = 160, 1
    check_angular_bound()
    check_prefix()
