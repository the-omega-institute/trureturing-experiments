#!/usr/bin/env python3
"""Replay the finite proper-time exclusions at the two surviving ordinals."""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
MASS = "ch39-fixed-scale-crossing-predicts-four-light-dirac-masses"
COVER = "ch39-actual-ordinal-cover-of-unknown-fixed-scale-phase"
CHARACTERS = "ch39-cyclic-serre-family-characters-and-ckm"
HASHES = {
    MASS + ".md": "7a7694eaf8102367156ae71a6333667d2ff992c93427ba429a7a32387259a6d6",
    MASS + ".py": "227d026a2e0e02a5aaa51a8610a805561ce258a398da1b54c03d2612068f4dac",
    COVER + ".md": "90c4b6298690ec037ad9e2c1d62095525972503e83607afe883f635a9c139706",
    COVER + ".py": "54a1d10d0a8cae1504b68dfe2555c950f2e03a3ec14bf48196814b87a80b155d",
    CHARACTERS + ".md": "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
}
ORDINALS = (12, 1090)


def load(name):
    return run_path(str(HERE / (name + ".py")))


def cyclic_product(left, right):
    return tuple(sum(left[j] * right[(i - j) % 5] for j in range(5)) for i in range(5))


def fixed_fiber_characters():
    """Apply the exact C5 index and holomorphic Lefschetz constraints."""
    possible = []
    for pairs in range(2):
        for weight_one in range(pairs + 1):
            weight_two = pairs - weight_one
            trivial = 3 - 2 * pairs
            n0 = 1 + weight_one - weight_two
            difference = 2 * trivial - pairs
            n1, remainder = divmod(5 - n0 + difference, 2)
            n2 = 5 - n0 - n1
            if remainder == 0 and min(n0, n1, n2) >= 0:
                possible.append((0,) * n0 + (1,) * n1 + (2,) * n2)
    assert set(possible) == {(0, 0, 1, 1, 2), (1, 1, 1, 2, 2)}

    # In Z[z]/(z^5-1), D*(25/D) represents 25 modulo Phi_5(z).
    denominator = (1, 1, -1, 0, -1)
    inverse_numerator = cyclic_product((4, 0, 1, 2, 3), (4, 1, 3, 0, 2))
    product = cyclic_product(denominator, inverse_numerator)
    assert product[0] - 25 == product[1] == product[2] == product[3] == product[4]

    for pattern in possible:
        assignments = sorted(set(permutations(pattern)))
        witness_counts = []
        for types in assignments:
            witnesses = 0
            for translation in range(5):
                numerator = [0] * 5
                for point, weight in enumerate(types):
                    for sign in (-1, 1):
                        numerator[(3 * (point + translation)**2 + sign * weight) % 5] += 1
                raw = cyclic_product(numerator, inverse_numerator)
                shift, remainder = divmod(-25 - sum(raw), 5)
                assert remainder == 0
                euler = tuple(Fraction(coeff + shift, 25) for coeff in raw)
                assert sum(euler) == -1 and all(c.denominator == 1 for c in euler)
                witnesses += any(euler[i] > 0 for i in (0, 2, 4))
            assert witnesses, types
            witness_counts.append(witnesses)
        print(f"C5 fixed fibers {pattern}: {len(assignments)} assignments, "
              f"each with at least {min(witness_counts)} detecting L_s")


def ordinal_clocks(cover):
    end = cover["LAST"]
    zeros = acb.zeta_zeros(1, end)
    assert len(zeros) == end
    prefix = load(cover["PREFIX"])
    rows, _, _ = cover["read_sites"](prefix, zeros)
    guards = cover["check_ordinals"](prefix, zeros, rows, ORDINALS)
    scale = cover["SCALE"]
    cutoff = scale // 4000
    candidates = [row["n"] for row in rows if cover["site"](row["n"], row).h_lo <= cutoff]
    assert candidates == list(ORDINALS)
    stability = cover["stable_sites"](rows, ORDINALS)
    print(f"prefix 1..{end}, h < 0.00025: {candidates}")
    for guard, stable in zip(guards, stability, strict=True):
        n = guard["n"]
        assert n == stable["n"]
        row = rows[n - 1]
        height = guard["height_lower_tick"]
        height_scale = cover["HEIGHT_SCALE"]
        gamma = (arb(height) / height_scale).union(arb(height + 1) / height_scale)
        x, d = ((arb(lo) / scale).union(arb(hi) / scale) for lo, hi in (row["x"], row["d"]))
        h = abs(d - arb(1) / 2)
        lower = arb("0.00018189396" if n == 12 else "0.0000745384")
        assert lower < h < arb("0.00025")
        y = x - d
        assert y > 0 and y < 1
        print(f"#{n}: gamma {gamma.str(32)}, x {x.str(32)}, y {y.str(32)}, d {d.str(32)}")
        print(f"  counts {guard['full_strip_counts']}, Hardy signs {guard['hardy_signs']}, "
              f"min |theta| > {stable['smallest_lower_tick']}/10^36")


def spectral_constants(mass, a, target, weights):
    unit = Fraction(1, 8)

    def dot(k, field):
        return sum(x * y for x, y in zip(k, weights[field], strict=True))

    q = tuple(unit * x for x in (-5, 3, 2))
    ell = tuple(unit * x for x in (5, 9, -14))
    difference = tuple(x - y for x, y in zip(q, ell, strict=True))
    assert [dot(q, field) for field in weights] == [1, -unit * 4, 0, 0, -unit * 4]
    assert [dot(ell, field) for field in weights] == [0, -unit * 4, -1, 1, unit * 4]
    assert [dot(difference, field) for field in weights] == [1, 0, 1, -1, -1]
    assert [dot((0, 1, -1), field) for field in weights] == [Fraction(2, 3),
        -Fraction(2, 3), -Fraction(2, 3), Fraction(2, 3), 0]
    for covector, norm in ((q, Fraction(5, 8)), (ell, Fraction(7, 4)), (difference, 2)):
        assert sum(covector) == 0 and sum(v for v in covector if v > 0) == norm

    window = load(mass["WINDOW"])
    _, momentum = window["lattice_shells"]()

    def theta(rate):
        rate = arb(rate)
        return sum(count * (-rate * q).exp() for q, count in momentum.items()) + (
            window["gaussian_cube_tail"](rate)
        )

    def trace_exposure(gap, time):
        return 2 * theta(time) * (time * gap).exp() * (a * gap).expint(1)

    sbar = arb("1.3e-6")
    hbar = arb("0.00025")
    pi = arb.pi()
    even = arb("1e-44")
    assert 4 * theta(5) < arb("4.1")

    # Near the e/2 role, uniform even-tower suppression after the mass triangle inequality.
    assert arb("0.12").sqrt() - 6 * arb(2).sqrt() * arb("0.001") > arb("0.11").sqrt()
    assert trace_exposure(arb("0.11"), 5) < even
    assert trace_exposure(arb("1.49"), 5) < arb("1e-500")

    # Global gate for the standard spread cap, and local bootstrap for #12.
    spread = arb("0.0203")
    for cap, q_gap in ((spread, arb("5.3e-7")), (arb("0.09"), arb("6e-7"))):
        assert trace_exposure(q_gap, 6) < target - 2 * pi * arb("5/8") * cap
        assert (q_gap.sqrt() + arb(2).sqrt() * hbar)**2 < sbar

    def gram_radius(s):
        return (s / (2 - (6 * s).exp() * theta(6))).sqrt()

    assert gram_radius(arb("5.3e-7")) < arb("0.001")
    l_gap = arb("5.62e-7")
    assert trace_exposure(l_gap, 6) < target - even / 2 - 2 * pi * arb("7/4") * spread
    assert gram_radius(l_gap) / 3 < hbar
    assert (-7 * sbar).exp() + (-7 * arb("1.5")).exp() > theta(7)
    assert (arb("1.5").sqrt() - 3 * arb(2).sqrt() * hbar)**2 > arb("1.49")
    assert (1 - arb("1.45").sqrt() / 2) > arb("0.39")
    assert arb("1.45") / arb("0.49") < 3
    assert (6 * sbar).exp() * theta(6) < arb("1.001")

    # Magnetic line gap and uniform norm of the holomorphic map E -> L_s.
    f1 = 2 * (4 * pi / 5).sin()
    f2 = 2 * (2 * pi / 5).sin()
    assert (f1 + f2) / (2 * pi) < arb("0.5")
    assert arb(1).exp() * theta(2) < 4
    assert f1 / pi > arb("0.36") and f2 / pi > arb("0.36")
    assert arb("0.36") * (1 - 4 * arb("0.001")) > 8 * sbar
    # The Fourier weight of e on k=1 is (5-sqrt(5))/10.
    fraction = 4 * (pi / 5).sin()**2 / 5
    assert abs(fraction - (5 - arb(5).sqrt()) / 10) < arb("1e-70")
    assert 2 * fraction < arb("0.553")
    assert 2 * (1 - fraction) < arb("1.45")
    print("global gate h < 0.00025 under spread <= 0.0203")
    print("untwisted s < 1.3e-6, next scalar level > 1.5, nu^2/(s*|e|^2) < 0.553")
    return even, sbar, hbar


def compare_exposures(mass, source, mu, a, target, even, sbar, hbar):
    def reference_weight(s):
        return 4 * source["proper_weight"](mu, mass["KK"] * s.sqrt())

    s0lo, s0hi = arb("5.01785655e-7"), arb("5.01785656e-7")
    assert reference_weight(s0lo) > target > reference_weight(s0hi)
    max_r = 2 * hbar**2
    eps = arb("0.00001")
    assert 3 * min(sbar, 9 * max_r) / arb("0.39") < eps
    assert -2 * (1 - eps).log() < arb("0.000021")
    assert arb("0.39") * (1 - eps) > arb("0.38")
    assert (1 + arb("1.45").sqrt() / 2) * (sbar + 9 * max_r) < 1
    infrared = arb("1e-100")
    b = arb(4 * 10**26)
    h_min = arb("0.0000745384")
    assert 2 * (b * arb("0.38") * 2 * h_min**2).expint(1) < infrared
    assert 2 * (b * s0lo).expint(1) < infrared
    assert 2 * a * (sbar + max_r) + arb("0.000021") + 2 * infrared < arb("0.0026")

    # D1 grows with s and R when b^2/(s*|e|^2) is replaced by its ceiling.
    # Lower R/s to rlo/s_cap first. At that ratio (< 1/3), raising beta lowers D3/D1.
    beta = arb("0.553")
    coefficient = 2 - beta
    pi = arb.pi()
    q_split = arb("0.026")

    def certify(label, hlo, hhi, spread, q_floor, s_cap, allowed, reported):
        rlo, rhi = 2 * arb(hlo)**2, 2 * arb(hhi)**2
        s_cap = arb(s_cap)
        assert (s_cap + rlo)**2 - beta * s_cap * rlo > (
            s0hi**2 * (arb("0.0026") - q_floor).exp()
        ), label
        x = rlo / s_cap
        assert x < arb(1) / 3
        lower = ((1 + 9 * coefficient * x + 81 * x**2)
                 / (1 + coefficient * x + x**2)).log()
        lower -= 2 * a * (s_cap + 9 * rhi) + arb("0.000021") + 2 * infrared
        assert lower > arb(reported) > allowed, (label, lower, allowed)
        print(f"{label}: spread cap {spread.str(4, radius=False)}, delta > {reported}, "
              f"contradicts delta <= {allowed.str(10)}")

    spread = arb("0.0203")
    q_floor = -2 * pi * arb("5/8") * spread
    small_q = 2 * q_split + 3 * pi * spread
    any_q = 4 * pi * spread + even
    certify("near band, q <= 0.026", "0.0000745384", "0.0001",
            spread, q_floor, "5.16e-7", small_q, "0.2437")
    certify("near band, q > 0.026", "0.0000745384", "0.0001",
            spread, q_split, "4.89e-7", any_q, "0.2568")
    certify("outer band", "0.0001", "0.00025",
            spread, q_floor, "5.16e-7", any_q, "0.42")
    spread = arb("0.09")
    certify("#12", "0.00018189396", "0.00025",
            spread, -2 * pi * arb("5/8") * spread, "5.50e-7",
            4 * pi * spread + even, "1.14")


def main():
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    ctx.prec, ctx.threads = 256, 1
    cover = load(COVER)
    cover["verify_sources"](HASHES | cover["SOURCES"])
    mass = load(MASS)
    cover["verify_sources"](mass["SOURCES"])
    source = load(mass["MOVING"])
    weights, mu, a, target = mass["crossing_inputs"](source)
    mass["check_gram_gaps"]()
    mass["heat_bounds"](load(mass["WINDOW"]), a, target)
    fixed_fiber_characters()
    even, sbar, hbar = spectral_constants(mass, a, target, weights)
    compare_exposures(mass, source, mu, a, target, even, sbar, hbar)
    ordinal_clocks(cover)
    print("certified inverse-coupling spread: #12 > 0.09, #1090 > 0.0203")


if __name__ == "__main__":
    main()
