"""Arb endpoint and heat-tail checks for the fixed periodic scalar angle band."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
FAMILY = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
MODEL = "ch39-periodic-scalars-zero-wilson-crossing.py"
SOURCES = {
    FAMILY: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    MODEL: "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-periodic-scalars-actual-zero-angle-tolerance.py":
        "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.md":
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def main():
    ctx.prec, ctx.threads = 256, 1
    for name, expected in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == expected,
                f"source digest mismatch: {name}")
    family = run_path(str(HERE / FAMILY))
    model = run_path(str(HERE / MODEL))
    exact, indices = family["exact"], family["gauge_indices"]
    flat_tail = model["flat_tail"]
    rows, copies = family["FAMILY"], family["COPIES"]
    mu0, kk, mass_f = (family[key] for key in ("MATCHING_INPUT", "KK", "MASS"))
    require((mu0, kk, mass_f, copies) == (10**3, 2 * 10**16, 10**9, 9),
            "fixed input constants")
    charges = tuple(abs(row[0]) for row in rows)
    require(charges == (1, 4, 2, 3, 6), "fixed family charges")
    traces = tuple(indices(*row) for row in rows)
    dirac = tuple(tuple(Fraction(4, 3) * t for t in row) for row in traces)
    scalar = tuple(tuple(Fraction(copies, 3) * t for t in row) for row in traces)
    h = tuple(Fraction(8, 3) * t for t in indices(3, 1, 2))
    require(tuple(map(sum, zip(*dirac))) == (Fraction(8, 3),) * 3, "Dirac column sums")
    require(tuple(map(sum, zip(*scalar))) == (6, 6, 6), "scalar column sums")
    require(tuple(row[1] - row[2] for row in dirac) ==
            (Fraction(2, 3), Fraction(-2, 3), Fraction(-2, 3), Fraction(2, 3), 0),
            "weak minus color Dirac coefficients")
    require(tuple(row[1] - row[2] for row in scalar) ==
            tuple(Fraction(9, 6) * sign for sign in (1, -1, -1, 1, 0)),
            "weak minus color heavy scalar coefficients")
    require(h == (Fraction(4, 5), Fraction(8, 6), 0), "weak doublet coefficients")
    require(h[0] - h[1] + Fraction(2, 5) * h[1] == 0, "mass elimination")
    two_pi = 2 * arb.pi()
    a1, a2, a3 = (2 * two_pi / arb(g)**2 for g in (".467453", ".63811", "1.0583"))
    ell = two_pi * (a1 - a2 + exact(Fraction(2, 5)) * (a2 - a3)) / exact(Fraction(44, 5))
    mu = mu0 * ell.exp()
    a, c = (kk / mu)**2, arb(kk // mu0)**2
    require(159885 < a < 159886 and c == 4 * 10**26 and 0 < ell < 25, "finite window")
    target = (two_pi * (a2 - a3) - exact(Fraction(23, 6)) * ell) / exact(h[1])

    def main_mode(sigma):
        return ((a * sigma).expint(1) - (c * sigma).expint(1)) / 2

    def zero_exposure(mass):
        return main_mode((mass / kk)**2) + arb(0).union(ell * flat_tail(a))

    lo, hi = arb("13673.79465"), arb("13673.79467")
    require(zero_exposure(lo) > target > zero_exposure(hi), "published mass bracket")
    s_h, s_f = (lo.union(hi) / kk)**2, (arb(mass_f) / kk)**2
    print("a =", a.str(20), "c =", c.str(10))
    print("verified fixed root bracket 13673.79465 < m_H < 13673.79467 GeV")

    def loss(sigma, q, radius):
        return main_mode(sigma) - main_mode(sigma + 2 * (q * radius)**2)

    def tails(radius, max_charge):
        displacement = 6 * arb(2).sqrt() * radius
        gap_root = arb(".12").sqrt() - max_charge * arb(2).sqrt() * radius
        require(displacement < 1 and gap_root > 0, "uniform norm bounds")
        scalar_tail = ell * flat_tail(a * (1 - displacement)**2)
        gap = gap_root**2
        dirac_exposure = 2 * (1 + flat_tail(arb(5))) * (-(a - 5) * gap).exp() / (a * gap)
        return scalar_tail, gap, dirac_exposure

    tail, gap, exposure = tails(exact(Fraction(1, 32)), 6)
    require(gap > arb(".00660") and exposure < arb("1e-461")
            and tail < arb("1e-37492"), "tails at radius 1/32")
    weights = scalar + (h,)
    columns = tuple(zip(*weights))
    pair_weight = max(sum(column) + sum(other) for i, column in enumerate(columns)
                      for other in columns[i+1:])
    pair_error = (exact(pair_weight) * tail + exact(Fraction(8, 3)) * exposure) / two_pi
    require(pair_error < arb("1e-461"), "uniform pair error")
    print("radius 1/32: Gram bound =", gap.str(12), "pair error < 1e-461")

    inner = arb("1.55e-14")
    losses = tuple(loss(s_f, q, inner) for q in charges) + (loss(s_h, 3, inner),)
    end_shifts = tuple(sum(exact(b) * value for b, value in zip(column, losses, strict=True))
                       / two_pi for column in columns)
    require(all(shift + pair_error < arb(".00097712") for shift in end_shifts), "inner spread")
    print("|d| <= 1.55e-14: spread < .00097712")

    split, outer = arb("1e-12"), arb("1.60e-14")
    h_small, h_large = loss(s_h, 3, outer), loss(s_h, 3, split)
    require(h_small > arb(".0049049") and h_large > arb("1.83825"), "light exposure endpoints")
    t = 2 * split**2
    heavy_near = exact(Fraction(9, 12)) * (
        ((s_f + 16*t) / (s_f + 9*t)).log() + ((s_f + 4*t) / (s_f + t)).log()
    ) / two_pi
    heavy_wide = exact(Fraction(9, 6)) * exact(Fraction(8, 3)).log() / two_pi
    require(heavy_near < arb("9.55e-10"), "finite mass heavy discount")
    small_floor = exact(h[1]) * h_small / two_pi - heavy_near
    large_floor = exact(h[1]) * h_large / two_pi - heavy_wide
    require(small_floor - pair_error > arb(".0010408"), "inner exclusion band")
    require(large_floor - pair_error > arb(".1559"), "outer exclusion band")
    print("H losses at 1.60e-14 and 1e-12:", h_small.str(14), h_large.str(14))
    print("heavy discount for |d| <= 1e-12:", heavy_near.str(16))
    print("1.60e-14 <= |d| <= 1e-12: A2-A3 > .0010408")

    extended = exact(Fraction(2, 25))
    wide_tail, wide_gap, ql_exposure = tails(extended, 3)
    require(wide_gap > arb("4.8984e-5") and wide_tail < arb("1e-7160")
            and ql_exposure < arb(".000107"), "extended tails")
    # Only Q and L can lower A2-A3. The U and D terms have the opposite sign.
    wide_error = (exact(pair_weight) * wide_tail + exact(Fraction(4, 3)) * ql_exposure) / two_pi
    require(large_floor - wide_error > arb(".1559"), "extended exclusion band")
    print("1e-12 <= |d| <= 2/25: A2-A3 > .1559")
    print("extended lower-bound calculation:", (large_floor - wide_error).str(12))


if __name__ == "__main__":
    main()
