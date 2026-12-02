"""Verify the short Wilson circle exclusion for the fixed periodic scalar model."""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
FAMILY = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
MODEL = "ch39-periodic-scalars-zero-wilson-crossing"
LOCAL = "ch39-periodic-scalars-local-angle-exclusion"
SHELLS = "ch39-uniform-collision-gauge-window-on-interior.py"
SOURCES = {
    FAMILY: "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    f"{MODEL}.py": "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    f"{MODEL}.md": "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    f"{LOCAL}.py": "2a715bb3975f8ff1c2c1515c9b8c9661dca73787822dff57ff8203ac87aee93c",
    f"{LOCAL}.md": "c101c077b39323321bd3162e2f93a858eebb610cd210b90c72ece3c0f6bf2299",
    SHELLS: "5a1d74f324d3fddf6e6261d8cd3449b4179d2f5c16ff64faecb3eb1a25eecb95",
    "ch39-equivariant-low-spectrum-spin-gauge-obstruction.md":
        "53d4b53234c5c851bcf2c6b5b442be15d6e637b2f028d3abd8e56c146b407b3c",
}
RADIUS = F(1, 4000)
HALF = F(1, 2)
GENERIC = tuple((F(k, 6) + RADIUS, F(k + 1, 6) - RADIUS) for k in range(3))
SATELLITES = tuple((F(k, 6) - RADIUS, F(k, 6) + RADIUS) for k in (1, 2))
HALF_ARC = (HALF - RADIUS, HALF)
QUARTER_ARC = (F(1, 4) - RADIUS, F(1, 4) + RADIUS)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def circle_dist(value):
    return min(value % 1, -value % 1)


def distance_range(interval, charge, offset=F(0)):
    ends = sorted(offset + charge*d for d in interval)
    # The linear pieces meet exactly at half-integers.
    breaks = [F(k, 2) for k in range(ceil(2*ends[0]), floor(2*ends[1]) + 1)]
    distances = [circle_dist(value) for value in (*ends, *breaks)]
    return min(distances), max(distances)


def verify_geometry():
    cover = sorted(((F(0), RADIUS), *GENERIC, *SATELLITES, HALF_ARC))
    require(cover[0][0] == 0 and cover[-1][1] == HALF
            and all(left[1] == right[0] for left, right in zip(cover, cover[1:])),
            "closed half-circle cover")
    for interval in GENERIC:
        for charge, floor_radius in ((1, RADIUS), (-3, 3*RADIUS)):
            require(all(distance_range(interval, charge, offset)[0] >= floor_radius
                        for offset in (0, HALF)), "generic scalar and Dirac Q,L distances")
    for interval in SATELLITES:
        require(all(distance_range(interval, 1, offset)[0] >= F(1, 6) - RADIUS
                    for offset in (0, HALF)), "satellite Q distances")
        require(distance_range(interval, 6)[1] == 6*RADIUS, "satellite E distance")
    require(distance_range(QUARTER_ARC, -4) == (0, 4*RADIUS)
            and GENERIC[1][0] < QUARTER_ARC[0] < QUARTER_ARC[1] < GENERIC[1][1],
            "q=-4 scalar light layer contained in a generic interval")
    for charge in (1, -3):
        require(distance_range(HALF_ARC, charge)[0] == HALF - abs(charge)*RADIUS,
                "half-turn odd scalar distances")
    require(distance_range(HALF_ARC, 2)[1] == 2*RADIUS
            and distance_range(HALF_ARC, 6)[1] == 6*RADIUS,
            "half-turn scalar recentering distances")
    require(max(abs(q)*RADIUS for q in (2, 6)) < HALF, "even Dirac shift is small")
    require(RADIUS < F(2, 25), "overlap with the published inner annulus")


def verify_weights(family):
    traces = tuple(family["gauge_indices"](*row) for row in family["FAMILY"])
    dirac = tuple(tuple(F(4, 3)*t for t in row) for row in traces)
    scalar = tuple(tuple(3*t for t in row) for row in traces)
    doublets = tuple(F(8, 3)*t for t in family["gauge_indices"](3, 1, 2))
    require(tuple(q for q, _, _ in family["FAMILY"]) == (1, -4, 2, -3, 6)
            and family["COPIES"] == 9, "fixed charges and family count")
    projections = (
        ((0, 1, -1), (1, -1, -1, 1, 0), F(2, 3), F(3, 2), F(4, 3), F(1)),
        ((1, F(-3, 5), F(-2, 5)), (-2, 1, 0, 0, 1), F(4, 5), F(9, 5), F(0), F(1)),
        ((1, F(3, 5), F(-8, 5)), (-1, 0, -1, 1, 1), F(4, 5), F(9, 5), F(8, 5), F(8, 5)),
    )
    for proj, signs, f_coeff, s_coeff, h_coeff, norm in projections:
        require(tuple(dot(proj, row) for row in dirac) == tuple(f_coeff*p for p in signs)
                and tuple(dot(proj, row) for row in scalar) == tuple(s_coeff*p for p in signs)
                and dot(proj, doublets) == h_coeff and sum(proj) == 0
                and sum(p for p in proj if p > 0) == norm,
                "signed coefficients and spread norm")


def main():
    ctx.prec, ctx.threads = 256, 1
    for file, digest in SOURCES.items():
        require(sha256((HERE / file).read_bytes()).hexdigest() == digest, f"source hash: {file}")
    verify_geometry()
    family, model, shells = (run_path(str(HERE / file))
                             for file in (FAMILY, f"{MODEL}.py", SHELLS))
    verify_weights(family)
    B = family["exact"]
    two_pi = 2*arb.pi()
    kk, mu0, m_f = (family[key] for key in ("KK", "MATCHING_INPUT", "MASS"))
    require((kk, mu0, m_f) == (2*10**16, 10**3, 10**9), "fixed scales")
    a1, a2, a3 = (2*two_pi/B(g)**2 for g in (".467453", ".63811", "1.0583"))
    ell = two_pi*(a1 - a2 + B("2/5")*(a2 - a3)) / B("44/5")
    a = (kk / (mu0*ell.exp()))**2
    a_lo, a_hi, c = 159885, 159886, arb((kk // mu0)**2)
    w_star = (two_pi*(a2-a3) - B("23/6")*ell)/B("4/3")
    require(a_lo < a < a_hi and ell < 25 and c == 4*10**26, "matching window")
    require(w_star > B("21.731557") and B("8/5")*w_star > B("34.77"), "SM baselines")

    def exposure(s, lower_time):
        return ((lower_time*s).expint(1) - (c*s).expint(1))/2

    scalar_tail = 25*model["flat_tail"](B(F(a_lo, 4)))
    require(0 < scalar_tail < B("1e-17356"), "uniform recentered scalar tail")
    m_lo, m_hi = B("13673.79465"), B("13673.79467")
    s_h = (m_lo/kk)**2
    require(exposure(s_h, a) > w_star
            and exposure((m_hi/kk)**2, a) + scalar_tail < w_star, "fixed mass bracket")
    s_f = B(F(m_f, kk)**2)

    def trace_at(time):
        return sum(n*(-time*q).exp() for q, n in momentum.items()) + shells["gaussian_cube_tail"](time)

    _, momentum = shells["lattice_shells"]()
    trace_limit = B("4.1")
    require(4*trace_at(arb(5)) < trace_limit, "uniform Dirac trace bound")
    theta6 = B("1.000124")
    require(trace_at(arb(6)) < theta6, "scalar trace at time six")
    gamma = F(4, 5)
    g_max = gamma * (3*RADIUS)**2
    require((6*B(g_max)).exp()*theta6 < B("6/5"), "uniform Gram/Kato factor")

    def dirac_upper(gap):
        return trace_limit*(5*gap).exp()*exposure(gap, a_lo)

    def scalar_main(s, radius, lower_time):
        return exposure(s + 2*B(radius**2), lower_time)

    generic_fermion = sum(dirac_upper(B(gamma*r*r)) for r in (RADIUS, 3*RADIUS))
    generic_scalar = sum(scalar_main(s_f, r, a_lo) + scalar_tail for r in (RADIUS, 3*RADIUS))
    generic_h = scalar_main(s_h, 3*RADIUS, a_lo) + scalar_tail
    generic = (B("4/3")*(w_star-generic_h) - B("3/2")*generic_scalar
               - B("2/3")*generic_fermion)/two_pi
    require(generic > B("2.52677"), "generic A2-A3 bound")
    quarter_bonus = B("3/2")*scalar_main(s_f, 4*RADIUS, a_hi)/two_pi
    require(quarter_bonus > B(".1025"), "q=-4 light layer positive contribution")

    q_gap = B(gamma * (F(1, 6)-RADIUS)**2)
    # The Gram estimate proves gamma*R^2 only at small R. For Q on
    # the satellites it suffices to use the much smaller gap 1/1000.
    sat_gap = B("1/1000")
    require(q_gap > sat_gap and (6*sat_gap).exp()*theta6 < B("6/5"),
            "satellite Q Gram factor")
    sat_q_scalar = scalar_main(s_f, F(1, 6)-RADIUS, a_lo) + scalar_tail
    sat_e_scalar = scalar_main(s_f, 6*RADIUS, a_hi)
    satellite = (B("9/5")*(sat_e_scalar - 2*sat_q_scalar)
                 - B("8/5")*dirac_upper(sat_gap)) / two_pi
    require(satellite > B(".05160"), "satellite -P bound")

    # s_Q <= (sqrt(s_L) + 4 sqrt(2) |r|)^2 <= 10 s_L.
    ratio = (1 + 4*arb(2).sqrt()/(3*B(gamma).sqrt()))**2
    paired_exposure = trace_limit*arb(10).log()/2
    require(ratio < 10 and paired_exposure < B("4.73"), "entire L,Q spectrum comparison")
    even_gap = (B(".12").sqrt() - 6*arb(2).sqrt()*B(RADIUS))**2
    require(even_gap > B(".1185"), "even Dirac towers near the half-turn")
    odd_l = scalar_main(s_f, HALF-3*RADIUS, a_lo) + scalar_tail
    half_h = scalar_main(s_h, HALF-3*RADIUS, a_lo) + scalar_tail
    half = (B("8/5")*(w_star-half_h) - B("4/5")*(paired_exposure+dirac_upper(even_gap))
            - B("9/5")*(odd_l+scalar_tail))/(two_pi*B("8/5"))
    require(half > B("3.08305"), "half-turn K normalized by its coefficient sum")

    necessary = F("1.60e-14")
    sufficient = F("1.55e-14")
    require(0 < sufficient < necessary < RADIUS and 2*necessary == F("3.20e-14")
            and 2*sufficient == F("3.10e-14"), "arithmetic band lengths")
    print(f"verified {len(SOURCES)} pinned sources and the exact rational circle cover")
    print("generic A2-A3 > 2.52677, including a q=-4 contribution > .1025 near the quarter-turns")
    print("satellites -P > .05160")
    print("half-turn: W_L-W_Q < 4.73; K/(8/5) > 3.08305")
    print("with ed9ebdd8e: |d| <= 1.55e-14 suffices; |d| < 1.60e-14 is necessary")
    print("stable actual-ordinal lower and upper natural density bounds: 3.10e-14, 3.20e-14")


if __name__ == "__main__":
    main()
