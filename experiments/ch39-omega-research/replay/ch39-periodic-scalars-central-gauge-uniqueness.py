"""Check the projected gauge bound for the exactly tuned periodic scalar model."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
CROSSING = "ch39-periodic-scalars-zero-wilson-crossing"
LOW_ANGLE = "ch39-small-wilson-angle-excludes-all-common-matching-windows"
WINDING = "ch39-complete-scalar-families-stabilize-the-wilson-crossing"
MODEL = "ch39-trivial-flat-boundary-physical-gauge-intersection"
SOURCES = {
    f"{CROSSING}.md": "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    f"{CROSSING}.py": "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    f"{LOW_ANGLE}.md": "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
    f"{LOW_ANGLE}.py": "3c4cbd4f14ef7b8fbc3ac5560e9256ffd583d9a5ff6cb09f98a7b0f09b3b6778",
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check_sources(sources):
    for name, digest in sources.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest, f"source digest: {name}")


def read_inputs():
    check_sources(SOURCES)
    crossing = run_path(str(HERE / f"{CROSSING}.py"))
    low_angle = run_path(str(HERE / f"{LOW_ANGLE}.py"))
    check_sources(crossing["SOURCES"])
    check_sources(low_angle["SOURCE_HASHES"])
    model = run_path(str(HERE / f"{MODEL}.py"))
    winding = run_path(str(HERE / f"{WINDING}.py"))
    return crossing, low_angle, model, winding


def check_projection(model, winding):
    dot, gauge_indices = model["dot"], winding["gauge_indices"]
    projection = (F(1), -F(3, 5), -F(2, 5))
    fields = model["FIELDS"]
    family = tuple(row[1:] for row in fields)
    require(family == winding["FAMILY"] and winding["COPIES"] == 9, "source family and multiplicity")
    require(model["MU0"] == winding["MATCHING_INPUT"] == 1000, "common 1 TeV boundary")
    require(projection == (1, -1 + F(2, 5), -F(2, 5)), "source center elimination vector")
    require(sum(projection) == 0 and dot(projection, model["SM"]) == F(44, 5),
            "universal shifts and known SM projection")
    h_beta = tuple(8 * t / 3 for t in gauge_indices(3, 1, 2))
    require(h_beta == (F(4, 5), F(4, 3), F(0)) and dot(projection, h_beta) == 0,
            "the entire eight-doublet spectrum cancels in P")
    scalar = tuple(dot(projection, tuple(3 * t for t in gauge_indices(*row))) for row in family)
    fermion = tuple(dot(projection, model["dirac_weights"](*row)) for row in family)
    require(scalar == (-F(18, 5), F(9, 5), 0, 0, F(9, 5)), "scalar projected weights")
    require(fermion == (-F(8, 5), F(4, 5), 0, 0, F(4, 5)), "Dirac projected weights")
    require(tuple(row[0] for row in fields) == ("Q", "U", "D", "L", "E"), "field order")
    print("projected thresholds (Q,U,D,L,E), scalar and Dirac:",
          *(tuple(map(str, vector)) for vector in (scalar, fermion)))
    return projection, h_beta[1], scalar, fermion


def check_exact_center(crossing, model, winding, projection, h_weak):
    exact, dot = winding["exact"], model["dot"]
    pi = arb.pi()
    kk, mass, mu0 = (winding[key] for key in ("KK", "MASS", "MATCHING_INPUT"))
    require((kk, mass, mu0) == (2 * 10**16, 10**9, 1000), "source physical scales")
    initial = tuple(4 * pi / exact(F(g))**2 for g in model["GAUGE_INPUT"])
    sm_projection = exact(dot(projection, model["SM"]))
    d23 = initial[1] - initial[2]
    sm23 = exact(model["SM"][1] - model["SM"][2])
    ell = 2 * pi * dot(tuple(map(exact, projection)), initial) / sm_projection
    mu = mu0 * ell.exp()
    a, c = (kk / mu)**2, arb(kk // mu0)**2
    target = (2 * pi * d23 - sm23 * ell) / exact(h_weak)
    require(159885 < a < 159886 and 2 * a < c == 4 * 10**26, "exact physical window")
    tail = ell * crossing["flat_tail"](a)
    lo, hi = map(F, ("13673.7946638925552", "13673.7946638925554"))
    require(crossing["exposure"](exact(lo), mu, mu0, ell, tail) > target
            > crossing["exposure"](exact(hi), mu, mu0, ell, tail), "finite exposure root bracket")
    print("exact elimination scale (GeV), lower window endpoint:", mu.str(28), a.str(23))
    print("exact finite-integral root bracket (GeV): (13673.7946638925552, 13673.7946638925554)")

    # Interpret the mantissa and zero-mode mass display literally, just for this check.
    rounded_mu, rounded_mass = map(exact, map(F, ("50017863218931.56", "13673.794663892555")))
    rounded_ell = (rounded_mu / mu0).log()
    rounded_a = (kk / rounded_mu)**2
    require(159885 < rounded_a < 159886, "literal decimals stay in the window enclosure")
    rounded_tail = rounded_ell * crossing["flat_tail"](rounded_a)
    rounded_w = crossing["exposure"](rounded_mass, rounded_mu, mu0, rounded_ell, rounded_tail)
    residual_p = sm_projection * (ell - rounded_ell) / (2 * pi)
    residual_23 = d23 - (sm23 * rounded_ell + exact(h_weak) * rounded_w) / (2 * pi)
    require(0 < rounded_tail < exact(F("1e-69000")), "rounded nonzero-mode enclosure")
    require(exact(F("6.68567e-17")) < residual_p < exact(F("6.68569e-17")),
            "literal decimals leave a positive P at the center")
    require(exact(F("3.51348e-17")) < residual_23 < exact(F("3.51350e-17")),
            "literal decimals leave a positive A2-A3 at the center")
    require(residual_p > exact(F(2, 5)) * residual_23
            and residual_p + exact(F(3, 5)) * residual_23 < arb("9e-17"),
            "literal decimal center spread upper bound")
    print("literal decimal center P and A2-A3:", residual_p.str(22), residual_23.str(22))
    return (arb(mass) / kk)**2


def check_quadratic_bound(sigma, model, low_angle, winding, scalar, fermion):
    exact = winding["exact"]
    max_charge = max(abs(row[1]) for row in model["FIELDS"])
    root_gap, direction_norm, _, trace_five = low_angle["exposure_constants"]()
    radius = exact(F(1, 4000))
    shift = max_charge * direction_norm * radius
    require(shift < root_gap and (root_gap - shift)**2 > arb("0.11419"),
            "Dirac gap on the central band")
    require(shift < 1 and (1 - shift)**2 > arb("0.98"), "scalar nonzero-momentum gap")

    def integrated_tail_per_charge_square(gap):
        # Q[q e] = 2 q^2. One factor 1/2 comes from Taylor and one from W.
        prefactor = (2 + 8 / arb(1).exp()) * trace_five / gap
        return prefactor * (-(arb(159885) / 2 - 5) * gap).exp()

    charges = tuple(row[1] for row in model["FIELDS"])
    scalar_tail = integrated_tail_per_charge_square(arb("0.98"))
    fermion_tail = integrated_tail_per_charge_square(arb("0.11419"))
    projected_tail = sum(
        (exact(abs(s) * q*q) * scalar_tail + exact(abs(f) * q*q) * fermion_tail)
        for q, s, f in zip(charges, scalar, fermion, strict=True)
    )
    require(0 < projected_tail < arb("1e-3950"), "quadratic projected error in 2 pi P")

    zero_mode_floor = 15 * 159885 * (-2 * 159886 * (sigma + 32 * radius**2)).exp()
    require(zero_mode_floor > 1_200_000, "F1 minus F4 lower coefficient")
    p_floor = (exact(F(9, 5)) * zero_mode_floor - projected_tail) / (2 * arb.pi())
    require(p_floor > 362_000, "quadratic coefficient in P and spread")
    require(exact(F("0.001")) / 362_000 < exact(F("5.256e-5"))**2,
            "necessary angle bound at spread 0.001")
    print("F1-F4 coefficient lower bound:", zero_mode_floor.str(19))
    print("projected error coefficient in 2 pi P:", projected_tail.str(18), "< 1e-3950")
    print("P and spread coefficient lower bound:", p_floor.str(19), "> 362000")


def main():
    ctx.prec, ctx.threads = 256, 1
    crossing, low_angle, model, winding = read_inputs()
    projection, h_weak, scalar, fermion = check_projection(model, winding)
    sigma = check_exact_center(crossing, model, winding, projection, h_weak)
    check_quadratic_bound(sigma, model, low_angle, winding, scalar, fermion)


if __name__ == "__main__":
    main()
