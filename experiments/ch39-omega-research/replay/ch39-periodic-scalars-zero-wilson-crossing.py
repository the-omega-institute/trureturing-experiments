"""Arb checks for the periodic scalar construction at zero Wilson angle."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


DIRECTORY = Path(__file__).resolve().parent
WINDING_REPLAY = "ch39-complete-scalar-families-stabilize-the-wilson-crossing.py"
SOURCES = {
    WINDING_REPLAY:
        "ee1663da286502a8f597f81a4b0b65ab93f8729e23744fe8ecefde309f9b4470",
    "ch39-complete-scalar-families-stabilize-the-wilson-crossing.md":
        "3766bcf3542439f2fe9a12ebe497aff8f6d9d29f307092c5064754ee93970452",
    "ch39-fixed-crossing-wilson-vacuum-energy-competitor.md":
        "aa21200e9d1352408fbbe700ec5c1f19e4c6d9e92a6c70cf15aca61ffc67667f",
    "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test.md":
        "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
    "ch39-small-wilson-angle-excludes-all-common-matching-windows.md":
        "7b001ea9acfdfc5a315cf0400b5eaa997287f0f4a2ea8593ef70d2607669ca62",
    "ch39-rh-reciprocal-log-dyadic-phase-boxes-fixed-scale.md":
        "00b29d31b7596e9427c1d4fd21dbe6e297ae45d90a11f5140b0252a104c2dda8",
}


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def flat_tail(cutoff):
    # Q[n] >= |n|_1. Expand the product so the tiny nonzero tail is
    # evaluated without subtracting two nearly equal numbers.
    x = (-cutoff).exp()
    return 8 * x * (1 + x*x) / (1 - x)**4


def exposure(mass, mu, mu0, log_scale, tail_bound):
    if mass == 0:
        zero_mode = log_scale
    else:
        z_high = (arb(mass) / mu)**2
        z_low = (arb(mass) / mu0)**2
        zero_mode = (z_high.expint(1) - z_low.expint(1)) / 2
    # The entire positive KK exposure is bounded by log(mu/mu0) times
    # the nonzero theta tail at the lower proper-time endpoint.
    return zero_mode + arb(0).union(tail_bound)


def main():
    ctx.prec = 256
    ctx.threads = 1
    for name, digest in SOURCES.items():
        require(sha256((DIRECTORY / name).read_bytes()).hexdigest() == digest,
                f"source SHA-256 mismatch: {name}")
    print(f"source SHA-256 checks passed: {len(SOURCES)}")
    prior = run_path(str(DIRECTORY / WINDING_REPLAY))
    family, families, family_mass = (prior[key] for key in ("FAMILY", "COPIES", "MASS"))
    kk, mu0 = prior["KK"], prior["MATCHING_INPUT"]
    require((families, family_mass, kk, mu0) == (9, 10**9, 2 * 10**16, 10**3),
            "wrong mass or multiplicity in the reused family proof")

    exact = prior["exact"]
    gauge_indices = prior["gauge_indices"]
    family_indices = tuple(map(sum, zip(*(gauge_indices(*row) for row in family))))
    fermion_beta = tuple(Fraction(4, 3) * t for t in family_indices)
    family_beta = tuple(families * t / 3 for t in family_indices)
    doublet_copies = 8
    doublet = (3, 1, 2)
    doublet_beta = tuple(t / 3 for t in gauge_indices(*doublet))
    require(fermion_beta == (Fraction(8, 3),) * 3 and family_beta == (6, 6, 6),
            "original towers and complete families must have universal beta")
    require(doublet_beta == (Fraction(1, 10), Fraction(1, 6), 0),
            "color-singlet doublet beta")
    print("beta for original towers / complete scalar families / extra doublets:",
          *(tuple(map(str, values)) for values in
            (fermion_beta, family_beta, tuple(doublet_copies * t for t in doublet_beta))))

    # At b=0 the scalar boundary character is zero without any compensator.
    # Spin 0011 gives integral twice-phase and hence zero sine for every winding.
    spin_twice = (0, 0, 1, 1)
    half_turn_twice = (0, 0, 1, -1)
    require(all((s - h) % 2 == 0 for s, h in zip(spin_twice, half_turn_twice)),
            "spin 0011 must be the h character")
    pi = arb.pi()
    charge_moment = sum(color * weak * q*q for q, color, weak in family)
    require(charge_moment == 120 and family[0] == (1, 3, 2),
            "charged winding moment or shortest-winding Q content")
    prior["check_winding"](charge_moment, pi)

    initial = [4 * pi / arb(g)**2 for g in ("0.467453", "0.63811", "1.0583")]
    sm_beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    sm12, sm23 = sm_beta[0] - sm_beta[1], sm_beta[1] - sm_beta[2]
    h12, h23 = doublet_beta[0] - doublet_beta[1], doublet_beta[1] - doublet_beta[2]
    mixing = Fraction(2, 5)
    require(h12 + mixing * h23 == 0 and sm12 + mixing * sm23 == Fraction(44, 5),
            "exact elimination of the doublet direction")
    d12, d23 = initial[0] - initial[1], initial[1] - initial[2]
    log_scale = 2 * pi * (d12 + exact(mixing) * d23) / exact(sm12 + mixing * sm23)
    target = (2 * pi * d23 - exact(sm23) * log_scale) / exact(h23)
    per_copy = target / doublet_copies
    mu = mu0 * log_scale.exp()
    lower = (kk / mu)**2
    upper = exact(Fraction(kk, mu0))**2
    require(arb("24.63564604294946") < log_scale < arb("24.63564604294947"),
            "matching log bracket")
    require(50017863218931 < mu < 50017863218932, "matching scale bracket")
    require(159885 < lower < 159886 and upper == 4 * 10**26,
            "physical proper-time endpoints")
    require(arb("173.8524560612") < target < arb("173.8524560613"),
            "total required doublet exposure")
    tail_bound = log_scale * flat_tail(lower)
    require(tail_bound < arb("1e-69000"), "nonzero flat KK modes")

    def matching_exposure(mass):
        return exposure(mass, mu, mu0, log_scale, tail_bound)

    capacity = 7 * matching_exposure(0)
    require(capacity < arb("172.45") < target, "seven-doublet capacity bound")
    require(matching_exposure(13600) - per_copy > arb("0.0054"), "lower mass endpoint")
    require(matching_exposure(13700) - per_copy < arb("-0.0019"), "upper mass endpoint")
    lo, hi = Fraction("13673.79465"), Fraction("13673.79467")
    require(matching_exposure(exact(lo)) > per_copy > matching_exposure(exact(hi)),
            "fine mass bracket with the finite 1 TeV subtraction")

    color_sm = initial[2] - exact(sm_beta[2]) * log_scale / (2 * pi)
    theta_at_five = 1 + flat_tail(arb(5))
    source_gap = arb("0.12")  # strict lower bound at h from the spectral proof
    fermion_bound = 2 * theta_at_five * (-(lower - 5) * source_gap).exp() / (lower * source_gap)
    require(fermion_bound < arb("1e-8000"), "uniform heavy fermion exposure")
    scalar_discount = exact(family_beta[2]) * matching_exposure(family_mass) / (2 * pi)
    common = color_sm - scalar_discount - exact(fermion_beta[2]) * arb(0).union(fermion_bound) / (2*pi)
    require(arb("38.66617") < color_sm < arb("38.66619"), "SM color value")
    require(scalar_discount < 11 and arb("28.60931") < common < arb("28.60932"), "positive common inverse coupling")

    # The original low-angle spectral gap also yields uniform positivity off center.
    near_gap = (source_gap.sqrt() - exact(Fraction(6, 1000)) * arb(2).sqrt())**2
    near_bound = 2 * theta_at_five * (-(lower - 5) * near_gap).exp() / (lower * near_gap)
    require(near_gap > arb("0.11419") and near_bound < arb("1e-7900"),
            "uniform low-angle fermion exposure")
    require(common - exact(fermion_beta[2]) * near_bound / (2 * pi) > 27,
            "positive inverse couplings throughout the low-angle band")

    print("log(mu/1 TeV), mu (GeV):", log_scale.str(22), mu.str(22))
    print("finite proper-time endpoints:", lower.str(20), upper.str(20))
    print("total and per-doublet target exposure:", target.str(22), per_copy.str(22))
    for mass in (13600, 13700):
        print(f"W({mass}) - W*:", (matching_exposure(mass) - per_copy).str(16))
    print("seven massless doublets, exposure upper bound:", capacity.upper().str(19))
    print(f"unique mass (GeV) in ({float(lo):.5f}, {float(hi):.5f})")
    print("SM color, family discount, common inverse coupling:",
          color_sm.str(17), scalar_discount.str(17), common.str(17))
    print("uniformly positive (inverse couplings >27) for |d| <= 1/1000")


if __name__ == "__main__":
    main()
