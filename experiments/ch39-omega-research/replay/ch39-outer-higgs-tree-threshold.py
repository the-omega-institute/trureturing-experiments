#!/usr/bin/env python3
"""Replay the mass separation and scalar cubic test at the named gauge root."""

import json
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ORDINAL = 2852211511
M_KK = 2 * 10**16
QUARTIC = "ch39-outer-actual-zero-higgs-quartic.json"
ANCHOR = "ch39-outer-actual-zero-exact-gauge.json"
PORTALS = "ch39-two-fixed-mass-gauge-induced-higgs-portals.py"
SOURCE_DIGESTS = {
    QUARTIC: "137136a91bc40bbbd1dcd4ad3f85f1dea2c879f77e9eb7db14e6b375bf690859",
    ANCHOR: "d50f9b739ce9639d077b33c7df8a29b3417e14b66af232e894e89e9dbe940616",
    PORTALS: "b190ece1ce9fa88eb0557c820938540356bfcbc7fedbee52b19af8927c1bda23",
}

# (weak dimension, 6Y). The weak singlets from HH and H†H† are antisymmetric.
BILINEARS = (
    ("H†H", 1, 0), ("H†tau H", 3, 0),
    ("HH symmetric", 3, 6), ("HH antisymmetric", 1, 6),
    ("H†H† symmetric", 3, -6), ("H†H† antisymmetric", 1, -6),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def source(name):
    data = (HERE / name).read_bytes()
    require(sha256(data).hexdigest() == SOURCE_DIGESTS[name], name)
    return data


def root_floor(square):
    return isqrt(square.numerator // square.denominator)


def replay():
    quartic = json.loads(source(QUARTIC))
    anchor = json.loads(source(ANCHOR))
    arithmetic = anchor["actual_zeros"][str(ORDINAL)]["arithmetic"]
    require(quartic["ordinal"] == ORDINAL
            and arithmetic["strip_counts"] == [ORDINAL - 1, ORDINAL]
            and arithmetic["signed_nanoturns_ticks"] == quartic["signed_nanoturns_ticks"]
            and anchor["clock_and_height_tick_denominator"] == quartic["signed_nanoturns_tick_denominator"],
            "same ordinal and signed angle")
    clock_ticks = quartic["signed_nanoturns_tick_denominator"]
    d_lo, d_hi = (Fraction(tick, clock_ticks * 10**9)
                  for tick in arithmetic["signed_nanoturns_ticks"])
    d_cap = Fraction(anchor["common_angle_band_both_signs"][1]) / 10**9
    require(0 < d_lo < d_hi < d_cap == Fraction("93.423e-9"), "positive angle cap")
    mu_lo, mu_hi = quartic["root_scale_gev"]
    require(0 < mu_lo <= mu_hi, "positive root scales")
    jump = quartic["results_at_every_exact_gauge_root_in_box"]["all_allowed_heat_weights"]
    jump_lo, jump_hi = (Fraction(tick, quartic["quartic_tick_denominator"])
                        for tick in jump["jump_to_zero_ticks"])
    require(jump["jump_to_zero_ticks"] == [-tick for tick in reversed(jump["lambda_ticks"])]
            and 0 < Fraction(".01839034") < jump_lo <= jump_hi < Fraction(".02377240"),
            "required upward jump")

    source(PORTALS)
    fields = run_path(str(HERE / PORTALS))["FIELDS"]
    require(len(fields) == 7 and sum(w*c*n for _, w, c, n, _ in fields) == 168
            and max(abs(q) for q, *_ in fields) == 6
            and {mass for *_, mass in fields} == {0, 10**9}, "original scalar table")

    zero_square = (10**9)**2 + 2 * (6 * M_KK * d_cap)**2
    require(zero_square < (15890 * 10**6)**2
            and 30401**2 * zero_square < mu_lo**2, "zero layers below the root")
    sqrt_two_upper = Fraction(99, 70)
    half_gap_lower = Fraction(34641, 100000)
    require(sqrt_two_upper**2 > 2 and half_gap_lower**2 < Fraction(".12"),
            "rational square root bounds")
    shift_upper = sqrt_two_upper * 6 * d_cap
    scalar_factor = Fraction(".99")
    dirac_factor = Fraction(".11999")
    require(0 < shift_upper < half_gap_lower < 1
            and (1 - shift_upper)**2 > scalar_factor
            and (half_gap_lower - shift_upper)**2 > dirac_factor, "shifted tower gaps")
    # Q[n] is even and positive at every nonzero integer n.
    dirac_square = dirac_factor * M_KK**2
    scalar_square = 2 * scalar_factor * M_KK**2
    require(dirac_square > (6927 * 10**12)**2
            and dirac_square > (Fraction("14.34") * mu_hi)**2
            and scalar_square > (Fraction("58.27") * mu_hi)**2, "positive layers above the root")

    # The two permutations give the same commuting monomial with opposite coefficients.
    epsilon_terms = [(1, 2, 1), (2, 1, -1)]
    monomials = {tuple(sorted((i, j))) for i, j, _ in epsilon_terms}
    require(monomials == {(1, 2)} and sum(sign for _, _, sign in epsilon_terms) == 0,
            "identical Higgs singlet vanishes, including its conjugate")
    rows = []
    for q, weak, color, copies, mass in fields:
        candidates = [name for name, w, charge in BILINEARS
                      if color == 1 and weak == w and abs(q) == abs(charge)]
        surviving = [name for name in candidates if not name.endswith("antisymmetric")]
        require(not surviving, "nonzero scalar cubic in the original table")
        rows.append({
            "field": [q, weak, color, copies, mass],
            "zero_layer_mass_gev": [
                root_floor(mass**2 + 2*(q*M_KK*d_lo)**2),
                root_floor(mass**2 + 2*(q*M_KK*d_hi)**2) + 1,
            ],
            "charge_and_representation_candidates_including_conjugates": candidates,
            "nonzero_cubics": surviving,
        })
    require([row["field"][0] for row in rows
             if row["charge_and_representation_candidates_including_conjugates"]] == [6],
            "only the charged singlet matches before Bose symmetry")

    return {
        "source_sha256": SOURCE_DIGESTS,
        "ordinal": ORDINAL,
        "angle_cap_turns": "93.423e-9",
        "signed_nanoturns_ticks": arithmetic["signed_nanoturns_ticks"],
        "first_clock_ticks": arithmetic["first_clock_ticks"],
        "clock_tick_denominator": clock_ticks,
        "root_scale_gev": [mu_lo, mu_hi],
        "M_KK_gev": M_KK,
        "all_zero_layers_mass_gev_upper": root_floor(zero_square) + 1,
        "all_shifted_dirac_layers_mass_gev_lower": root_floor(dirac_square),
        "all_nonzero_periodic_scalar_layers_mass_gev_lower": root_floor(scalar_square),
        "strict_scale_separation_ratios": {
            "root_over_periodic_zero_mode": "30401",
            "dirac_mass_over_root": "14.34",
            "nonzero_periodic_scalar_mass_over_root": "58.27",
        },
        "scalar_rows": rows,
        "quartic_tick_denominator": quartic["quartic_tick_denominator"],
        "required_upward_jump_ticks": jump["jump_to_zero_ticks"],
        "tree_scalar_exchange_jump": 0,
    }


if __name__ == "__main__":
    print(json.dumps(replay(), ensure_ascii=False, indent=2, sort_keys=True))
