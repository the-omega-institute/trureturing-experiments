"""Replay the finite inequalities for the periodic-scalar moving-window proof."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
L = 10**14
R = Fraction(4, 10**27)
RADIUS = Fraction(155, 10**16)
LOG_H = 2 * 10**13
LOG_B_MIN = 10**17
W_OVER_H = 10**19
SOURCES = {
    "ch39-periodic-scalars-zero-wilson-crossing.md":
        "4feab5c48bbcd02213fa94c91c43e3acc5e436efdb06e7a507854f378f0f7ed7",
    "ch39-periodic-scalars-actual-zero-angle-tolerance.md":
        "ca90411ccbe580917c18ef4cb76d32e10ca7d987c665fe910d157b134d67ac94",
    "ch39-periodic-scalars-central-gauge-uniqueness.md":
        "d24680d6ce49b0bc47976f5e55872ce49352e11cd520449fdcb62b4c901b79ac",
    "ch39-adjacent-serre-real-phase-separation.md":
        "fbddeb3e1028f922f18663ad0cd5fb3b03402afdff63e1073e6ad895aa0c482f",
    "ch39-periodic-scalars-actual-zero-angle-tolerance.py":
        "3fa2480a1ee66b8faa7aa7dd3c23c34ae7d3538cc60567f4d21e96d88a918c79",
}


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def exact(value):
    return arb(value.numerator) / value.denominator


def verify_existing_model():
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"unexpected public source {name}")
    source = run_path(str(HERE / "ch39-periodic-scalars-actual-zero-angle-tolerance.py"))
    for name, digest in source["SOURCES"].items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"unexpected tolerance input {name}")
    shifts, flat_tail, pair_error = source["fixed_model"]()
    source["verify_windows"](shifts, flat_tail, pair_error)
    require(105 * RADIUS**2 == Fraction(2522625, 10**32), "angle energy upper bound")


def verify_frequencies():
    theta244, theta724, theta804 = (
        (1 - arb(distance) / 1734).acos() for distance in (244, 724, 804)
    )
    first = theta724 - theta244
    gap = theta804 - theta724
    ratio = 2 * first / gap
    require(arb("0.412") < first < arb("0.413"), "first angular frequency")
    require(arb("0.055") < gap < arb("0.056"), "difference angular frequency")
    require(arb("14.80") < ratio < arb("14.81"), "separation of clock combinations")
    require(Fraction(55, 1000) * Fraction(19, 100) > Fraction(1, 100),
            "uniform nonzero frequency lower bound")
    max_frequency = 12 * 10**12
    require(2 * L * Fraction(56, 1000) + 2 * Fraction(413, 1000) < max_frequency,
            "uniform frequency upper bound")
    require(LOG_H > max_frequency + 3, "logarithmic prime band has width below one")
    require(LOG_H > 6, "sinc Fourier support excludes zero for nonzero characters")
    require(2 * (arb.pi() * exact(RADIUS)).sin()**2 > exact(R), "acceptance radius")
    return max_frequency, ratio.str(19)


def verify_margins(max_frequency):
    squares = Fraction(L * (2 * L**2 + 1), 3)
    c0 = (R * squares - L) / 2
    coefficient_norm = R * L**4 + 2 * L**2
    positive_ceiling = R * L**4
    require(c0 > Fraction(77, 6) * L > 12 * L, "Haar mean")
    require(coefficient_norm == 42 * L**2 and coefficient_norm / c0 < Fraction(7, 2) * L,
            "Fourier norm and mean")
    require(positive_ceiling == 40 * L**2, "positive pointwise ceiling")

    require(LOG_B_MIN > 2 * LOG_H and LOG_B_MIN > 64, "gamma logarithm tail")
    require(2 * LOG_H - 2 * LOG_B_MIN + 1 + max_frequency // 2 < -1,
            "sum of pole moduli is below one")
    require(arb(2 * W_OVER_H).log() < 50 < LOG_B_MIN - LOG_H,
            "height window fits in (B/2, 3B/2)")
    require(Fraction(4, 5) + 4 + 2 < 7, "digamma recurrence and Euler remainder")
    require(Fraction(7 + 2 + 2, 2) + Fraction(1, 6) + 1 + 1 < 20,
            "gamma, prime and pole error")
    require(3 < arb.pi() < arb(7) / 2 and 2 < arb(1).exp() < 3,
            "elementary constants")
    require(2 * arb.pi() * arb(1).exp() < 20, "BPT threshold below 20")
    require(arb(21).log() < 4 and arb(2).log() > arb(1) / 2, "small-height bin bound")
    require(Fraction(1, 6) + Fraction(56, 100) < 1, "large-height bin bound")
    require(LOG_B_MIN >= 4 and 2 * (LOG_B_MIN + 2) + 3 < 4 * LOG_B_MIN,
            "tail summation constant")

    explicit_loss = 20 * coefficient_norm / LOG_B_MIN
    tail_loss = 800 * coefficient_norm / W_OVER_H
    interior_margin_in_L = (c0 / 2 - explicit_loss - tail_loss) / L
    require(interior_margin_in_L > 5, "strict positive interior margin")
    require(Fraction(5, 40) == Fraction(1, 8), "multiplicity-count coefficient")
    require(Fraction(1, 2) + Fraction(20, LOG_B_MIN) < Fraction(5, 8),
            "normalized sinc weight bound")
    require(2 * Fraction(1, 5) + Fraction(3, 5) <= 1,
            "uniform index denominator in the window")
    return interior_margin_in_L


def main():
    ctx.prec = 256
    ctx.threads = 1
    verify_existing_model()
    max_frequency, ratio = verify_frequencies()
    margin = verify_margins(max_frequency)
    print(json.dumps({
        "height_center_min": "exp(10^17)",
        "half_width": "10^19 * exp(2 * 10^13)",
        "two_clock_ratio_2a_over_v": ratio,
        "lower_bound_for_verified_count_with_multiplicity": "h * log(B) / (8 * L), strict",
        "strict_margin_in_units_L_h_log_B": str(margin),
        "uniform_index_probability_lower_bound": "1 / (8 * 10^19 * L), strict",
        "sinc_weight_probability_lower_bound": "1 / (5 * L), strict",
    }, sort_keys=True))


if __name__ == "__main__":
    main()
