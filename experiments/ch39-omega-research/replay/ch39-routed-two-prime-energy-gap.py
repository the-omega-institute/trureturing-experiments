"""Certify a finite two-prime phase exclusion and its nineteen-state energy bound."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np


HEIGHT_LIMIT = 10**10
ANGLE_LIMIT = "20e-9"
WORD_MODULUS = 2**64
HEIGHT_SCALE = 2**64
PHASE_GATE_DENOMINATOR = 1000


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(ball):
    value = ball.unique_fmpz()
    require(value is not None, f"expected one integer in {ball}")
    return int(value)


def fixed_word(value):
    scaled = value * WORD_MODULUS
    nearest = integer((scaled + arb(1) / 2).floor())
    require(abs(scaled - nearest) < arb(1) / 2, "uncertain nearest integer")
    return nearest % WORD_MODULUS


def signed_candidates(speed, rates, angle_limit):
    radius = angle_limit / 2
    k_max = integer((HEIGHT_LIMIT * speed + angle_limit).floor())
    require(0 < k_max < WORD_MODULUS, "windings fit in an unsigned word")
    coefficients = [fixed_word(rate) for rate in rates]
    slopes = [arb(1) / 2 - rate for rate in rates]
    offsets = {
        sign: [fixed_word(sign * (slope * radius + arb(1) / 4)) for slope in slopes]
        for sign in (-1, 1)
    }
    error = max(abs(slope).upper() for slope in slopes) * radius
    error += arb(k_max + 1) / (2 * WORD_MODULUS)
    cutoff_turns = arb(1) / PHASE_GATE_DENOMINATOR
    threshold = integer(((cutoff_turns + error) * WORD_MODULUS).upper().ceil())
    require(0 < threshold < WORD_MODULUS // 2, "circular distance fits in a word")
    require(arb(threshold) / WORD_MODULUS >= cutoff_turns + error,
            "threshold must enclose the real gate after rounding")

    candidates = []
    chunk_size = 2**20
    for start in range(0, k_max + 1, chunk_size):
        windings = np.arange(start, min(k_max + 1, start + chunk_size), dtype=np.uint64)
        products = [windings * np.uint64(coefficient) for coefficient in coefficients]
        for sign, words in offsets.items():
            residues = [product + np.uint64(word) for product, word in zip(products, words)]
            distances = [np.minimum(residue, -residue) for residue in residues]
            keep = np.maximum(*distances) <= np.uint64(threshold)
            candidates.extend((int(winding), sign) for winding in windings[keep])
    candidates.sort()
    digest = sha256("".join(f"{k} {sign}\n" for k, sign in candidates).encode("ascii"))
    return candidates, {
        "winding_inclusive": [0, k_max],
        "word_modulus": WORD_MODULUS,
        "angle_center_and_radius_turns": "1e-8",
        "phase_gate_turns": "0.001",
        "threshold": threshold,
        "coefficients_p2_p3": coefficients,
        "offsets_p2_p3_by_sign": {str(sign): words for sign, words in offsets.items()},
        "error_upper_turns_1e24": integer((error * 10**24).upper().ceil()),
        "candidate_sha256": digest.hexdigest(),
        "counts_by_sign": dict(Counter(str(sign) for _, sign in candidates)),
    }


def exact_count(height):
    count = height.zeta_nzeros()
    return integer(count) if count.is_finite() and count.is_exact() else None


def evaluate_box(winding, sign, speed, angle_limit):
    height = (winding - sign * arb(0).union(angle_limit)) / speed
    # The extra tick makes the exact lower endpoint strictly outside the closed image.
    scaled = height * HEIGHT_SCALE
    left_tick = integer(scaled.lower().floor()) - 1
    right_tick = integer(scaled.upper().ceil()) + 1
    left, right = (arb(tick) / HEIGHT_SCALE for tick in (left_tick, right_tick))
    require(0 < left and right < HEIGHT_LIMIT and left < height and height < right,
            f"outer height interval at {(winding, sign)}")

    # At high ordinates a direct positive enclosure is often cheaper than two counts.
    # The count fallback certifies the whole critical strip and can detect crossings.
    def line_modulus(lo, hi):
        return abs(acb(arb(1) / 2, lo.union(hi)).zeta())

    modulus = line_modulus(left, right)
    if modulus > 0:
        return [winding, sign, left_tick, right_tick, "zeta", integer((modulus.lower() * 10**15).lower().floor())]

    midpoint = (left + right) / 2
    lower_half = line_modulus(left, midpoint)
    upper_half = line_modulus(midpoint, right)
    if lower_half > 0 and upper_half > 0:
        lower_modulus = min(lower_half.lower(), upper_half.lower())
        return [winding, sign, left_tick, right_tick, "zeta_bisect", integer((lower_modulus * 10**15).lower().floor())]

    left_count, right_count = exact_count(left), exact_count(right)
    require(left_count is None or right_count is None or left_count <= right_count,
            f"nonmonotone count at {(winding, sign)}")
    kind = "equal_counts" if left_count is not None and left_count == right_count else "unresolved"
    return [winding, sign, left_tick, right_tick, kind, left_count, right_count]


def energy_examples():
    sources = 21
    coupling = arb("5e-8")
    u = (1 - (2 * arb.pi() / PHASE_GATE_DENOMINATOR).cos()) / 2
    examples = []
    for name, lower, upper, strict_bound in (
        ("609 marks per source", "6.8990", "6.8995", "1.1257e-21"),
        ("balanced 29/21", "6.790266", "6.790273", "1.1080e-21"),
        ("balanced 29/15 on the listed box with the 21-source bound",
         "2.281899", "2.281901", "3.7237e-22"),
    ):
        require(0 < arb(lower) < arb(upper) <= 20, "angle box within screen")
        x = 2 * (arb.pi() * arb(lower) / 10**9).sin() / coupling
        unit_bound = -(-sources * x * u).expm1() / (19 * sources)
        require(coupling**2 * unit_bound > arb(strict_bound), f"energy floor for {name}")
        examples.append({
            "model_or_box": name,
            "abs_angle_nanoturns": [lower, upper],
            "energy_strict_lower": strict_bound,
            "energy_over_lambda_squared_lower_1e18": integer((unit_bound * 10**18).lower().floor()),
        })
    return examples


def certificate():
    ctx.prec = 192
    ctx.threads = 1
    delta = (1 - arb(804) / 1734).acos() - (1 - arb(724) / 1734).acos()
    speed = delta / (2 * arb.pi())
    angle_limit = arb(ANGLE_LIMIT)
    require(0 < speed and 0 < angle_limit < arb(1) / 2, "positive beat and signed angle")
    rates = [arb(prime).log() / delta for prime in (2, 3)]
    candidates, sieve = signed_candidates(speed, rates, angle_limit)
    rows = [evaluate_box(k, sign, speed, angle_limit) for k, sign in candidates]
    require(all(row[5] > 0 for row in rows if row[4].startswith("zeta")),
            "stored lower modulus must be strictly positive")
    prefix_count = exact_count(arb(HEIGHT_LIMIT))
    require(prefix_count == 32130158315, "multiplicity at the height cutoff")
    return {
        "arb_precision_bits": ctx.prec,
        "height_limit": HEIGHT_LIMIT,
        "height_limit_count_with_multiplicity": prefix_count,
        "angle_limit_turns": ANGLE_LIMIT,
        "height_endpoint_denominator": HEIGHT_SCALE,
        "zeta_modulus_lower_denominator": 10**15,
        "sieve": sieve,
        "row_fields": ["k", "sign", "left_height_tick", "right_height_tick", "method",
                       "modulus_lower_tick_or_left_count", "right_count_if_applicable"],
        "counts_by_method": dict(Counter(row[4] for row in rows)),
        "unresolved": [row[:2] for row in rows if row[4] == "unresolved"],
        "boxes": rows,
        "energy_examples_equal_weights": energy_examples(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, help="replay and compare with this JSON certificate")
    args = parser.parse_args()
    result = certificate()
    if args.compare:
        expected = json.loads(args.compare.read_text(encoding="utf-8"))
        require(result == expected, "published certificate differs from recomputation")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
