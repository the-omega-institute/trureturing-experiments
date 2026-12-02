"""Recompute the centered Poisson bounds and the two-prime finite exclusion."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx


Q = 2**64
LIMIT = 18446744119457477
H_ANGLE = 10**9
H_PRIMES = 10**10
EXPECTED_DIGEST = "80f51426fb6bcbc841ea651360344cc3bff2c23b824b0d3af50e908968068920"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def integer(value):
    exact = value.unique_fmpz()
    require(exact is not None, "expected a unique integer")
    return int(exact)


def fixed_word(value):
    scaled = Q * value
    rounded = integer((scaled + arb(1) / 2).floor())
    require(abs(scaled - rounded) < arb(1) / 2, "ambiguous fixed-point rounding")
    return rounded % Q


def outward_ticks(value, scale):
    scaled = value * scale
    return [integer(scaled.lower().floor()), integer(scaled.upper().ceil())]


def fixed_point_certificate():
    ctx.prec = 240
    theta_724, theta_804 = [(1 - arb(j) / 1734).acos() for j in (724, 804)]
    delta = theta_804 - theta_724
    speed = delta / (2 * arb.pi())
    rates = [arb(p).log() / delta for p in (2, 3)]
    d_min, d_max = arb("6.790266e-9"), arb("6.790273e-9")
    center = (d_min + d_max) / 2
    radius = (d_max - d_min) / 2
    require(0 < speed and 0 < d_min < d_max < 1, "angle and winding ranges")
    k_max = integer((H_PRIMES * speed + d_max).floor())
    require(k_max == 88612071, "last possible winding")
    coefficients = [fixed_word(rate) for rate in rates]
    require(coefficients == [8292231139764152343, 13503509410115257984],
            "two frequency coefficients")
    offsets = {
        sign: [fixed_word(sign * ((arb(1) / 2 - rate) * center + arb(1) / 4))
               for rate in rates]
        for sign in (-1, 1)
    }
    # In turns, propagate the full angle radius and both nearest-word errors.
    error = max(abs(arb(1) / 2 - rate).upper() for rate in rates) * radius
    error += arb(k_max + 1) / (2 * Q)
    require(error < arb("2.48e-12"), "full-box plus fixed-point error")
    require(arb(LIMIT) / Q >= arb(1) / 1000 + error, "outward integer cutoff")
    require(0 < LIMIT < Q // 2, "circular cutoff")

    candidates = []
    chunk = 2**20
    for start in range(0, k_max + 1, chunk):
        stop = min(start + chunk, k_max + 1)
        winds = np.arange(start, stop, dtype=np.uint64)
        products = [winds * np.uint64(coefficient) for coefficient in coefficients]
        for sign, words in offsets.items():
            distances = []
            for product, word in zip(products, words):
                residues = product + np.uint64(word)
                distances.append(np.minimum(residues, -residues))
            keep = np.maximum(*distances) <= np.uint64(LIMIT)
            candidates.extend((int(k), sign) for k in winds[keep])
    candidates.sort()
    digest = sha256("".join(f"{k} {sign}\n" for k, sign in candidates).encode("ascii")).hexdigest()
    counts = {str(sign): sum(s == sign for _, s in candidates) for sign in offsets}
    require(counts == {"-1": 351, "1": 356} and digest == EXPECTED_DIGEST,
            "signed counts and candidate digest")

    rows = []
    for k, sign in candidates:
        height = (k - sign * d_min.union(d_max)) / speed
        require(0 < height < H_PRIMES, f"full height box at {(k, sign)}")
        modulus = abs(acb(arb(1) / 2, height).zeta())
        require(modulus > arb("0.00022263"), f"whole-box zeta exclusion at {(k, sign)}")
        rows.append([k, sign, *outward_ticks(height, 10**15),
                     outward_ticks(modulus, 10**12)[0]])
    return {
        "arb_precision_bits": ctx.prec,
        "cutoff_turns": "0.001",
        "winding_inclusive": [0, k_max],
        "modulus": Q,
        "integer_threshold": LIMIT,
        "coefficients_p2_p3": coefficients,
        "offsets_p2_p3_by_sign": {str(sign): words for sign, words in offsets.items()},
        "error_upper_turns_1e24": outward_ticks(error, 10**24)[1],
        "counts_by_sign": counts,
        "candidate_sha256": digest,
        "columns": ["k", "sign", "height_lower_1e15", "height_upper_1e15",
                    "zeta_modulus_lower_1e12"],
        "boxes": rows,
    }


def exact_count(height):
    count = arb(height).zeta_nzeros()
    require(count.is_exact() and count.is_finite(), f"unresolved count at {height}")
    return integer(count)


def tail_certificate(height, expected_count, d, probability_bound, mean_bound):
    upper = 128 * height
    left = height
    left_count = exact_count(left)
    require(left_count == expected_count, f"prefix count at {height}")
    endpoints = [[left, left_count]]
    grid = arb(0)
    for band in range(7):
        start = height * 2**band
        step = start // 16
        require(left == start and 16 * step == start, "integral grid coverage")
        for cell in range(1, 17):
            right = start + cell * step
            right_count = exact_count(right)
            require(right_count >= left_count, f"count monotonicity at {right}")
            grid += arb(right_count - left_count) / (arb(1) / 4 + left**2)
            left, left_count = right, right_count
            endpoints.append([left, left_count])
    require(left == upper, "last grid endpoint")
    s = arb(upper) + arb(1) / 2
    beyond = (1 / s + 1 / (s - 1) + (s / (2 * arb.pi())).log() / 2) / upper
    beyond -= arb(left_count) / upper**2
    total = (grid + beyond) / d
    require(0 < beyond and 0 < total < arb(probability_bound),
            f"normalized tail upper bound at {height}")
    require(arb(mean_bound) * total < 1,
            f"reciprocal mean lower bound at {height}")
    return {
        "excluded_through_height": height,
        "N_at_excluded_height": expected_count,
        "endpoints_height_and_exact_count": endpoints,
        "unnormalized_grid_upper_1e20": outward_ticks(grid, 10**20)[1],
        "unnormalized_remainder_upper_1e20": outward_ticks(beyond, 10**20)[1],
        "normalized_tail_upper_1e20": outward_ticks(total, 10**20)[1],
        "reciprocal_tail_lower_1e5": outward_ticks(1 / total, 10**5)[0],
        "hit_probability_strict_upper": probability_bound,
        "mean_first_hit_strict_lower": mean_bound,
    }


def probability_certificate():
    ctx.prec = 128
    d = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    require(0 < d, "positive Poisson normalizer")
    return {
        "arb_precision_bits": ctx.prec,
        "width": "1/2",
        "center": 0,
        "normalizer_1e30": outward_ticks(d, 10**30),
        "union": tail_certificate(H_ANGLE, 2846548032, d, "1.449967033424e-7", "6896708.52"),
        "29_over_21_with_two_prime_gate": tail_certificate(
            H_PRIMES, 32130158315, d, "1.617614666e-8", "61819419.74"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--part", choices=("all", "fixed-point", "probability"), default="all")
    parser.add_argument("--compare", type=Path, help="verify the corresponding certificate section")
    args = parser.parse_args()
    ctx.threads = 1
    certificate = {}
    if args.part in ("all", "fixed-point"):
        certificate["fixed_point"] = fixed_point_certificate()
    if args.part in ("all", "probability"):
        certificate["probability"] = probability_certificate()
    if args.compare:
        expected = json.loads(args.compare.read_text(encoding="utf-8"))
        require(certificate == {part: expected[part] for part in certificate},
                "published certificate differs from recomputation")
    print(json.dumps(certificate, indent=2))


if __name__ == "__main__":
    main()
