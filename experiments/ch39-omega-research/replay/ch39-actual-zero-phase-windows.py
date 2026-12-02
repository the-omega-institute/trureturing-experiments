#!/usr/bin/env python3
"""Certify the actual-zero centered windows and their separation from CKM."""

import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import flint
from flint import acb, arb, ctx


CASES = ((9246927185, 29, 443), (17407131733, 31, 389))
RADIUS = 609
SCALE = 10**30
COUNT_BITS = 32
CP_SHA = "5593dc72a3958eccf220915052d37d7d822c635b4afc8a8e55ff9b6b76188383"


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def outward(value):
    lo = (value * SCALE).lower().floor().unique_fmpz()
    hi = (value * SCALE).upper().ceil().unique_fmpz()
    require(lo is not None and hi is not None, "outward endpoint rounding")
    return [int(lo), int(hi)]


def complex_box(value):
    return [outward(value.real), outward(value.imag)]


def count_at(height, offset, expected):
    """Take an exact dyadic strictly outside the relevant zero enclosure."""
    endpoint = height.lower() if offset < 0 else height.upper()
    floor = (endpoint * 2**COUNT_BITS).floor().unique_fmpz()
    require(floor is not None, "unique dyadic separator")
    numerator = int(floor) + offset
    ordinate = arb((numerator, -COUNT_BITS))
    require(ordinate.is_exact(), "exact count ordinate")
    require(ordinate < height if offset < 0 else ordinate > height, "count outside zero")
    count = ordinate.zeta_nzeros().unique_fmpz()
    require(count == expected, f"N({numerator}/2^{COUNT_BITS}) equals {expected}")
    return {"t_numerator": numerator, "N_t": int(count)}


def zero_block(n):
    first = n - RADIUS
    roots = acb.zeta_zeros(first, 2 * RADIUS + 1)
    require(len(roots) == 2 * RADIUS + 1, "complete block")
    require(all(root.is_finite() and root.real == arb("0.5") and root.imag > 0
                for root in roots), "positive finite critical-line zeros")
    heights = [root.imag for root in roots]
    gaps = [right - left for left, right in zip(heights, heights[1:])]
    require(all(gap > 0 for gap in gaps), "strictly disjoint height balls")
    anchor = heights[RADIUS]
    counts = {
        "before_block": count_at(heights[0], -1, first - 1),
        "before_anchor": count_at(anchor, -1, n - 1),
        "after_anchor": count_at(anchor, 1, n),
        "after_block": count_at(heights[-1], 1, n + RADIUS),
    }
    return heights, counts


def prefix_windows(heights, p, q):
    frequency = (arb(q) / p).log()
    require(frequency > 0, "q over p phase orientation")
    anchor = heights[RADIUS]
    phases = [acb(0, (height - anchor) * frequency).exp() for height in heights]
    total = acb(1)
    prefixes = [total]
    for h in range(1, RADIUS + 1):
        total += phases[RADIUS - h] + phases[RADIUS + h]
        prefixes.append(total / (2 * h + 1))
    require(prefixes[0] == acb(1), "exact centered single-zero window")
    return prefixes


def rational(numerator, denominator):
    return arb(numerator) / denominator


def bounds(interval, denominator):
    return rational(interval[0], denominator).union(rational(interval[1], denominator))


def indexed_extremum(intervals, maximize=False):
    direction = -1 if maximize else 1
    endpoint = 1 if maximize else 0
    winner = min(range(len(intervals)), key=lambda h: direction * intervals[h][endpoint])
    chosen = intervals[winner]
    require(all(
        direction * chosen[1 - endpoint] < direction * value[endpoint]
        for h, value in enumerate(intervals) if h != winner
    ), "unique certified extremum")
    return {"h": winner, "interval": chosen}


def ckm_bounds(target, denominator):
    k = target["all_compatible_K"]
    pp = k["K_pp"]
    qq = k["K_qq"]
    re = k["Re_K_pq"]
    require(pp[0] > 0 and qq[0] > 0 and re[1] < 0, "CKM real sign and positive diagonals")
    real_lo = arb(re[0]) / arb(pp[0] * qq[0]).sqrt()
    real_hi = arb(re[1]) / arb(pp[1] * qq[1]).sqrt()
    im_lo, im_hi = [rational(x, denominator) for x in target["phase_range"]]
    witness = target["near_upper_witness"]
    matrix = witness["direct_gram_readout"]["K"]
    diag = (bounds(matrix[0][0][0], denominator) * bounds(matrix[1][1][0], denominator)).sqrt()
    point = acb(*(bounds(part, denominator) for part in matrix[0][1])) / diag
    return (real_lo, real_hi, im_lo, im_hi), point


def certify_distance(windows, target, witness, sign, normal, weights):
    a, b = normal
    require(a >= 0 and b > 0, "nonnegative separating functional coefficients")
    _, x_hi, _, y_hi = target
    # Minimize the lower endpoint of the functional on every vertex, using
    # integer box endpoints to compare all 610 values exactly.
    supports = [a * re[0] + b * (im[0] if sign == 1 else -im[1]) for re, im in windows]
    h = min(range(len(supports)), key=supports.__getitem__)
    target_upper = a * x_hi + b * y_hi
    gap = (rational(supports[h], SCALE) - target_upper) / arb(a * a + b * b).sqrt()
    require(gap > 0, "strict separation of the complete CKM set and window hull")

    total = sum(weight for _, weight in weights)
    require(all(weight > 0 for _, weight in weights), "positive witness window weights")
    w = acb(0)
    for index, weight in weights:
        re, im = windows[index]
        w += rational(weight, total) * acb(bounds(re, SCALE), sign * bounds(im, SCALE))
    distance = abs(w - witness)
    lo, hi = outward(gap)[0], outward(distance)[1]
    require(0 < lo <= hi, "ordered distance bracket")
    return {
        "normal_real_imag": normal,
        "window_support_lower_numerator": supports[h],
        "window_support_lower_h": h,
        "ckm_support_upper_numerator": outward(target_upper)[1],
        "distance_interval": [lo, hi],
        "upper_witness_window_weights": [[index, weight, total] for index, weight in weights],
    }


def summarize(case, observed, source):
    n, p, q = case
    prior = next(t for t in source["results"] if (t["ordinal"], t["p"], t["q"]) == case)
    require(prior["permutation"] == [2, 1, 0], "published PDG source permutation")
    heights = observed["heights"]
    windows = observed["prefixes"]
    counts = observed["counts"]
    require(len(heights) == 2 * RADIUS + 1 and len(windows) == RADIUS + 1, "all window entries")
    gap_lo = min(right[0] - left[1] for left, right in zip(heights, heights[1:]))
    require(gap_lo > 0, "strictly separated exported height intervals")
    anchor = heights[RADIUS]
    prior_anchor = prior["zero"]["height"]
    old_lo, old_hi = (Fraction(m) * Fraction(2)**e for m, e in prior_anchor)
    require(old_lo < Fraction(anchor[0], SCALE) <= Fraction(anchor[1], SCALE) < old_hi,
            "exported anchor enclosed by the independent CKM height certificate")
    require(windows[0] == [[SCALE, SCALE], [0, 0]], "exact C_0 in the certificate")

    imag = [box[1] for box in windows]
    low, high = indexed_extremum(imag), indexed_extremum(imag, maximize=True)
    absolute = indexed_extremum([
        [max(0, a, -b), max(abs(a), abs(b))] for a, b in imag
    ], maximize=True)
    target, witness = ckm_bounds(prior, source["bounds_denominator"])
    if n == CASES[0][0]:
        plus = (1, (0, 1), ((0, 1), (5, 99)))
        minus = (-1, (5, 22), ((37, 1),))
    else:
        plus = (1, (1, 2), ((5, 1),))
        minus = (-1, (2, 3), ((111, 1),))
    return {
        "ordinal": n,
        "primes": [p, q],
        "first_ordinal": n - RADIUS,
        "last_ordinal": n + RADIUS,
        "number_of_disjoint_zero_intervals": len(heights),
        "multiplicity_per_interval": 1,
        "full_strip_counts": counts,
        "min_height_gap_lower_numerator": gap_lo,
        "anchor": anchor,
        "counted_ckm_anchor_dyadics": prior_anchor,
        "heights": heights,
        "prefixes_re_im": windows,
        "h9_re_im": windows[9],
        "imaginary_minimum": low,
        "imaginary_maximum": high,
        "max_absolute_imaginary": absolute,
        "whole_ckm_set_re_im_outer": [
            [outward(target[0])[0], outward(target[1])[1]],
            [outward(target[2])[0], outward(target[3])[1]],
        ],
        "ckm_interior_witness_re_im": complex_box(witness),
        "ckm_interior_witness_theta23_theta13": prior["near_upper_witness"]["theta23_theta13"],
        "euclidean_separation": {
            "+": certify_distance(windows, target, witness, *plus),
            "-": certify_distance(windows, target, witness, *minus),
        },
    }


def window_evidence(n, p, q):
    heights, counts = zero_block(n)
    return {
        "heights": [outward(height) for height in heights],
        "counts": counts,
        "prefixes": list(map(complex_box, prefix_windows(heights, p, q))),
    }


def report(observations):
    cp_file = Path(__file__).with_name("ch39-natural-two-source-cp-phase.json")
    cp_data = cp_file.read_bytes()
    require(sha256(cp_data).hexdigest() == CP_SHA, "fixed 9ed64b50 CKM certificate")
    source = json.loads(cp_data)
    require(source["source_phase_order"] == "p<q; Im(S_0p K_pq conjugate(S_0q))",
            "matching CKM orientation")
    require(source["positive_delta_branch"] and source["normalized_squared_mass_spectrum"]
            == ["0", "1/2500", "1"], "matching CKM model")
    return {
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "ckm_commit": "9ed64b5042f08634afeca9f28d9a99c6ff783d44",
        "ckm_certificate_sha256": CP_SHA,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "maximum_window_radius": RADIUS,
        "outward_denominator": SCALE,
        "count_ordinate_denominator": 2**COUNT_BITS,
        "ckm_closed_angles_radians": source["angle_box_closed"],
        "spectrum": source["normalized_squared_mass_spectrum"],
        "kernel_coordinate": "K_pq/sqrt(K_pp*K_qq), S_0p=S_0q=1",
        "exponential": "exp(+i*(gamma_(n+j)-gamma_n)*log(q/p))",
        "results": [summarize(case, observed, source)
                    for case, observed in zip(CASES, observations, strict=True)],
    }


def main():
    ctx.prec, ctx.threads = 160, 1
    print(json.dumps(report(window_evidence(*case) for case in CASES), indent=2))


if __name__ == "__main__":
    main()
