"""Certify bounded integer multiplicities for the original two-clock action."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import comb, lcm
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb, arb_mat, ctx


PUBLIC_COMMIT = "c532db6dc8cdab197f529a5371dfa4c83b9c6ef1"
SHORT_LOOPS = "ch39-two-joint-zeros-short-loop-action-cone.py"
REAL_FITS = "ch39-two-targets-plaquette-harmonic-cone.py"
SOURCES = {
    SHORT_LOOPS: "10d6170cf52d80eeb7828b588d8db79c2301b3eca89f17ad8ad703a5ecf75166",
    REAL_FITS: "511f8333f265addee4c8b258476cc5e8a0ef8631b21dcc807250ae8d9510b123",
}
MAX_WINDING = 55
HALF_SIZE = 4
MAX_COPIES = 2 * HALF_SIZE
NORMALIZER = lcm(*range(1, MAX_COPIES + 1))
SCALE = 10**10
READOUT_SCALE = 10**12
HEIGHT_BITS = 180
PAIR_BATCH = 1 << 18
INT64_MAX = np.iinfo(np.int64).max


def source(name):
    path = Path(__file__).resolve().with_name(name)
    assert sha256(path.read_bytes()).hexdigest() == SOURCES[name], path
    return run_path(str(path))


def refined_targets(baseline, clocks):
    endpoint_sign = baseline["hardy_z"]
    denominator = baseline["HEIGHT_DENOMINATOR"]
    angles, brackets = {}, {}
    for index, tick in baseline["HEIGHT_TICKS"].items():
        lower, upper = tick, tick + 1
        left_sign = endpoint_sign(arb(lower) / denominator)
        right_sign = endpoint_sign(arb(upper) / denominator)
        assert left_sign * right_sign < 0
        positive_left = left_sign > 0
        for bits in range(denominator.bit_length(), HEIGHT_BITS + 1):
            middle = lower + upper
            middle_sign = endpoint_sign(arb(middle) / (1 << bits))
            assert middle_sign > 0 or middle_sign < 0, (index, bits, middle)
            lower, upper = 2 * lower, 2 * upper
            if (middle_sign > 0) == positive_left:
                lower = middle
            else:
                upper = middle
        assert upper == lower + 1
        height = arb(lower).union(arb(upper)) / (1 << HEIGHT_BITS)
        angles[index] = tuple(height * clock for clock in clocks)
        brackets[index] = [lower, upper]
    return angles, brackets


def rounded_gradients(gradients):
    rows = [[0] * 4]
    for gradient in gradients:
        row = []
        for component in gradient:
            scaled = component * SCALE
            nearest = int((scaled.mid() + arb(1) / 2).floor().unique_fmpz())
            assert abs(scaled - nearest) < arb(1) / 2, (scaled, nearest)
            row.append(nearest)
        rows.append(row)
    return rows


def half_multisets(max_winding):
    half_count = comb(max_winding + HALF_SIZE, HALF_SIZE)
    halves = np.fromiter(
        combinations_with_replacement(range(max_winding + 1), HALF_SIZE),
        dtype=np.dtype((np.uint8, HALF_SIZE)),
        count=half_count,
    )
    copies = np.count_nonzero(halves, axis=1)
    assert len(halves) == half_count
    assert np.all(halves[:, :-1] <= halves[:, 1:])
    base = max_winding + 1
    keys = halves @ np.array([base**j for j in reversed(range(HALF_SIZE))], dtype=np.int64)
    assert np.all(keys[1:] > keys[:-1])
    expected_half = [comb(max_winding + n - 1, n) for n in range(HALF_SIZE + 1)]
    assert np.bincount(copies, minlength=HALF_SIZE + 1).tolist() == expected_half
    return halves, copies


def canonical_rectangles(halves, max_winding):
    """Partition exactly the pairs whose concatenated tuple is sorted."""
    left_order = np.argsort(halves[:, -1], kind="stable")
    left_max = halves[left_order, -1]
    right_min = halves[:, 0]  # Already sorted in lexicographic order.
    right_order = np.arange(len(halves), dtype=np.int64)

    def partition(low, high, left, right):
        if len(left) == 0 or len(right) == 0:
            return
        if low == high:
            yield left, right
            return
        middle = (low + high) // 2
        split_left = left_max.searchsorted(middle, side="right") - left[0]
        split_right = right_min.searchsorted(middle, side="right") - right[0]
        assert 0 <= split_left <= len(left) and 0 <= split_right <= len(right)
        if split_left and split_right < len(right):
            yield left[:split_left], right[split_right:]
        yield from partition(low, middle, left[:split_left], right[:split_right])
        yield from partition(middle + 1, high, left[split_left:], right[split_right:])

    # Use contiguous positions during the recursion, then recover original rows.
    return [(left_order[left], right) for left, right in
            partition(0, max_winding, right_order, right_order)]


def coverage(rectangles, halves, copies, max_winding):
    counts = [0] * (MAX_COPIES + 1)
    for left, right in rectangles:
        assert halves[left, -1].max() <= halves[right, 0].min()
        left_counts = np.bincount(copies[left], minlength=HALF_SIZE + 1).tolist()
        right_counts = np.bincount(copies[right], minlength=HALF_SIZE + 1).tolist()
        for first, first_count in enumerate(left_counts):
            for second, second_count in enumerate(right_counts):
                counts[first + second] += first_count * second_count
    assert counts == [comb(max_winding + n - 1, n) for n in range(MAX_COPIES + 1)]
    return counts


def scan_window(halves, copies, rectangles, sums, columns, limit):
    """Find the smallest integer norm in a closed window of normalized norms."""
    first, *rest = columns
    radius = (MAX_COPIES * limit) // NORMALIZER
    best, counts = None, [0, 0, 0]
    # Outside the window an integer score is at least limit + 1.
    other_lower = limit + 1
    for left, right in rectangles:
        right = right[np.argsort(sums[right, first], kind="stable")]
        right_coordinate = sums[right, first]
        centers = -sums[left, first]
        starts = right_coordinate.searchsorted(centers - radius, side="left")
        stops = right_coordinate.searchsorted(centers + radius, side="right")
        prefix = np.concatenate(([0], np.cumsum(stops - starts, dtype=np.int64)))
        counts[0] += int(prefix[-1])

        for start in range(0, int(prefix[-1]), PAIR_BATCH):
            ranks = np.arange(start, min(start + PAIR_BATCH, prefix[-1]), dtype=np.int64)
            row = prefix.searchsorted(ranks, side="right") - 1
            a = left[row]
            b = right[starts[row] + (ranks - prefix[row])]
            n = copies[a] + copies[b]
            cap = (n * limit) // NORMALIZER
            norm = np.abs(sums[a, first] + sums[b, first])
            keep = (n > 0) & (norm <= cap)
            counts[1] += int(np.count_nonzero(keep))
            a, b, n, cap, norm = (values[keep] for values in (a, b, n, cap, norm))
            for column in rest:
                norm = np.maximum(norm, np.abs(sums[a, column] + sums[b, column]))
                keep = norm <= cap
                a, b, n, cap, norm = (values[keep] for values in (a, b, n, cap, norm))
            counts[2] += len(norm)
            if len(norm):
                scores = norm * (NORMALIZER // n)
                i = int(scores.argmin())
                score = int(scores[i])
                if len(scores) > 1:
                    other_lower = min(other_lower, int(np.partition(scores, 1)[1]))
                if best is None or score < best[0]:
                    if best is not None:
                        other_lower = min(other_lower, best[0])
                    best = score, int(a[i]), int(b[i])
                else:
                    other_lower = min(other_lower, score)
    if best is None:
        return None, counts
    score, a, b = best
    padded = halves[a].tolist() + halves[b].tolist()
    assert padded == sorted(padded)
    return (score, other_lower, [k for k in padded if k]), counts


def minimum(halves, copies, rectangles, sums, gradients, columns, limit, max_unit, bounds):
    scaled_limit = limit * NORMALIZER * SCALE
    assert scaled_limit.denominator == 1 and 0 < scaled_limit < NORMALIZER * max_unit
    best, counts = scan_window(halves, copies, rectangles, sums, columns, int(scaled_limit))
    assert best is not None, (columns, limit)
    score, other_lower, windings = best
    assert NORMALIZER // 2 < score <= scaled_limit
    witness = [bounds(sum(gradients[k - 1][j] for k in windings) / len(windings),
                      READOUT_SCALE) for j in range(4)]
    witness_upper = max(abs(endpoint) for j in columns for endpoint in witness[j])
    true_other_lower = other_lower - NORMALIZER // 2
    assert Fraction(true_other_lower, NORMALIZER * SCALE) > Fraction(witness_upper, READOUT_SCALE)
    return {
        "components_zero_based": columns,
        "window_numerator": int(scaled_limit),
        "window_pair_counts": counts,
        "rounded_minimum_numerator": score,
        "strict_lower_numerator": score - NORMALIZER // 2,
        "witness_windings": windings,
        "witness_gradient_e12": witness,
        "strict_upper_e12": witness_upper,
        "other_actions_strict_lower_numerator": true_other_lower,
    }


def exact_dyadic(endpoint):
    mantissa, shift = map(int, endpoint.man_exp())
    if shift >= 0:
        return Fraction(mantissa << shift)
    return Fraction(mantissa, 1 << -shift)


def simplest_in_interval(lower, upper):
    """Find a candidate by the common continued fraction of the endpoints."""
    quotients = []
    while True:
        a = lower.numerator // lower.denominator
        if lower == a:
            value = lower
            break
        if a < upper.numerator // upper.denominator:
            value = Fraction(a + 1)
            break
        quotients.append(a)
        lower, upper = 1 / (upper - a), 1 / (lower - a)
    for a in reversed(quotients):
        value = a + 1 / value
    return value


def ratio(value):
    return [value.numerator, value.denominator]


def denominator_certificate(weight):
    lower, upper = exact_dyadic(weight.lower()), exact_dyadic(weight.upper())
    candidate = simplest_in_interval(lower, upper)
    p, q = ratio(candidate)
    # Recover the two Farey parents of the candidate by unimodularity.
    assert q > 1
    b = pow(p, -1, q)
    a = (p * b - 1) // q
    c, d = p - a, q - b
    left, right = Fraction(a, b), Fraction(c, d)
    assert c * b - a * d == 1
    assert left < lower <= candidate <= upper < right
    return {
        "coefficient_interval": [ratio(lower), ratio(upper)],
        "farey_parents": [ratio(left), ratio(right)],
        "interval_minimum_denominator": q,
    }


def rational_fit_bound(readings, gradients, support, targets):
    columns = [list(gradients[k - 1]) + [arb(1)] for k in support]
    matrix = arb_mat(list(zip(*columns, strict=True)))
    determinant = matrix.det()
    assert not determinant.contains(0)
    weights = matrix.inv() * arb_mat([[0], [0], [0], [0], [1]])
    weights = [weights[i, 0] for i in range(len(support))]
    assert all(weight > 0 for weight in weights)
    for index in targets:
        h11, h12, h22 = (
            sum(weight * component for weight, component in zip(weights, entries, strict=True))
            for entries in zip(*(readings[k][index][3:] for k in support), strict=True)
        )
        assert h11 > 0 and h11 * h22 - h12 * h12 > 0
    coefficients = [denominator_certificate(w) for w in weights]
    return {
        "support": support,
        "coefficients": coefficients,
        "common_denominator_at_least": max(c["interval_minimum_denominator"] for c in coefficients),
    }


def main():
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    ctx.prec, ctx.threads = 256, 1
    baseline, real_fits = source(SHORT_LOOPS), source(REAL_FITS)
    counts, histogram = real_fits["square_histogram"](baseline)
    clocks, _, published_guards = baseline["height_guards"]()
    angles, brackets = refined_targets(baseline, clocks)
    targets = real_fits["TARGETS"]
    assert tuple(angles) == targets

    halves, copies = half_multisets(MAX_WINDING)
    assert len(halves)**2 < INT64_MAX  # Range-prefix sums and pair indices.
    rectangles = canonical_rectangles(halves, MAX_WINDING)
    actions_by_size = coverage(rectangles, halves, copies, MAX_WINDING)
    assert sum(actions_by_size[1:]) == comb(MAX_WINDING + MAX_COPIES, MAX_COPIES) - 1
    assert sum(actions_by_size[1:]) == 3_872_894_696

    models = {}
    for model, powers in baseline["POWERS"].items():
        readings = real_fits["winding_readings"](baseline, counts, powers, angles, MAX_WINDING)
        gradients = [real_fits["stacked_gradient"](readings[k])
                     for k in range(1, MAX_WINDING + 1)]
        rounded = rounded_gradients(gradients)
        largest = max(abs(component) for row in rounded for component in row)
        # Covers half/full sums, search endpoints, n*limit, norm scores, and abs.
        assert (NORMALIZER * MAX_COPIES + 2 * MAX_COPIES) * largest < INT64_MAX
        integers = np.array(rounded, dtype=np.int64)
        sums = np.zeros((len(halves), 4), dtype=np.int64)
        for i in range(HALF_SIZE):
            sums += integers[halves[:, i]]

        wide = model == "fifteen_weight"
        queries = {
            "joint": ((0, 1, 2, 3), Fraction(64 if wide else 4)),
            str(targets[0]): ((0, 1), Fraction(1, 16 if wide else 64)),
            str(targets[1]): ((2, 3), Fraction(1, 16 if wide else 32)),
        }
        minima = {
            name: minimum(halves, copies, rectangles, sums, gradients, columns, initial,
                          largest, baseline["bounds"])
            for name, (columns, initial) in queries.items()
        }
        support = real_fits["MODELS"][model]["strict_minima"]
        models[model] = {
            "character_powers": powers,
            "max_abs_rounded_component": largest,
            "rounded_gradients_by_winding_with_zero": rounded,
            "minimum_normalized_gradient_infinity_norm": minima,
            "fixed_support_rational_fit": rational_fit_bound(readings, gradients, support, targets),
        }

    print(baseline["encode"]({
        "public_commit": PUBLIC_COMMIT,
        "source_sha256": SOURCES,
        "edge_sha256": baseline["EDGE_SHA256"],
        "square_histogram_sha256": histogram["sha256"],
        "targets": targets,
        "published_height_denominator": baseline["HEIGHT_DENOMINATOR"],
        "published_height_certificates": published_guards,
        "refined_height_denominator": 1 << HEIGHT_BITS,
        "refined_height_brackets": brackets,
        "arb_precision_bits": ctx.prec,
        "arb_threads": ctx.threads,
        "max_winding": MAX_WINDING,
        "max_copies": MAX_COPIES,
        "halves_including_zero": len(halves),
        "canonical_rectangles": len(rectangles),
        "canonical_counts_by_copy_number_including_empty": actions_by_size,
        "nonempty_actions": sum(actions_by_size[1:]),
        "gradient_rounding_scale": SCALE,
        "norm_denominator": NORMALIZER * SCALE,
        "witness_gradient_scale": READOUT_SCALE,
        "models": models,
    }))


if __name__ == "__main__":
    main()
