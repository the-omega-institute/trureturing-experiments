#!/usr/bin/env python3
"""Exact shot-279 certificate for the score-preserving 52 ppm law.

The pinned anchor floor and the predictable comparison through shot 84
are supplied by the accepted direct converse and R151, respectively.
This file has no input files. It reconstructs the anchor floor from its
pinned dyadic root and sums the R152 positive part with integer masses.
"""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import comb, lcm
import json

HORIZON = 279
DEPTH = 84
THETA = F(100061, 100000)
THRESHOLD = F(1, 20)
GRID = 10**24
ANCHOR_RADIUS = F(52363, 10**9)
TARGET_RADIUS = F(13, 250000)
ANCHOR_ROOT = F(int("1cccccc43c194d", 16), 2**53)
ALLOWANCE = F(128 + 277 * 32, 2**48)
ANCHOR_FLOOR = (1 - ANCHOR_ROOT - ALLOWANCE) / 2
CERTIFIED_NUMERATOR = 49968359695200876932667

LOW = F(6, 125) + ANCHOR_RADIUS
HIGH = F(14, 125) - ANCHOR_RADIUS
NEUTRAL = F(21, 25)
DELTA = ANCHOR_RADIUS - TARGET_RADIUS
A = F(14, 125) - TARGET_RADIUS
B = F(6, 125) + TARGET_RADIUS
PHI = DELTA / (A - B)
C = (A + B) * PHI
KAPPA = DELTA + 2 * C
ZERO = F(0)
P = (LOW, HIGH, NEUTRAL, ZERO)
Q0 = (LOW - C, HIGH, NEUTRAL, C)
U = (LOW - A * PHI, HIGH - B * PHI, NEUTRAL, C)
Q = (LOW - C, HIGH - DELTA, NEUTRAL - C, KAPPA)
G = (LOW - DELTA, HIGH, NEUTRAL, DELTA)
SPLIT = (C - DELTA, DELTA, C, DELTA)


def terminal_decoder(anchor, target):
    """Common kernels for the inner terminal source rows P and G."""
    losses = tuple(max(p - q, ZERO) for p, q in zip(anchor, target))
    gains = tuple(max(q - p, ZERO) for p, q in zip(anchor, target))
    moved = sum(losses)
    assert sum(gains) == moved <= DELTA
    assert all(LOW * loss <= DELTA * p for loss, p in zip(losses, anchor))
    fill_mass = 1 - LOW * moved / DELTA
    assert fill_mass >= 1 - LOW > 0
    fill = tuple((p - LOW * loss / DELTA) / fill_mass for p, loss in zip(anchor, losses))
    low_row = tuple(loss / DELTA + (1 - moved / DELTA) * w for loss, w in zip(losses, fill))
    star_row = tuple(gain / DELTA + (1 - moved / DELTA) * w for gain, w in zip(gains, fill))
    return (low_row, fill, fill, star_row)


def mixture(weights, rows):
    return tuple(sum(weight * value for weight, value in zip(weights, column))
                 for column in zip(*rows))


def check_decoder():
    # Test transports below and at the outflow bound, including a gain on
    # an outcome with zero anchor mass. The row proof is given separately.
    for mass in (ZERO, DELTA / 2, DELTA):
        anchor = (LOW / 3, 2 * LOW / 3, 1 - LOW, ZERO)
        target = (anchor[0] - mass / 3, anchor[1] - 2 * mass / 3, 1 - LOW, mass)
        inner = terminal_decoder(anchor, target)
        assert all(sum(row) == 1 and min(row) >= 0 for row in inner)
        outer_star = mixture(tuple(weight / KAPPA for weight in SPLIT), inner)
        outer = (*inner[:3], outer_star)
        assert mixture(P, inner) == mixture(P, outer) == anchor
        assert mixture(G, inner) == mixture(Q, outer) == target
        for index, star in enumerate(outer_star):
            regular_term = sum(weight * row[index] for weight, row in zip(SPLIT[:3], inner[:3]))
            assert KAPPA * star == regular_term + DELTA * inner[3][index]


def count_cells(anchor, proxy, length):
    """Yield one regular count cell with unweighted masses and multiplicity."""
    anchor_powers = [[p**i for i in range(length + 1)] for p in anchor]
    proxy_powers = [[q**i for i in range(length + 1)] for q in proxy]
    for low in range(length + 1):
        for high in range(length - low + 1):
            neutral = length - low - high
            counts = (low, high, neutral)
            p = anchor_powers[0][low] * anchor_powers[1][high] * anchor_powers[2][neutral]
            q = proxy_powers[0][low] * proxy_powers[1][high] * proxy_powers[2][neutral]
            yield counts, p, q, comb(length, low) * comb(length - low, high)


def positive_part(anchor, first, middle, suffix, terminal, pre_count, post_count, theta):
    """Return integer signed mass over the shared denominator to horizon power."""
    # Star words have zero anchor mass. For a fixed suffix cell, the
    # participating prefix cells lie above one rational ratio cutoff.
    # Fixed-scale integer quotients partition the comparison. Exact
    # cross-products resolve every cell in the same quotient as the cutoff.
    ratio_scale = 10**34
    prefix = []
    for _, p, q, mult in count_cells(anchor, middle, pre_count):
        for initial, final in product(range(3), repeat=2):
            p_word = p * anchor[initial] * anchor[final]
            q_word = q * first[initial] * terminal[final]
            prefix.append((p_word * ratio_scale // q_word, p_word * mult, q_word * mult))
    prefix.sort()
    keys = [key for key, _, _ in prefix]
    p_tail = [0] * (len(prefix) + 1)
    q_tail = [0] * (len(prefix) + 1)
    for i in range(len(prefix) - 1, -1, -1):
        _, p, q = prefix[i]
        p_tail[i] = p_tail[i + 1] + p
        q_tail[i] = q_tail[i + 1] + q

    mass = ambiguity_checks = suffix_cells = positive_blocks = 0
    for (low, high, _), p, q, mult in count_cells(anchor, suffix, post_count):
        p_factor, q_factor = theta.denominator * p, theta.numerator * q
        cutoff = q_factor * ratio_scale // p_factor
        start_equal = bisect_left(keys, cutoff)
        start_above = bisect_right(keys, cutoff, lo=start_equal)
        signed = p_factor * p_tail[start_above] - q_factor * q_tail[start_above]
        selected = len(prefix) - start_above
        for i in range(start_equal, start_above):
            _, prefix_p, prefix_q = prefix[i]
            residual = p_factor * prefix_p - q_factor * prefix_q
            ambiguity_checks += 1
            if residual > 0:
                signed += residual
                selected += 1
        mass += mult * signed
        suffix_cells += 1
        if high == post_count - low:
            positive_blocks += selected
    return mass, dict(prefix_cells=len(prefix), suffix_cells=suffix_cells,
                      exact_boundary_comparisons=ambiguity_checks,
                      summed_prefix_suffix_cells=positive_blocks)


def binomial_tail(n, p):
    return sum(comb(n, j) * p**j * (1 - p)**(n - j) for j in range(17, n + 1))


def enclosure(x):
    lo, remainder = divmod(x.numerator * GRID, x.denominator)
    return [lo, lo + bool(remainder)]


def integer_digest(x):
    return sha256(x.to_bytes((x.bit_length() + 7) // 8, "big")).hexdigest()


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    assert ANCHOR_ROOT == F(8106479185566029, 9007199254740992)
    assert ANCHOR_FLOOR == F(900720068887219, 18014398509481984)
    assert ANCHOR_FLOOR - THRESHOLD == F(717065599, 90071992547409920)
    assert TARGET_RADIUS * 10**6 == 52
    assert (DELTA, C, KAPPA) == (F(363, 10**9), F(363, 399350000), F(17419281, 7987000000000))
    assert all(sum(row) == 1 and min(row) >= 0 for row in (P, Q0, U, Q, G))
    assert sum(SPLIT) == KAPPA and min(SPLIT) > 0
    assert tuple(q + transfer for q, transfer in zip((*Q[:3], ZERO), SPLIT)) == G
    check_decoder()

    star_numerator = sum(weight * ANCHOR_FLOOR for weight in SPLIT[:3])
    star_error = star_numerator / KAPPA
    assert star_numerator == 2 * C * ANCHOR_FLOOR == F(46708769286580071, 513860717482973593600000)
    assert star_error / ANCHOR_FLOOR == F(40000, 47987)
    assert star_error == F(562950043054511875, 13507139707414249472)
    prefix_regular = (1 - C)**DEPTH * (1 - KAPPA)**(HORIZON - DEPTH - 1)
    old_mean = prefix_regular * (1 - KAPPA) * ANCHOR_FLOOR
    repaired_mean = prefix_regular * (1 - DELTA) * ANCHOR_FLOOR
    assert old_mean + prefix_regular * KAPPA * star_error == repaired_mean < THRESHOLD

    post = HORIZON - DEPTH - 1
    denominator = lcm(*(value.denominator for row in (P, Q0, U, Q, G) for value in row))
    assert denominator == 15974000000000
    rows = [tuple(int(value * denominator) for value in row[:3]) for row in (P, Q0, U, Q, G)]
    assert rows[0][1] * rows[3][2] > rows[0][2] * rows[3][1]
    signed, counts = positive_part(*rows, DEPTH - 1, post, THETA)
    cap_tv = sum(abs(q - u) for q, u in zip(Q, U)) / 2
    assert cap_tv == KAPPA - C
    penalty = cap_tv * sum(binomial_tail(n, HIGH) + binomial_tail(n, LOW)
                           for n in range(17, DEPTH))
    positive = F(signed, THETA.denominator * denominator**HORIZON)
    bound = (ANCHOR_FLOOR - positive) / THETA - penalty
    assert enclosure(positive) == [1073264452454274881, 1073264452454274882]
    assert enclosure(penalty) == [94244470850802828, 94244470850802829]
    assert enclosure(bound) == [CERTIFIED_NUMERATOR, CERTIFIED_NUMERATOR + 1]
    assert F(CERTIFIED_NUMERATOR, GRID) < bound < THRESHOLD
    assert counts["summed_prefix_suffix_cells"] == 6265350

    output = {
        "anchor": {
            "radius": str(ANCHOR_RADIUS), "floor": str(ANCHOR_FLOOR),
            "root_exact": str(ANCHOR_ROOT), "allowance": str(ALLOWANCE),
            "margin": str(ANCHOR_FLOOR - THRESHOLD),
        },
        "terminal": {
            "symbol_order": ["low", "high", "neutral", "star"],
            "delta": str(DELTA), "c": str(C), "kappa": str(KAPPA),
            "G": list(map(str, G)), "split_masses": list(map(str, SPLIT)),
            "split_probabilities": [str(mass / KAPPA) for mass in SPLIT],
            "original_star_error": "0", "required_star_error": str(star_error),
            "star_error_over_anchor_floor": str(star_error / ANCHOR_FLOOR),
            "original_violation": str(star_numerator),
            "old_scalar_proxy_mean": enclosure(old_mean),
            "repaired_scalar_proxy_mean": enclosure(repaired_mean),
            "repaired_scalar_shortfall": enclosure(THRESHOLD - repaired_mean),
        },
        "certificate": {
            "target_radius": str(TARGET_RADIUS), "horizon": HORIZON, "depth": DEPTH,
            "theta": str(THETA), "grid": GRID, "positive_part": enclosure(positive),
            "positive_part_numerator_sha256_unsigned_big_endian": integer_digest(positive.numerator),
            "positive_part_denominator_sha256_unsigned_big_endian": integer_digest(positive.denominator),
            "cap_penalty": enclosure(penalty), "bound": enclosure(bound),
            "gap_to_threshold": enclosure(THRESHOLD - bound),
            "certified_lower_bound": f"{CERTIFIED_NUMERATOR}/{GRID}",
            "threshold_minus_certified_lower_bound": str(THRESHOLD - F(CERTIFIED_NUMERATOR, GRID)),
            **counts,
        },
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
