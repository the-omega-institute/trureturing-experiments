#!/usr/bin/env python3
"""Certify the signed Wilson windows by testing whole height intervals."""

import argparse
import json
import re
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path

import flint
from flint import acb, arb, ctx

DENOMINATOR = 10**15
LOW = 6790266
HIGH = 6790273
HEIGHT = 10**7
COUNT_GUARD = 2**24
ROOT_GUARD = 2**78
PRIOR_CENSUS = "ch39-periodic-scalars-hundred-million-nearest.md"
PRIOR_SHA256 = "730d5c87a251ac77b8d6b7c23c0115b4c95de964deb1ff4b7eef887044287376"
PRIOR_HEIGHT = 10**8
PRIOR_LAST_K = 886120
PRIOR_COUNT = 248008025
PRIOR_ROOT_GRID = 2**72


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


@cache
def count(height):
    require(height.is_exact() and height.is_finite(), "strip count requires a finite exact height")
    result = height.zeta_nzeros()
    integer = result.unique_fmpz()
    require(result.is_finite() and integer is not None, f"inconclusive strip count at {height}: {result}")
    return int(integer)


def excludes_zero(value):
    return value.is_finite() and not value.contains(0)


def hardy_z(height):
    half = arb(1) / 2
    phase = acb(half / 2, height / 2).lgamma().imag - height * arb.pi().log() / 2
    return (acb(0, phase).exp() * acb(half, height).zeta()).real


def guards(left, right):
    """Exact dyadic heights strictly outside both supplied balls."""
    left_tick = int((left * ROOT_GUARD).lower().floor().fmpz()) - 1
    right_tick = int((right * ROOT_GUARD).upper().ceil().fmpz()) + 1
    lo, hi = arb(left_tick) / ROOT_GUARD, arb(right_tick) / ROOT_GUARD
    require(lo.is_exact() and hi.is_exact() and lo < left and right < hi,
            "failed to construct strict dyadic guards")
    return lo, hi, left_tick, right_tick


def bounded_window(k, d_min, d_max, slope, height):
    left, right = (k - d_max) / slope, (k - d_min) / slope
    require(left.is_finite() and right.is_finite(), f"nonfinite endpoints at k={k}")
    left, right = max(arb(0), left.lower()), min(height, right.upper())
    if left <= right:
        return left, right


def root_witness(k, ordinal, d_min, d_max, slope, height):
    # The proposed ordinate is checked against independent strip counts.
    zero = acb.zeta_zero(ordinal)
    require(zero.is_finite() and zero.real == arb(1) / 2, f"unresolved zero {ordinal}: {zero}")
    lo, hi, lo_tick, hi_tick = guards(zero.imag, zero.imag)
    root = lo.union(hi)
    lo_count, hi_count = count(lo), count(hi)
    require(lo_count < ordinal <= hi_count, f"ordinal {ordinal} outside its count guards")
    phase = k - slope * root
    if root > height or phase < d_min or phase > d_max:
        return None
    require(0 < root and root < height and d_min < phase < d_max,
            f"zero {ordinal} may touch a closed boundary at k={k}: height={root}, d={phase}")
    hardy_witness = None
    if hi_count - lo_count == 1:
        z_left, z_right = hardy_z(lo), hardy_z(hi)
        require(z_left.is_finite() and z_right.is_finite() and z_left * z_right < 0,
                f"unresolved Hardy Z sign change for zero {ordinal}: {z_left}, {z_right}")
        hardy_witness = [z_left.str(25), z_right.str(25)]
    return {
        "first_ordinal_in_guard": lo_count + 1,
        "k": k,
        "d_sign": 1 if phase > 0 else -1,
        "d_ball": phase.str(25),
        "height_guard_numerators": [lo_tick, hi_tick],
        "height_guard_denominator": ROOT_GUARD,
        "strip_counts": [lo_count, hi_count],
        "hardy_z_balls": hardy_witness,
    }


def geometry():
    theta_724 = (1 - arb(724) / 1734).acos()
    theta_804 = (1 - arb(804) / 1734).acos()
    slope = (theta_804 - theta_724) / (2 * arb.pi())
    low, high = arb(LOW) / DENOMINATOR, arb(HIGH) / DENOMINATOR
    half = arb(1) / 2
    require(slope > 0 and 0 < low < high < half, "invalid slope or signed windows")
    return slope, low, high


def cutoff_counts(height):
    prefix = count(height)
    margin = arb(1) / COUNT_GUARD
    counts = [count(height - margin), prefix, count(height + margin)]
    require(counts == [prefix] * 3, f"cutoff crosses a zero: {counts}")
    return counts


def scan(height, first, last):
    slope, low, high = geometry()
    half = arb(1) / 2
    require(high / slope < half and count(arb(0)) == count(half) == 0, "cannot exclude k=0")

    cutoff = int(height.fmpz())
    endpoint_counts = cutoff_counts(height)
    top_integer = (slope * height + high).floor().unique_fmpz()
    require(top_integer is not None, "cannot certify last integer k")
    top = int(top_integer)
    last = top if last is None else last
    require(0 <= first <= last <= top, f"require 0 <= k-from <= k-through <= {top}")
    last_box_below_cutoff = (top + high) / slope < height
    next_box_above_cutoff = (top + 1 - high) / slope > height
    require(next_box_above_cutoff, "cannot exclude the next integer k")

    methods = Counter()
    if first == 0:
        methods["zero_cell_strip_count"] = 1
    hit = None
    searched_through = last
    for k in range(max(1, first), last + 1):
        wide = bounded_window(k, -high, high, slope, height)
        require(wide is not None, f"empty wide enclosure at k={k}")
        if excludes_zero(acb(half, wide[0].union(wide[1])).zeta()):
            methods["whole_zeta_cells"] += 1
            continue

        methods["split_cells"] += 1
        # Descending d is increasing height, so the first certified hit comes first.
        for d_min, d_max in ((low, high), (-high, -low)):
            narrow = bounded_window(k, d_min, d_max, slope, height)
            if narrow is None:
                methods["empty_sign_boxes"] += 1
                continue
            left, right = narrow
            if excludes_zero(acb(half, left.union(right)).zeta()):
                methods["signed_zeta_boxes"] += 1
                continue
            lo, hi, _, _ = guards(left, right)
            lo_count, hi_count = count(lo), count(hi)
            require(lo_count <= hi_count, f"invalid strip counts at k={k}")
            methods["signed_strip_count_boxes"] += 1
            for ordinal in range(lo_count + 1, hi_count + 1):
                hit = root_witness(k, ordinal, d_min, d_max, slope, height)
                if hit is not None:
                    break
            if hit is not None:
                searched_through = k
                break
        if hit is not None:
            break

    return {
        "status": "hit" if hit else "excluded",
        "height": cutoff,
        "prefix_count_with_multiplicity": endpoint_counts[1],
        "cutoff_count_guard_denominator": COUNT_GUARD,
        "cutoff_guard_counts": endpoint_counts,
        "lowest_guard_counts": [0, 0],
        "slope_ball": slope.str(36),
        "window_numerators": [[-HIGH, -LOW], [LOW, HIGH]],
        "window_denominator": DENOMINATOR,
        "vH_ball": (slope * height).str(26),
        "last_box_below_cutoff": last_box_below_cutoff,
        "next_box_above_cutoff": next_box_above_cutoff,
        "last_k": top,
        "searched_k_inclusive": [first, searched_through],
        "complete_prefix_excluded": hit is None and first == 0 and last == top,
        "methods": dict(sorted(methods.items())),
        "first_hit_in_segment": hit,
        "precision_bits": ctx.prec,
        "flint_version": flint.__FLINT_VERSION__,
        "python_flint_version": flint.__version__,
    }


def check_prior_census():
    """Verify the signed comparison for the 17 hits in the published wider census."""
    source = Path(__file__).with_name(PRIOR_CENSUS).read_bytes()
    require(sha256(source).hexdigest() == PRIOR_SHA256, "prior census digest mismatch")
    rows = re.findall(r"^\| (\d+) \| (\d+) \| (\d+) \| .*? \|$", source.decode("utf-8"), re.M)
    require(len(rows) == 17 and len({row[0] for row in rows}) == 17, "incomplete prior census")

    slope, low, high = geometry()
    height = arb(PRIOR_HEIGHT)
    radius = arb(578) / 10**10
    require(high < radius, "signed windows must be inside the prior census band")
    require((PRIOR_LAST_K + radius) / slope < height < (PRIOR_LAST_K + 1 - radius) / slope,
            "cannot join the prior and extension height ranges")
    counts = cutoff_counts(height)
    require(counts == [PRIOR_COUNT] * 3, "prior cutoff count mismatch")
    hits = []
    for row in rows:
        ordinal, k, left_tick = map(int, row)
        right_tick = left_tick + 3
        left, right = arb(left_tick) / PRIOR_ROOT_GRID, arb(right_tick) / PRIOR_ROOT_GRID
        counts_at_hit = [count(left), count(right)]
        require(counts_at_hit == [ordinal - 1, ordinal], f"unresolved prior ordinal {ordinal}")
        d = k - slope * left.union(right)
        require(d.is_finite() and (abs(d) < low or high < abs(d)),
                f"prior ordinal {ordinal} may enter a signed window: {d}")
        hits.append({"ordinal": ordinal, "k": k, "d_ball": d.str(22),
                     "height_guard_numerators": [left_tick, right_tick],
                     "strip_counts": counts_at_hit})
    return {"prior_source_sha256": PRIOR_SHA256, "height": PRIOR_HEIGHT,
            "covered_k_inclusive": [0, PRIOR_LAST_K], "cutoff_guard_counts": counts,
            "wide_radius_cycles": "5.78e-8", "height_guard_denominator": PRIOR_ROOT_GRID,
            "all_17_wide_hits_outside_signed_windows": hits, "extension_starts_at_k": PRIOR_LAST_K + 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=HEIGHT, help="positive integer cutoff")
    parser.add_argument("--k-from", type=int, default=0, help="first integer k, inclusive")
    parser.add_argument("--k-through", type=int, help="last integer k, inclusive")
    parser.add_argument("--check-prior-census", action="store_true",
                        help="recheck signed angles of the published 17 wide-window hits")
    args = parser.parse_args()
    if args.height < 1:
        parser.error("--height must be positive")
    ctx.prec = 144
    ctx.threads = 1
    if args.check_prior_census:
        if args.height != HEIGHT or args.k_from != 0 or args.k_through is not None:
            parser.error("--check-prior-census takes no height or segment arguments")
        result = check_prior_census()
    else:
        result = scan(arb(args.height), args.k_from, args.k_through)
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
