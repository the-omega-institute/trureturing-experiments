"""Verify the finite two-height reading table with registered duration."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
DEFAULT_PLAN = ROOT / "native-seam-turn-height-635-plan.json"
PLAN_HASH = "387b0e168e2949d9104e80b5891cea23d02bf0d9f52e24befd650f4480fe8fed"


def harmonic_pieces(profile):
    """Cover each leg by monotone pieces and intervals enclosing its stationary points."""
    pieces = []
    for start, stop, center, amplitude, phase in profile:
        angle = 2 * stop - phase
        cosine, sine = amplitude * angle.cos(), amplitude * angle.sin()
        backward_phase = arb.atan2(sine, cosine)
        assert amplitude > 0 and 0 <= start.lower() and stop.upper() < 4
        assert backward_phase.abs_upper() <= arb.pi().upper()
        left, right = start.lower(), stop.upper()
        cursor = left
        for index in range(-5, 6):
            stationary = (backward_phase + index * arb.pi()) / 2
            low = stationary.lower().max(left).lower()
            high = stationary.upper().min(right).upper()
            if low > high:
                continue
            assert cursor <= low
            if cursor < low:
                pieces.append(monotone(cursor, low, center, cosine, sine))
            pieces.append((low, high, center, cosine, sine, None))
            cursor = high
        if cursor < right:
            pieces.append(monotone(cursor, right, center, cosine, sine))
    return pieces


def monotone(left, right, center, cosine, sine):
    angle = left + right
    slope_sign = -cosine * angle.sin() + sine * angle.cos()
    assert slope_sign > 0 or slope_sign < 0
    return left, right, center, cosine, sine, slope_sign > 0


def evaluate(piece, distance):
    _, _, center, cosine, sine, _ = piece
    angle = 2 * distance
    return center + cosine * angle.cos() + sine * angle.sin()


def inverse_clamped(piece, height):
    left, right, _, _, _, increasing = piece
    for _ in range(68):
        midpoint = (left + right) / 2
        value = evaluate(piece, midpoint)
        if not (value < height or value > height):
            break
        if (value < height) == increasing:
            left = midpoint
        else:
            right = midpoint
    return left.lower(), right.upper()


def preimage(pieces, low_height, high_height):
    intervals = []
    for piece in pieces:
        left, right, _, _, _, increasing = piece
        if increasing is None:
            if evaluate(piece, left.union(right)).overlaps(low_height.union(high_height)):
                intervals.append((left, right))
            continue
        first, last = evaluate(piece, left), evaluate(piece, right)
        minimum, maximum = (first, last) if increasing else (last, first)
        if maximum < low_height or minimum > high_height:
            continue
        above, below = (low_height, high_height) if increasing else (high_height, low_height)
        low = inverse_clamped(piece, above)[0]
        high = inverse_clamped(piece, below)[1]
        assert low <= high
        intervals.append((low, high))
    return intervals


def main(ratio_text, margin_text, plan_path):
    ctx.prec = 180
    with redirect_stdout(StringIO()):
        source = run_path(str(ROOT / "native-seam-turn-single-height.py"))
    helper = run_path(str(ROOT / "native-seam-turn-height-reachability.py"))
    alpha, beta, short, long = (source[key] for key in ("alpha", "beta", "L", "R"))
    lengths = short, short, long
    backward = helper["backward_profile"]
    height_range = helper["height_range"]
    profiles = [backward(source["Flegs"], (alpha, beta)),
                backward(source["Dlegs"], (beta, alpha)),
                backward(source["Qlegs"], (alpha, beta, alpha))]
    pieces = [harmonic_pieces(profile) for profile in profiles]

    plan_bytes = plan_path.read_bytes()
    plan_hash = sha256(plan_bytes).hexdigest()
    if plan_path.resolve() == DEFAULT_PLAN:
        assert plan_hash == PLAN_HASH
    plan = json.loads(plan_bytes)
    ratio, error = arb(ratio_text), arb(1) / 20000
    margin = arb(margin_text)
    assert margin > 2 * error
    bands = plan["bands"]
    if "cells" in plan:
        assert ratio == arb(plan["ratio"]) or ratio_text == plan["ratio"]
        cells = plan["cells"]
    else:
        assert plan["duration_cells"] == 64
        cells = [(6692, row) for row in plan["plans"]]
    duration_cells = len(cells)
    height_scale = plan.get("height_scale", 20000)
    first_scale = plan.get("first_scale", plan.get("time_scale", 20000))
    second_scale = plan.get("second_scale", plan.get("time_scale", 20000))
    assert duration_cells == 64 and bands
    assert type(first_scale) is int and first_scale > 0
    assert type(height_scale) is int and height_scale > 0
    assert type(second_scale) is int and second_scale > 0
    assert all(type(edge) is int for band in bands for edge in band)
    assert bands[0][0] == -height_scale and bands[-1][1] == height_scale
    assert all(end == next_start for (_, end), (next_start, _) in zip(bands, bands[1:]))
    assert all(start < end for start, end in bands)
    preimages = [[preimage(profile, arb(start) / height_scale - error, arb(end) / height_scale + error)
                  for profile in pieces] for start, end in bands]

    earliest = long / ratio
    first_indices = set()
    first_only = 0
    minimum_margin = arb(2)
    for cell, (first_index, row) in enumerate(cells):
        assert type(first_index) is int
        first = arb(first_index) / first_scale
        assert earliest > first > 0
        if first_index not in first_indices:
            for profile in profiles:
                image = height_range(profile, first, ratio * first)
                assert image.lower() - error > -1 and image.upper() + error < 1
            first_indices.add(first_index)
        assert len(row) == len(bands)
        t0 = (earliest + (short - earliest) * cell / duration_cells).lower()
        t1 = (earliest + (short - earliest) * (cell + 1) / duration_cells).upper()
        for band, (initial, index) in enumerate(zip(preimages, row)):
            candidates = []
            for length, intervals in zip(lengths, initial):
                low = first.max(length - ratio * (t1 - first)).lower()
                high = (ratio * first).min(length - (t0 - first)).upper()
                clipped = [(left.max(low).lower(), right.min(high).upper())
                           for left, right in intervals]
                candidates.append([(left, right) for left, right in clipped if left <= right])
            if index == 0:
                assert not candidates[2] or not any(candidates[:2]), (cell, band)
                first_only += 1
                continue
            assert type(index) is int
            second = arb(index) / second_scale
            assert 0 < second < first
            elapsed = first - second
            images = []
            for profile, length, intervals in zip(profiles, lengths, candidates):
                route = []
                for left, right in intervals:
                    low = second.max(left - ratio * elapsed).max(length - ratio * (t1 - second)).lower()
                    high = (ratio * second).min(right - elapsed).min(length - (t0 - second)).upper()
                    if low <= high:
                        image = height_range(profile, low, high)
                        if image is not None:
                            route.append(image)
                images.append(route)
            for one in images[0] + images[1]:
                for two in images[2]:
                    gap = (two.lower() - one.upper()).max(one.lower() - two.upper()).lower()
                    assert gap > margin, (cell, band, index, str(gap))
                    minimum_margin = minimum_margin.min(gap).lower()
    if "plans" in plan:
        assert first_only == 99542
    print(f"PASS at speed ratio {ratio_text}: {duration_cells} × {len(bands)} cells, "
          f"{first_only} first-only, {duration_cells * len(bands) - first_only} with a second reading")
    print(f"Second-height separation exceeds {margin_text}. Plan SHA-256 {plan_hash}")
    print(f"First-time indices {sorted(first_indices)}, verified minimum margin at least {minimum_margin}")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--ratio", default="127/20")
    parser.add_argument("--margin", default="0.0002")
    parser.add_argument("--plan", type=Path, default=DEFAULT_PLAN)
    args = parser.parse_args()
    main(args.ratio, args.margin, args.plan)
