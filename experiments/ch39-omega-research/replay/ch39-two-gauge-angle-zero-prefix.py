"""Certify the four signed Wilson angle boxes through zeta height 10**8."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import flint
from flint import acb, arb, ctx


HEIGHT_CAP = 10**8
ZERO_COUNT = 248_008_025
WINDINGS = 886_121
SEGMENTS = 32
BITS = 112
DENOMINATOR = 10**15
ABSOLUTE_WINDOWS = {
    "29/21": (6_790_266, 6_790_273),
    "29/15": (2_281_899, 2_281_901),
}


def bounds(segment):
    return (segment - 1) * WINDINGS // SEGMENTS, segment * WINDINGS // SEGMENTS - 1


def clock():
    theta_724 = (1 - arb(724) / 1734).acos()
    theta_804 = (1 - arb(804) / 1734).acos()
    return (theta_804 - theta_724) / (2 * arb.pi())


def set_context():
    ctx.prec = BITS
    ctx.threads = 1


def prefix_inputs():
    set_context()
    v = clock()
    radius = arb(max(hi for _, hi in ABSOLUTE_WINDOWS.values())) / DENOMINATOR
    if not (v > 0 and radius < arb(1) / 2
            and WINDINGS - 1 + radius < HEIGHT_CAP * v < WINDINGS - radius):
        raise ArithmeticError("Could not certify the winding bounds")
    count = arb(HEIGHT_CAP).zeta_nzeros()
    if not count.is_exact() or count.unique_fmpz() != ZERO_COUNT:
        raise ArithmeticError(f"Unexpected exact upper zero count: {count}")
    return {
        "height_cap": HEIGHT_CAP,
        "positive_nontrivial_zeros_counted_with_multiplicity": ZERO_COUNT,
        "inclusive_k": [0, WINDINGS - 1],
        "v_times_height_cap": (v * HEIGHT_CAP).str(30),
        "absolute_windows": ABSOLUTE_WINDOWS,
        "window_denominator_in_turns": DENOMINATOR,
        "precision_bits": BITS,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
    }


def excludes_zero(k, offset, v):
    height = (k - offset) / v
    value = acb(arb(1) / 2, height).zeta()
    return value.is_finite() and abs(value) > 0


def segment_certificate(segment):
    set_context()
    v = clock()
    radius = arb(max(hi for _, hi in ABSOLUTE_WINDOWS.values())) / DENOMINATOR
    wide = (-radius).union(radius)
    windows = []
    for branch, (lo, hi) in ABSOLUTE_WINDOWS.items():
        positive = (arb(lo) / DENOMINATOR).union(arb(hi) / DENOMINATOR)
        windows.extend(((branch, "-", -positive), (branch, "+", positive)))

    lo, hi = bounds(segment)
    split = []
    unresolved = []
    narrow_pass = 0
    for k in range(lo, hi + 1):
        # At k=0 a negative offset is required for a positive height.
        hull = wide if k else (-radius).union(arb(0))
        if excludes_zero(k, hull, v):
            continue
        split.append(k)
        for branch, sign, offset in windows:
            if k == 0 and sign == "+":
                continue
            if excludes_zero(k, offset, v):
                narrow_pass += 1
            else:
                unresolved.append([k, branch, sign])

    index_count = hi - lo + 1
    empty = 2 if lo == 0 else 0
    narrow_checks = narrow_pass + len(unresolved)
    wide_pass = index_count - len(split)
    wide_windows = 4 * wide_pass - (empty if 0 not in split else 0)
    return {
        "segment": segment,
        "inclusive_k": [lo, hi],
        "windings": index_count,
        "empty_positive_height_windows": empty,
        "wide_pass": wide_pass,
        "wide_split": len(split),
        "split_k_sha256": sha256("".join(f"{k}\n" for k in split).encode("ascii")).hexdigest(),
        "narrow_checks": narrow_checks,
        "narrow_pass": narrow_pass,
        "excluded_windows": wide_windows + narrow_pass,
        "unresolved": unresolved,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1))
    parser.add_argument("--jobs", type=int, default=1, metavar="N",
                        help="maximum concurrent numerical processes for a full replay")
    parser.add_argument("--compare", type=Path, metavar="JSON",
                        help="compare with the published certificate")
    args = parser.parse_args()
    if not 1 <= args.jobs <= SEGMENTS or (args.segment and args.jobs != 1):
        parser.error("--jobs must be 1..32 and applies to full replay")

    inputs = prefix_inputs()
    selected = (args.segment,) if args.segment else range(1, SEGMENTS + 1)
    if args.jobs == 1:
        rows = [segment_certificate(segment) for segment in selected]
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(segment_certificate, selected))

    for row in rows:
        expected = 4 * row["windings"] - row["empty_positive_height_windows"]
        if row["excluded_windows"] + len(row["unresolved"]) != expected:
            raise ArithmeticError(f"Window accounting failed in segment {row['segment']}")

    result = {"inputs": inputs, "segments": rows}
    # Round-trip to normalize tuples to their JSON representation for comparison.
    rendered = json.dumps(result, indent=2, allow_nan=False)
    print(rendered)
    if any(row["unresolved"] for row in rows):
        parser.exit(1, "Some closed windows remain unresolved.\n")
    if args.compare:
        recorded = json.loads(args.compare.read_text(encoding="utf-8"))
        expected_rows = recorded["segments"]
        if args.segment:
            expected_rows = [row for row in expected_rows if row["segment"] == args.segment]
        computed = json.loads(rendered)
        if computed["inputs"] != recorded["inputs"] or computed["segments"] != expected_rows:
            parser.exit(1, "Replay differs from the published certificate.\n")


if __name__ == "__main__":
    main()
