"""Audit the closed Wilson windows on (5e9, 6e9] and replay their numerical exclusions."""
import argparse
from datetime import datetime
from hashlib import sha256
import json
from pathlib import Path
import re
from runpy import run_path

import flint
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE / "ch39-two-gauge-angle-zero-four-to-five-billion.py"))
FIRST, LAST = 44_306_036, 53_167_242
HEIGHTS = [5_000_000_000, 6_000_000_000]
COUNTS = [15_513_490_158, 18_790_292_450]
WINDOWS = PREVIOUS["WINDOWS"]
DENOMINATOR = PREVIOUS["DENOMINATOR"]
require = PREVIOUS["require"]
BLOCK_SIZE = 8192
SEGMENTS = 30


def bounds(segment):
    length = LAST - FIRST + 1
    return FIRST + (segment - 1) * length // SEGMENTS, FIRST + segment * length // SEGMENTS - 1



def count_cuts(speed, radius):
    # Take one integer height in each inter-segment gap and count each cut once.
    ctx.prec, ctx.threads = 192, 1
    cuts = [HEIGHTS[0]]
    for segment in range(1, SEGMENTS):
        _, last = bounds(segment)
        cut = ((arb(last) + arb(1)/2) / speed).floor().unique_fmpz()
        require(cut is not None and last + radius < cut*speed < last + 1 - radius,
                f"unsafe count boundary after segment {segment}")
        cuts.append(int(cut))
    cuts.append(HEIGHTS[-1])
    counts = [PREVIOUS["REFERENCE"]["count_guard"](height) for height in cuts]
    require([counts[0], counts[-1]] == COUNTS and
            all(a < b for a,b in zip(counts, counts[1:])), "multiplicity at guarded cuts")
    return list(map(list, zip(cuts, counts, strict=True)))


def audit(certificate):
    ctx.prec, ctx.threads = 192, 1
    core = PREVIOUS["CORE"]
    speed = core["PREFIX"]["clock"]()
    radius = arb(max(abs(v) for row in WINDOWS for v in row[2:])) / DENOMINATOR
    require(speed > 0 and 0 < radius < arb(1)/2, "clock geometry")
    for h, k in zip(HEIGHTS, (FIRST - 1, LAST), strict=True):
        require(k + radius < speed*h < k+1-radius, "height cut crosses a closed box")
    inputs = certificate["inputs"]
    require(inputs["height_open_left_closed_right"] == HEIGHTS
            and inputs["inclusive_k"] == [FIRST, LAST]
            and inputs["signed_closed_windows"] == WINDOWS
            and inputs["denominator_in_turns"] == DENOMINATOR
            and inputs["cut_probe_exponent"] == PREVIOUS["REFERENCE"]["PROBE_EXPONENT"]
            and inputs["cut_counts_with_multiplicity"] == [[n]*3 for n in COUNTS]
            and inputs["ordinals_inclusive"] == [COUNTS[0]+1, COUNTS[1]]
            and inputs["zeros_in_band_with_multiplicity"] == COUNTS[1]-COUNTS[0],
            "certificate input matching")
    require(certificate["segment_multiplicity_cuts"] == count_cuts(speed, radius),
            "multiplicity at all segment seams")
    for label, commit, digest in certificate["public_predecessors"]:
        raw = (HERE / f"ch39-two-gauge-angle-zero-{label}.json").read_bytes()
        require(sha256(raw).hexdigest() == digest, f"preceding certificate {label}")
    previous = PREVIOUS["audit"](json.loads(
        (HERE / "ch39-two-gauge-angle-zero-four-to-five-billion.json").read_bytes()))
    require(previous["positive_zeros_in_public_prefix_with_multiplicity"] == COUNTS[0],
            "public multiplicity join")

    execution = certificate["execution"]
    runners = execution["runners"]
    require(execution["all_workers_waited"] and not execution["interrupted"]
            and len(runners) == len({row["flight_id"] for row in runners}) == 30,
            "original runner identities")
    for i, row in enumerate(runners, 1):
        require(row["segment"] == i and row["attempt"] == 1 and row["same_worktree"]
                and row["carrier_exit"] == 0, "runner assignment")
        require((row["status"], row["runner_exit"], row["reason_code"]) ==
                (("COMPLETE", 0, "COMPLETE") if i <= 28 else
                 ("NOT_COMPLETE", 1, "RESULT_MISSING")), "original runner outcome")
    start = max(datetime.fromisoformat(row["started_at"]) for row in runners)
    end = min(datetime.fromisoformat(row["finished_at"]) for row in runners)
    require(start < end and [start.isoformat(), end.isoformat()] == execution["intersection_utc"]
            and (end-start).total_seconds() == execution["duration_seconds"], "runner overlap")

    total = original = recovered = 0
    for i, segment in enumerate(certificate["segments"], 1):
        first, last = bounds(i)
        require(segment["segment"] == i and segment["inclusive_k"] == [first,last],
                "segment identity")
        old, new = segment["original_blocks"], segment["recovered_blocks"]
        require(len(old) == (37 if i <= 28 else 2 if i == 29 else 1)
                and len(old)+len(new) == 37, "recovery joins")
        for expected, block in zip(range(first, last + 1, BLOCK_SIZE), old + new, strict=True):
            lo, hi, wide, narrow, fine, count, receipt, trace = block
            n = hi-lo+1
            require(lo == expected and hi == min(lo + BLOCK_SIZE - 1, last) and 0 <= wide <= n,
                    "contiguous block bounds")
            require((i in (4, 22) and narrow is None and fine is None and count is None) or
                    (min(narrow,fine,count) >= 0 and 4*wide+narrow+fine+count == 4*n),
                    "closed-box accounting")
            require(all(re.fullmatch("[0-9a-f]{64}", value) for value in (receipt,trace)),
                    "original checkpoint and decision digest")
            total += n
        original += len(old)
        recovered += len(new)
    require(len(certificate["segments"]) == 30 and total == LAST-FIRST+1, "complete winding band")
    recovery = execution["recovery"]
    require(recovery["blocks"] == recovered == 71
            and recovery["ranges"] == [[29,52_592_879,52_871_868],[30,52_880_061,53_167_242]]
            and recovery["excluded_by_window"] == [566_172]*4
            and recovery["hits"] == recovery["unresolved"] == [], "recovered arithmetic")
    expected = {
        "windings":total, "blocks":original+recovered, "original_blocks":original,
        "recovered_blocks":recovered, "nonzero_by_window":[total]*4,
        "nonzero_boxes_in_band":4*total, "real_hits":[], "unresolved":[],
        "prefix_nonzero_boxes":previous["nonzero_boxes_in_public_prefix"]+4*total,
        "prefix_zeros_with_multiplicity":COUNTS[1],
        "since_d769e74e_nonzero_boxes":previous["nonzero_boxes_in_public_prefix"]+4*total-70_889_658,
        "since_d769e74e_zeros_with_multiplicity":COUNTS[1]-5_913_731_665,
    }
    require(certificate["totals"] == expected, "certificate totals")
    return expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true")
    mode.add_argument("--segment", type=int, choices=range(1, SEGMENTS + 1))
    mode.add_argument("--block", type=int, metavar="FIRST_K")
    parser.add_argument("--accelerated", action="store_true",
                        help="use the bounded Riemann–Siegel wide screen before direct Arb checks")
    args = parser.parse_args()
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0",
            "use python-flint 0.9.0 / FLINT 3.6.0")
    certificate = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    totals = audit(certificate)
    selected = [(block, kind) for row in certificate["segments"]
                if args.segment is None or row["segment"] == args.segment
                for kind in ("original_blocks", "recovered_blocks")
                for block in row[kind]
                if args.block is None or block[0] == args.block]
    if args.audit_only:
        selected = []
    elif args.block is not None:
        require(len(selected) == 1, "block must start at a recorded winding")
    if args.accelerated and selected:
        kernel = run_path(str(HERE / "ch39-two-gauge-angle-zero-five-to-six-billion-rs.py"))
        ctx.prec, ctx.threads = 112, 1
        speed = PREVIOUS["CORE"]["PREFIX"]["clock"]()
        radius = max(abs(v) for row in WINDOWS for v in row[2:])
        screen = kernel["RiemannSiegelWide"](speed,radius)
        core = PREVIOUS["CORE"]
        windows = [core["angle_ball"](lo, hi) for _, _, lo, hi in WINDOWS]
        excludes = core["PREFIX"]["excludes_zero"]
        for block, kind in selected:
            first, last = block[:2]
            ctx.prec = 112
            screen.start(first)
            splits = []
            for k in range(first, last + 1):
                wide = screen.excludes(k)
                screen.next()
                if not wide:
                    splits.append(k)
                    if not all(excludes(k, window, speed) for window in windows):
                        core["certify_range"](k, k)
                        ctx.prec = 112
            if kind == "recovered_blocks":
                trace = sha256("".join(f"{k}\n" for k in splits).encode("ascii")).hexdigest()
                require(trace == block[7] and last - first + 1 - len(splits) == block[2],
                        f"recovery wide decisions differ at k={first}")
    else:
        for block, _ in selected:
            PREVIOUS["CORE"]["certify_range"](*block[:2])
    print(json.dumps({"totals": totals, "replayed_inclusive_k": [block[:2] for block, _ in selected]},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
