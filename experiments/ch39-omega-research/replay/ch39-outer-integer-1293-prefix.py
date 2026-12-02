"""Replay or audit the fixed positive integer outer-angle search through height 10^10."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import argparse
import importlib.util
import json
from fractions import Fraction
from flint import arb

BASE = Path(__file__).with_name('ch39-integer-prime-wilson-prefix.py')
BASE_DIGEST = "1c8262633e03d8aa1a287460610df554c2bd594d0d13aad7285e8d11f4c23ac7"
if sha256(BASE.read_bytes()).hexdigest() != BASE_DIGEST:
    raise RuntimeError("public integer sieve digest")
spec = importlib.util.spec_from_file_location("prefix", BASE)
flow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(flow)
flow.A = (6, 57, 1293)
flow.B = (5, 25, 232)
flow.ANGLE = ("93.405", "93.423")
flow.CALIBRATION = 2852211511
flow.CALIBRATION_K = 8877903
flow.TRACE, flow.COEFF = flow.spectrum_constants()

def add_first_clock(row):
    endpoints = [arb((tick,-120)) for tick in row["isolating_ticks_2p120"]]
    height = endpoints[0].union(endpoints[1])
    arc = (1-arb(724)/1734).acos() - (1-arb(244)/1734).acos()
    lifted = height*arc/(2*arb.pi())
    u = lifted-flow.integer(lifted.floor())
    row["first_clock_ticks_1e21"] = flow.ticks(u)
    eta = arb(1)/200
    half = arb(1)/2
    if eta < u < half-eta or half+eta < u < 1-eta:
        stable = "inside"
    elif u < eta or (half-eta < u < half+eta) or 1-eta < u:
        stable = "outside"
    else:
        stable = "unresolved"
    row["stable_first_clock"] = stable
    if row["verdict"] == "outside" or stable == "outside":
        row["joint"] = "outside"
    elif row["verdict"] == stable == "inside":
        row["joint"] = "inside"
    else:
        row["joint"] = "unresolved"

def run(lo, hi):
    flow.configure()
    last = flow.geometry()[-1]
    if not 0 <= lo <= hi <= last:
        raise ValueError("winding outside the complete prefix")
    result = flow.scan_segment((lo, hi, False))
    for row in result["zeros"]:
        add_first_clock(row)
    result["all_prefix_last_k"] = last
    result["source_sha256"] = BASE_DIGEST
    result["outer_absolute_nanoturns"] = list(flow.ANGLE)
    result["columns"] = [list(flow.A), list(flow.B)]
    return result

SHARDS = 30
ARCHIVE = Path(__file__).with_name("ch39-outer-integer-1293-prefix-shards.zip")
COUNT_KEYS = ("outside_height", "zeta_nonzero", "equal_N", "zero_boxes", "unresolved")
CLOCK_BOX = (("0.005", "0.495"), ("0.505", "0.995"))
INNER_PHASE = ("0.763899999", "0.763900001")


def inner_phase_certificate(speed, log_ratio):
    """Verify a positive-width closed phase interval inside all five flavor bounds."""
    phase = arb(INNER_PHASE[0]).union(arb(INNER_PHASE[1]))
    readings = flow.readout(phase * 2 * arb.pi() / log_ratio, speed, log_ratio, 0)
    flow.require(all(arb(lo) < readings[key] < arb(hi) for key, (lo, hi) in flow.BOX.items()),
                 "entire closed phase arc lies in the flavor box")
    clock_width = sum(Fraction(hi) - Fraction(lo) for lo, hi in CLOCK_BOX)
    angle_width = 2 * (Fraction(flow.ANGLE[1]) - Fraction(flow.ANGLE[0])) / 10**9
    volume = clock_width * angle_width * (Fraction(INNER_PHASE[1]) - Fraction(INNER_PHASE[0]))
    return {"relative_phase_turns": INNER_PHASE,
            "flavor_readings_ticks_1e21": {key: flow.ticks(readings[key]) for key in flow.BOX},
            "haar_volume": [volume.numerator, volume.denominator]}


def partition(index, last):
    flow.require(1 <= index <= SHARDS, "shard index")
    return [(last+1)*(index-1)//SHARDS, (last+1)*index//SHARDS-1]


def audit(archive):
    """Recompute the exact modular counts and occupied zero boxes from the archive."""
    flow.configure()
    speed, rate, log_ratio, angles, last = flow.geometry()
    word, bounds, sieve = flow.phase_windows(rate, angles, last)
    flow.require(last == 88612071, "outer prefix cutoff")
    ordinal_limit = flow.count_at(arb(flow.HEIGHT_LIMIT))
    names = [f"{i:02}.json" for i in range(1, SHARDS+1)]
    totals = [dict(candidates=0, **dict.fromkeys(COUNT_KEYS, 0)) for _ in bounds]
    roots = []
    shards = []
    unresolved = []
    with ZipFile(archive) as bundle:
        flow.require(bundle.namelist() == names and bundle.testzip() is None,
                     "complete numeric shard archive")
        for i, name in enumerate(names, 1):
            raw = bundle.read(name)
            row = json.loads(raw)
            lo, hi = partition(i, last)
            flow.require(row["k"] == [lo, hi] and row["all_prefix_last_k"] == last,
                         f"closed partition {i}")
            flow.require(row["columns"] == [list(flow.A), list(flow.B)] and
                         row["outer_absolute_nanoturns"] == list(flow.ANGLE) and
                         row["source_sha256"] == BASE_DIGEST,
                         f"fixed source and input tuple {i}")
            residues = np.arange(lo, hi+1, dtype=np.uint64)*np.uint64(word)
            edges = []
            flow.require(len(row["windows"]) == len(bounds), "four signed windows")
            for j, ((lower, upper), counts) in enumerate(zip(bounds, row["windows"], strict=True)):
                flow.require(set(counts) == {"candidates", *COUNT_KEYS} and
                             all(type(x) is int and x >= 0 for x in counts.values()),
                             f"nonnegative count categories {i}/{j}")
                expected = (flow.prefix_count(hi+1, word, lower, upper) -
                            flow.prefix_count(lo, word, lower, upper))
                actual = int(np.count_nonzero((residues >= lower) & (residues <= upper)))
                flow.require(expected == actual == counts["candidates"] ==
                             sum(counts[key] for key in COUNT_KEYS),
                             f"independent closed word counts {i}/{j}")
                edges.append([int(np.count_nonzero(residues == edge))
                              for edge in (lower, upper)])
                for key, value in counts.items():
                    totals[j][key] += value
                sign_d, sign_sine = flow.PAIRS[j]
                flow.require(counts["zero_boxes"] == sum(
                    (z["sign_d"], z["sign_sine"]) == (sign_d, sign_sine) for z in row["zeros"]),
                    f"occupied box count {i}/{j}")
                flow.require(counts["unresolved"] == sum(
                    (z["sign_d"], z["sign_sine"]) == (sign_d, sign_sine) for z in row["unresolved"]),
                    f"unresolved box count {i}/{j}")
            for root in row["zeros"]:
                k, sign_d, sign_sine = (root[key] for key in ("k", "sign_d", "sign_sine"))
                lower, upper = bounds[flow.PAIRS.index((sign_d, sign_sine))]
                flow.require(lo <= k <= hi and lower <= (k*word) % flow.WORD <= upper,
                             "occupied box in closed residue interval")
                height_ticks = flow.height_window(k, speed, angles[sign_d])
                flow.require(height_ticks == root["counted_height_ticks_2p80"], "height endpoints")
                left, right = map(flow.height_of, height_ticks)
                counts = [flow.count_at(t) for t in (left, right)]
                replayed = flow.inspect_zero(left, right, counts, k, sign_d, sign_sine, speed, log_ratio)
                add_first_clock(replayed)
                flow.require(replayed == root, "ordinal, Hardy signs and all signed readouts")
                roots.append(root)
            unresolved.extend(row["unresolved"])
            shards.append({"index": i, "k": [lo, hi], "sha256": sha256(raw).hexdigest(),
                           "windows": row["windows"], "closed_residue_edge_hits": edges,
                           "endpoint_word_residues": [(k*word) % flow.WORD for k in (lo, hi)]})
    flow.require(shards[0]["k"][0] == 0 and shards[-1]["k"][1] == last and
                 all(a["k"][1]+1 == b["k"][0] for a, b in zip(shards, shards[1:])),
                 "no missing or repeated winding")
    flow.require(all(t["candidates"] == flow.prefix_count(last+1, word, *window)
                     for t, window in zip(totals, bounds, strict=True)), "whole prefix counts")
    roots.sort(key=lambda z: z["ordinal"])
    flow.require(len({z["ordinal"] for z in roots}) == len(roots) and
                 all(0 < z["ordinal"] <= ordinal_limit for z in roots), "distinct actual ordinals")
    hits = [z["ordinal"] for z in roots if z["joint"] == "inside"]
    flow.require(hits.count(flow.CALIBRATION) == 1, "original calibration recovered")
    return {
        "height_limit": flow.HEIGHT_LIMIT, "last_ordinal": ordinal_limit,
        "inclusive_windings": [0, last], "amplitudes": [flow.A, flow.B],
        "angle_abs_nanoturns": flow.ANGLE,
        "stable_first_clock_closed_intervals": CLOCK_BOX,
        "certified_inner_flavor_arc": inner_phase_certificate(speed, log_ratio),
        "flavor_box": flow.BOX, "calibration_ordinal": flow.CALIBRATION,
        "calibration_winding": flow.CALIBRATION_K, "sieve": sieve,
        "speed_times_cutoff_ticks_1e21": flow.ticks(speed*flow.HEIGHT_LIMIT),
        "first_signed_height_windows_ticks_2p80": [flow.height_window(0, speed, angles[s]) for s in (-1,1)],
        "last_signed_height_windows_ticks_2p80": [flow.height_window(last, speed, angles[s]) for s in (-1,1)],
        "next_window_min_height_ticks_2p80": flow.ticks((last+1-angles[1][1])/speed, flow.TICKS),
        "totals": totals, "shards": shards, "actual_zero_boxes": roots,
        "unresolved_boxes": unresolved,
        "unresolved_joint_ordinals": [z["ordinal"] for z in roots if z["joint"] == "unresolved"],
        "earlier_joint_hits": [n for n in hits if n < flow.CALIBRATION],
        "calibration_hits": [n for n in hits if n == flow.CALIBRATION],
        "later_joint_hits": [n for n in hits if n > flow.CALIBRATION],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--shard", type=int, help="recalculate one original closed winding shard")
    parser.add_argument("--range", nargs=2, type=int, metavar=("LO", "HI"),
                        help="recalculate a smaller closed winding interval")
    args = parser.parse_args()
    flow.configure()
    if args.shard is not None:
        flow.require(args.range is None, "choose one replay interval")
        result = run(*partition(args.shard, flow.geometry()[-1]))
        with ZipFile(args.archive) as archive:
            flow.require(json.loads(archive.read(f"{args.shard:02}.json")) == result,
                         "independent shard replay agrees")
    elif args.range is not None:
        result = run(*args.range)
    else:
        result = audit(args.archive)
    print(json.dumps(result, indent=2, sort_keys=True))
    if args.shard is not None or args.range is not None:
        flow.require(not result["unresolved"] and
                     all(z["joint"] != "unresolved" for z in result["zeros"]), "unresolved candidates")
    else:
        flow.require(not result["unresolved_boxes"] and not result["unresolved_joint_ordinals"],
                     "unresolved candidates")


if __name__ == "__main__":
    main()
