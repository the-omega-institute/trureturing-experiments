"""Extend the public fixed-strength-one thirteen-tower certificate to zero 100000."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
import os
from pathlib import Path
import runpy
import sys

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx

FIRST, LAST = 77153, 100000
FINE, GRID = 32768, 1024
HEIGHT, SLOPE = 1 << 80, 1 << 96
FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
COVER_SHA = "6a7e4225aa05265bf747f6893467f348db07c9892a2b9e8acab91620d27cc8d2"
JOINT_SHA = "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a"
DIRECT_SHA = "7a142d2b858543a0e1a562b981a2bb7067c3fa22fe97ffd85cf4e72dc5bcb731"
MAGNET_SHA = "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328"


def encode(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode("ascii")


def emit(value):
    print(encode(value).decode("ascii"), flush=True)


def checked(path, expected, *, last=False):
    raw = path.read_bytes()
    if last:
        raw = raw.splitlines()[-1]
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch: {path}")
    return raw


def dyadic(endpoint):
    assert endpoint.is_exact()
    return list(map(int, endpoint.man_exp()))


def half_code_ball(code):
    return arb(2*code, 1)/(2*HEIGHT)


def height_rows():
    height_balls = []
    # A single Arb call enumerates the prescribed sample in increasing order.
    for z in acb.zeta_zeros(FIRST, LAST-FIRST+1):
        assert z.real == arb(1)/2
        height_balls.append(z.imag)
    assert len(height_balls) == LAST-FIRST+1
    assert all(a < b for a, b in pairwise(height_balls))

    cuts = (height_balls[0].lower() - arb(1)/1024,
            height_balls[-1].upper() + arb(1)/1024)
    counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in cuts]
    assert counts == [FIRST-1, LAST]
    rows = []
    for number, ball in enumerate(height_balls, FIRST):
        code = (ball*HEIGHT + arb(1)/2).floor().unique_fmpz()
        assert code is not None
        assert arb(2*code-1)/(2*HEIGHT) < ball < arb(2*code+1)/(2*HEIGHT)
        rows.append([number, int(code), dyadic(ball.lower()), dyadic(ball.upper())])
    return dict(cuts=list(map(dyadic, cuts)), counts=counts, rows=rows)


def phase_rows(zeros, heights):
    assert tuple(zeros["integer_slope_floors"]()) == FLOORS
    slopes = zeros["arb_slopes"]()
    assert all(arb(f)/SLOPE < s < arb(f+1)/SLOPE
               for f, s in zip(FLOORS, slopes, strict=True))
    denominator = 2*HEIGHT*SLOPE
    minimum = (denominator, 0, 0)
    rows = []
    for number, code, lo_ball, hi_ball in heights["rows"]:
        ball = half_code_ball(code)
        alo, ahi = arb(tuple(lo_ball)), arb(tuple(hi_ball))
        exact_lo, exact_hi = (arb(2*code+offset)/(2*HEIGHT) for offset in (-1, 1))
        assert exact_lo <= alo <= ahi <= exact_hi
        lifts = []
        for axis, (floor, slope) in enumerate(zip(FLOORS, slopes, strict=True), 1):
            low = (2*code-1)*floor*FINE
            high = (2*code+1)*(floor+1)*FINE
            lift, rest = divmod(low, denominator)
            distance = min(rest, (lift+1)*denominator-high)
            assert distance > 0
            assert lift == zeros["arb_cell"](ball*slope*FINE, number, axis)
            minimum = min(minimum, (distance, number, axis))
            lifts.append(lift)
        rows.append([number, code, *lifts])
    dist, n, axis = minimum
    return rows, slopes, [dist*10**12//denominator, n, axis]


def read_cover(replay, joint_path, inputs):
    joint = runpy.run_path(str(replay/"ch39-light-feedback-joint-cover.py"))
    archive = json.loads(checked(joint_path, COVER_SHA, last=True))
    data, pairs = joint["read_global"](inputs/"feedback-deep-1664.out")
    old, magnetic = joint["old_and_magnetic"](inputs/"magnetic-refined-torus-cover.out")
    six = joint["six_rectangles"](inputs/"light-feedback-area-six.out", magnetic[3])
    numeric = joint["refined_magnetic"](inputs/"magnetic-independent-depth3.out")

    # The archived strip stage removes no local target or reference cells.
    assert not archive["local_projection_excluded"] and not archive["local_reference_excluded"]
    dropped = set()
    trace = archive["local_feedback_newton"]
    for row in trace:
        target, ref = tuple(row["target"]), tuple(row["reference"])
        parent = target[0]//8*8, target[1]//8*8, 8
        assert target[2] in (4, 8)
        assert any(tuple(branch["reference"]) == ref for branch in pairs[parent])
        if row["images"] and "separation" in row["images"][-1]:
            test = row["images"][-1]
            axis, gap = test["separation"]
            a, b = test["input_e12"][axis]
            c, d = test["image_e12"][axis]
            assert gap > 0 and max(a-d, c-b) > 0
            dropped.add((target, ref))
    assert len(trace) == 198 and len(dropped) == 118

    local = set()
    square, reflect = joint["square"], joint["reflect"]
    for parent, branches in pairs.items():
        i, j, _ = parent
        refs = [tuple(row["reference"]) for row in branches]
        for a in (i, i+4):
            for b in (j, j+4):
                child = a, b, 4
                if all((parent, ref) in dropped or (child, ref) in dropped for ref in refs):
                    box = square(*child)
                    local.update((box, reflect(box)))
    groups = [("old_zero", old), ("magnetic_zero", magnetic[0]),
              ("magnetic_two", magnetic[2]), ("six_feedback", six),
              ("local_feedback", local)]
    independent = joint["geometry"](pairs, groups)
    conditional = joint["geometry"](pairs, [*groups, ("binary64_magnetic_two", numeric)])
    assert conditional[1] == archive["target_area_upper_by_stage"]
    assert conditional[2] == archive["representative_closed_remainder"]
    assert independent[1]["local_feedback"] == "25/16384"
    assert conditional[1]["binary64_magnetic_two"] == "40039/33554432"
    return joint, data, pairs, independent[2], conditional[2]


def closed_remainder(rectangles):
    # A point strictly inside an occupied unit cell can only intersect a closed
    # rectangle with integer grid endpoints if that rectangle owns that cell.
    cells = defaultdict(list)
    for _, group in rectangles:
        for a, b, c, d in group:
            for i in range(a, b):
                cells[i].append((c, d))
    return cells


def inside(cell_rows, i, j):
    if i >= FINE//2:
        i, j = FINE-1-i, FINE-1-j
    return any(lo <= j < hi for lo, hi in cell_rows.get(i, ()))


def gauge_pass(direct, refinement, joint, data, pairs, n, turns, i, j):
    ctx.prec = 160
    _, score = direct.target(turns, eigenvalues=False)
    gaps = direct.strip(score)
    if gaps is not None:
        assert len(gaps) == 64 and all(gap > 0 for _, gap in gaps)
        emit(dict(number=n, stage="fixed_strength_strips", gaps_e12=gaps))
        return [], "point_strips"

    parent = i//256*8, j//256*8, 8
    archived = [tuple(ref) for tile, ref in data["pair_partition"]["reference_excluded"]
                if tuple(tile) == parent]
    branches = [(tuple(row["reference"]), joint["parameter_box"](direct, row["parameters_e12"]))
                for row in pairs[parent]]
    logs, score = direct.target(turns, eigenvalues=True)
    remaining, trace = direct.scan(logs, score, branches, archived, depth=1, passes=2)
    emit(dict(number=n, stage="fixed_strength_newton", parent=parent,
              archived_reference_exclusions=archived, trace=trace, remaining=remaining))
    if not remaining:
        return [], "point_newton"

    _, score = direct.target(turns, eigenvalues=True, weights=refinement.flow.weights)
    for width, local_width in ((8, 16), (1, 8)):
        initial = [(tuple(tile), joint["parameter_box"](direct, box)) for tile, box in remaining]
        remaining, trace = refinement.scan(logs, score, initial, width, local_width)
        for root, _ in initial:
            a, b, w = root
            def in_root(row):
                i, j, s = row[0]
                return a <= i < i+s <= a+w and b <= j < j+s <= b+w
            direct.global_source["partition_units"](
                [tuple(row[0]) for row in remaining+trace if in_root(row)], root)
        emit(dict(number=n, stage="fixed_strength_refinement", width=width,
                  trace=trace, remaining=remaining))
        if not remaining:
            return [], f"point_refinement_width_{width}"
    return remaining, "unresolved"


def longest_runs(rows):
    last_unknown = FIRST-1
    longest = [1, FIRST-1]
    prefix = None
    for n, _, _, label in [*rows, (LAST+1, None, None, "unresolved")]:
        if label != "unresolved":
            continue
        if prefix is None:
            prefix = n-1
        run_first = 1 if last_unknown == FIRST-1 else last_unknown+1
        if n-run_first > longest[1]-longest[0]+1:
            longest = [run_first, n-1]
        last_unknown = n
    return prefix, longest


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True, help="Extracted public replay ZIP")
    parser.add_argument("--inputs", type=Path, required=True, help="Archived public input certificates")
    parser.add_argument("--joint-cover", type=Path, required=True, help="Archived joint-cover JSONL")
    parser.add_argument("--heights-out", type=Path, required=True, help="New JSON with Arb balls")
    args = parser.parse_args()
    assert __debug__, "Replay requires assertions"
    replay = args.replay.resolve()
    for name, digest in (
        ("ch39-light-feedback-joint-cover.py", JOINT_SHA),
        ("ch39-real-zero-full-feedback.py", DIRECT_SHA),
        ("ch39-free-reference-candidate-magnetic-index.py", MAGNET_SHA),
    ):
        checked(replay/name, digest)

    ctx.prec, ctx.threads = 160, 1
    joint, data, pairs, independent, conditional = read_cover(
        replay, args.joint_cover, args.inputs)
    independent_cells = closed_remainder(independent)
    conditional_cells = closed_remainder(conditional)
    emit(dict(stage="cover", strength=1, independent_area="25/16384",
              conditional_area="40039/33554432", joint_terminal_sha256=COVER_SHA,
              independent_rectangles=independent, conditional_rectangles=conditional))
    ctx.prec = 160
    heights = height_rows()
    raw = encode(heights)
    args.heights_out.write_bytes(raw+b"\n")
    evaluate(replay, joint, data, pairs, independent_cells, conditional_cells, heights)


def evaluate(replay, joint, data, pairs, independent_cells, conditional_cells, heights):
    ctx.prec, ctx.threads = 160, 1
    zeros = joint["checked_source"]("free-reference-real-zero-candidates")
    rows, slopes, margin = phase_rows(zeros, heights)
    classified, candidates = {}, []
    reduced = []
    for n, code, a, b in rows:
        i, j = a % FINE, b % FINE
        reduced.append([n, i, j])
        independent_hit = inside(independent_cells, i, j)
        conditional_hit = inside(conditional_cells, i, j)
        assert not conditional_hit or independent_hit
        if independent_hit:
            candidates.append((n, code, a, b, conditional_hit))
        else:
            classified[n] = "closed_cover"
    emit(dict(stage="actual_indices", first=FIRST, last=LAST,
              height_rows_sha256=sha256(encode(heights)).hexdigest(),
              height_code_bytes=13,
              height_codes_sha256=sha256(b"".join(c.to_bytes(13, "big")
                                                 for _, c, _, _ in rows)).hexdigest(),
              cuts=heights["cuts"], counts=heights["counts"], slope_floors_2p96=FLOORS,
              minimum_grid_distance_lower_e12=margin,
              phase_rows_sha256=sha256(encode(reduced)).hexdigest(),
              independent_candidates=[n for n, _, _, _, _ in candidates],
              conditional_candidates=[n for n, _, _, _, hit in candidates if hit],
              binary64_only=[n for n, _, _, _, hit in candidates if not hit]))

    sys.path.insert(0, str(replay))
    scanner = runpy.run_path(str(replay/"ch39-free-reference-candidate-magnetic-index.py"))
    fixed = runpy.run_path(str(replay/"ch39-real-zero-full-feedback.py"))
    ctx.prec = 128
    magnetic_data = scanner["prepare"]()
    magnets = {}
    # Prioritize points removed only by the conditional magnetic boxes.
    for n, code, a, b, hit in sorted(candidates, key=lambda row: (row[-1], row[0])):
        ctx.prec = 160
        height = half_code_ball(code)
        angles = [2*arb.pi()*(s*height-k//FINE)
                  for s, k in zip(slopes, (a, b), strict=True)]
        ctx.prec = 128
        proof = scanner["certify"](magnetic_data, angles)
        magnets[n] = proof
        if proof["status"] == "invertible":
            assert proof["negative"]+proof["positive"] == 1036
            assert proof["I"] == proof["negative"]-518
            if proof["I"] != 3:
                classified[n] = "point_wilson"
        emit(dict(number=n, stage="point_wilson", binary64_only=not hit,
                  actual_cell=[a % FINE, b % FINE], **proof))
    del magnetic_data

    unresolved = []
    direct = refinement = None
    for n, code, a, b, _ in candidates:
        if n in classified:
            continue
        ctx.prec = 160
        if direct is None:
            # The upstream rank bounds print diagnostics during initialization.
            with redirect_stdout(sys.stderr):
                direct = fixed["Direct"](joint, data)
                refinement = fixed["ReferenceRefinement"](direct)
        i, j, sign = fixed["representative"](a, b)
        height = half_code_ball(code)
        turns = tuple((s*height-k//FINE)*sign for s, k in zip(slopes, (a, b), strict=True))
        remaining, label = gauge_pass(direct, refinement, joint, data, pairs, n, turns, i, j)
        classified[n] = label
        if remaining:
            unresolved.append([n, remaining])
    all_rows = [[n, i, j, classified[n]] for n, i, j in reduced]
    counts = Counter(classified.values())
    assert sum(counts.values()) == LAST-FIRST+1
    excluded = len(rows)-len(unresolved)
    prefix, longest = longest_runs(all_rows)
    emit(dict(stage="complete", strength=1, counts=counts, excluded=excluded,
              exclusion_rate=str(Fraction(excluded, len(rows))),
              certified_zero_hit_prefix=prefix, longest_certified_run=longest,
              joint_witnesses=[], unresolved=unresolved, rows=all_rows,
              rows_sha256=sha256(encode(all_rows)).hexdigest(),
              magnetic_rows_sha256=sha256(encode(magnets)).hexdigest(),
              minimum_full_wilson_gap_e12=min(
                  (p["wilson_ticks"] for p in magnets.values() if p["status"] == "invertible"),
                  default=None),
              magnetic_index_counts=Counter(str(p.get("I", "uncertified")) for p in magnets.values())))


if __name__ == "__main__":
    main()
