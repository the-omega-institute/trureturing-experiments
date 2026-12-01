"""Replay the closed all-strength gauge and unit-charge Wilson test through zero 100000."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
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
GRID, FINE, TICKS = 1024, 32768, 10**12
HALF_CODE = 1 << 81
FLOORS = (5196497859748491246312295324, 5898555020299856066413017401)
BASE = "9eaa712b19de98b0747245e3abee9c3b4e0406b4"
COVER_SHA = "b1c27ece9fad151e1bdfe71785e17838d16aa15542c6b7d114ca99fddd7a1bf9"
HEIGHT_SHA = "3722b6e52f58d0816e016af94f8d3c086067d9eef9a3d4e2108d9d4c1498df71"
SOURCE_PINS = {
    "all-strength-feedback-cover": "1df43f3fca678b9ffd8c759ab4f243682af682008c62b1f3089f251c3016f18a",
    "finite-287-all-strengths": "6073a1965222d45a46e11cd20656b6cf325d3816062703f6c2ccca3ea1687b26",
    "real-zero-all-strengths": "66876b045f98a13365f41dcd4b180ce5456710e4d6f56b717248779a7c1428d3",
    "real-zero-full-feedback": "7a142d2b858543a0e1a562b981a2bb7067c3fa22fe97ffd85cf4e72dc5bcb731",
    "light-feedback-joint-cover": "6c6e8f77580e9377140e115cbf2bfdf507ff0ad04d01580e227f18c07df8129a",
    "free-reference-candidate-magnetic-index": "1445cec6836c1adf2080edeba32ee6f5a06746ec8375b7b50640783c9ccb8328",
}


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return sha256(encode(value).encode("ascii")).hexdigest()


def emit(value):
    print(encode(value), flush=True)


def pinned(path, expected):
    raw = path.read_bytes()
    actual = sha256(raw).hexdigest()
    if actual != expected:
        raise ValueError(f"{path}: SHA-256 {actual}, expected {expected}")
    return raw


def load(replay, name):
    path = replay/f"ch39-{name}.py"
    pinned(path, SOURCE_PINS[name])
    return runpy.run_path(str(path))


def exact_dyadic(value):
    return list(map(int, value.man_exp()))


def height_data(path):
    if path.is_file():
        return json.loads(pinned_height(path))
    heights = []
    for zero in acb.zeta_zeros(FIRST, LAST-FIRST+1):
        assert zero.real == arb(1)/2
        heights.append(zero.imag)
    assert len(heights) == LAST-FIRST+1
    assert all(a < b for a, b in pairwise(heights))
    cuts = (heights[0].lower()-arb(1)/1024, heights[-1].upper()+arb(1)/1024)
    counts = [int(cut.zeta_nzeros().unique_fmpz()) for cut in cuts]
    rows = []
    for number, height in enumerate(heights, FIRST):
        code = int((height*(HALF_CODE//2)+arb(1)/2).floor().unique_fmpz())
        assert arb(2*code-1)/HALF_CODE < height < arb(2*code+1)/HALF_CODE
        rows.append([number, code, exact_dyadic(height.lower()), exact_dyadic(height.upper())])
    result = dict(cuts=list(map(exact_dyadic, cuts)), counts=counts, rows=rows)
    assert digest(result) == HEIGHT_SHA
    path.write_text(encode(result)+"\n", encoding="ascii")
    return result


def pinned_height(path):
    raw = path.read_bytes().removesuffix(b"\n")
    assert sha256(raw).hexdigest() == HEIGHT_SHA, path
    return raw


def height_ball(code):
    return arb(2*code, 1)/HALF_CODE


def clock_rows(heights, zeros):
    cuts = [arb(tuple(v)) for v in heights["cuts"]]
    assert [int(v.zeta_nzeros().unique_fmpz()) for v in cuts] == heights["counts"] == [FIRST-1, LAST]
    assert [row[0] for row in heights["rows"]] == list(range(FIRST, LAST+1))
    endpoints = [(arb(tuple(a)), arb(tuple(b))) for _, _, a, b in heights["rows"]]
    assert cuts[0] < endpoints[0][0] <= endpoints[-1][1] < cuts[1]
    assert all(b < c for (_, b), (c, _) in pairwise(endpoints))
    assert tuple(zeros["integer_slope_floors"]()) == FLOORS
    slopes = zeros["arb_slopes"]()
    assert all(arb(f)/2**96 < s < arb(f+1)/2**96 for f, s in zip(FLOORS, slopes, strict=True))
    denominator = HALF_CODE * 2**96
    margin = (denominator, 0, 0)
    rows = []
    for (number, code, _, _), (a, b) in zip(heights["rows"], endpoints, strict=True):
        assert arb(2*code-1)/HALF_CODE <= a <= b <= arb(2*code+1)/HALF_CODE
        lifts = []
        for axis, (floor, slope) in enumerate(zip(FLOORS, slopes, strict=True), 1):
            low = (2*code-1)*floor*FINE
            high = (2*code+1)*(floor+1)*FINE
            lift, offset = divmod(low, denominator)
            gap = min(offset, (lift+1)*denominator-high)
            assert gap > 0 and lift == zeros["arb_cell"](height_ball(code)*slope*FINE, number, axis)
            margin = min(margin, (gap, number, axis))
            lifts.append(lift)
        rows.append((number, code, *lifts))
    gap, n, axis = margin
    return rows, slopes, [gap*TICKS//denominator, n, axis]


def wide_pass(rows, slabs, closed_exclusions, fixed, joint):
    lookup = slabs[0][1]
    masks = {name: joint["masks_for_targets"](lookup, boxes)
             for name, boxes in closed_exclusions.items()}
    ledger, pending = {}, []
    for number, code, a, b in rows:
        i, j, sign = fixed["representative"](a, b)
        key = (i//256, j//256)
        label = "wide_gauge"
        if key in lookup:
            label = next((name for name, mask in masks.items()
                          if mask[key][i%256] & (1 << (j%256))), "pending")
        ledger[number] = [number, a%FINE, b%FINE, label]
        if label == "pending":
            pending.append((number, code, a, b, sign))
    return ledger, pending


def point_turns(code, a, b, sign, slopes):
    return tuple(sign*(s*height_ball(code)-k//FINE)
                 for s, k in zip(slopes, (a, b), strict=True))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--cover", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--heights", type=Path, required=True,
                        help="Verified height JSON, generated with Arb when absent")
    args = parser.parse_args()
    if not __debug__:
        parser.error("replay requires Python assertions")
    replay = args.replay.resolve()
    sys.path.insert(0, str(replay))
    ctx.prec, ctx.threads = 160, 1
    wide = load(replay, "all-strength-feedback-cover")
    joint = load(replay, "light-feedback-joint-cover")
    fixed = load(replay, "real-zero-full-feedback")
    outer = joint["checked_source"]("light-yukawa-global-cover")
    cover = json.loads(pinned(args.cover, COVER_SHA).splitlines()[-1])
    slabs = wide["audit_slabs"](cover, outer["partition_units"])
    (slab, lookup, _), = slabs
    assert slab["strength"] == ["0", "1"]
    assert len(slab["target_partition"]["remaining"]) == 431
    assert len(slab["pair_partition"]["remaining"]) == 572

    names = ("feedback-deep-1664.out", "magnetic-refined-torus-cover.out",
             "light-feedback-area-six.out")
    for name in names:
        pinned(args.inputs/name, fixed["INPUTS"][name])
    old, boxes = joint["old_and_magnetic"](args.inputs/names[1])
    six = joint["six_rectangles"](args.inputs/names[2], boxes[3])
    exclusions = {"closed_Wilson_zero": old | boxes[0], "closed_Wilson_two": boxes[2],
                  "six_gauge_rectangles": six}
    # Verify reflection for every closed cover relevant to the representative lookup.
    for rectangles in exclusions.values():
        assert {joint["reflect"](box) for box in rectangles} == rectangles
    zeros = joint["checked_source"]("free-reference-real-zero-candidates")
    heights = height_data(args.heights)
    rows, slopes, margin = clock_rows(heights, zeros)
    ledger, pending = wide_pass(rows, slabs, exclusions, fixed, joint)
    emit(dict(stage="initial", public_commit=BASE, cover_sha256=COVER_SHA,
              height_sha256=HEIGHT_SHA, cuts=heights["cuts"], counts=heights["counts"],
              minimum_grid_distance_e12=margin, source_sha256=SOURCE_PINS,
              input_sha256={name: fixed["INPUTS"][name] for name in names},
              wide_candidates=[n for n, _, _, label in ledger.values() if label != "wide_gauge"],
              point_candidates=[p[0] for p in pending],
              closed_exclusion_rectangles={k: sorted(v) for k, v in exclusions.items()},
              initial_counts=Counter(row[-1] for row in ledger.values())))

    archive, _ = joint["read_global"](args.inputs/names[0])
    deep = load(replay, "real-zero-all-strengths")
    coarse = load(replay, "finite-287-all-strengths")
    scanner = load(replay, "free-reference-candidate-magnetic-index")
    homotopy, ckm = (deep["load"](name, deep["PINS"][name]) for name in
                     ("light-yukawa-full-magnetic-rectangles", "flavour-symmetry-gap"))
    pinned(replay/"ch39-high-branch-light-yukawa.py", deep["PINS"]["high-branch-light-yukawa"])
    with redirect_stdout(sys.stderr):
        direct = fixed["Direct"](joint, archive)
        direct.feedback = tuple(wide["closed"](p) for p in slab["common_projected_feedback_e12"])
        direct.strips = [tuple(wide["closed"](p) for p in row)
                         for row in slab["two_projection_strips_e12"]]
        homotopy["check_inputs"](direct.flow, direct.light, ckm["ckm"])
        search = deep["Search"](direct, fixed, homotopy)
    strength = arb(0).union(1)
    magnet = None
    unresolved = []
    for number, code, a, b, sign in pending:
        ctx.prec = 160
        turns = point_turns(code, a, b, sign, slopes)
        _, score = direct.target(turns, eigenvalues=False)
        strip = direct.strip(score)
        if strip is not None:
            ledger[number][-1] = "point_gauge_strip"
            emit(dict(stage="point", number=number, method="point_gauge_strip", gaps=strip))
            continue
        target, score = direct.target(turns, eigenvalues=True)
        box, common = direct.contract(target, score, deep["REF"], direct.flow.window, 4, False)
        if box is None:
            assert common[-1]["separation"][1] > 0
            ledger[number][-1] = "point_gauge_common_image"
            emit(dict(stage="point", number=number, method="point_gauge_common_image",
                      coarse_common=common))
            continue
        if magnet is None:
            ctx.prec = 128
            magnet = scanner["prepare"]()
            ctx.prec = 160
        angles = [2*arb.pi()*turn for turn in turns]
        ctx.prec = 128
        proof = scanner["certify"](magnet, angles)
        ctx.prec = 160
        if proof["status"] == "invertible":
            assert proof["negative"]+proof["positive"] == 1036
            assert proof["I"] == proof["negative"]-518 and proof["wilson_ticks"] > 0
            if proof["I"] != 3:
                ledger[number][-1] = "point_Wilson"
                emit(dict(stage="point", number=number, method="point_Wilson", magnetic=proof))
                continue

        screen = coarse["screen"](number, target, direct, search.coarse_flow, homotopy, strength)
        if "undecided" not in screen:
            ledger[number][-1] = "point_gauge_image"
            emit(dict(stage="point", number=number, method="point_gauge_image",
                      magnetic=proof, coarse=screen))
            continue
        _, score = direct.target(turns, eigenvalues=True, weights=search.pure.flow.weights)
        emit(dict(stage="tree_start", number=number, magnetic=proof, coarse=screen))
        nodes = search.run(target, score, 8, 4)
        audit = deep["audit"](nodes, search.window, search.pure.split)
        label = "unresolved" if audit["unresolved"] else "point_gauge_tree"
        ledger[number][-1] = label
        if audit["unresolved"]:
            unresolved.append([number, [[nodes[i]["reference"], nodes[i]["strength"],
                                         nodes[i]["remaining_e12"]] for i in audit["unresolved"]]])
        emit(dict(stage="point", number=number, method=label, magnetic=proof,
                  summary=audit, tree=nodes))

    control = homotopy["positive_control"](
        search.coarse_flow, direct.refined, direct.light, direct.model, strength)
    result = list(ledger.values())
    assert len(result) == LAST-FIRST+1 and all(row[-1] != "pending" for row in result)
    prefix = unresolved[0][0]-1 if unresolved else LAST
    emit(dict(stage="complete", first=FIRST, last=LAST, strength=["0", "1"],
              rows=result, rows_sha256=digest(result), counts=Counter(r[-1] for r in result),
              certified_zero_hit_prefix=prefix, excluded=len(result)-len(unresolved),
              unresolved=unresolved, positive_control=control))


if __name__ == "__main__":
    main()
