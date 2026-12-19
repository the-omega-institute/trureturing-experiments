"""Replay two closed high-q additions to the 14.332 connected region."""

from fractions import Fraction as F
from itertools import pairwise, product
import json
from pathlib import Path
import runpy
import subprocess
import sys


HERE = Path(__file__).resolve().parent
CONNECTED = HERE.parent / "14332-connected-core"
MIXED = HERE.parent / "14332-mixed-core"

Y_CUTS = tuple(map(F, ("173189999/500000000", "346379999/1000000000", "17319/50000",
                      "87/250", "7/20", "44/125", "177/500", "89/250")))
Q_CUTS = (
    (F(1, 2), F(519, 1000), F(13, 25)),
    (F(13, 25), F(53, 100), F(27, 50), F(11, 20)),
    (F(11, 20), F(16, 25)),
)
L_CUTS = (
    (F(0), F(1, 1000), F(1, 200), F(47, 4000)),
    (F(0), F(1, 1000), F(1, 200), F(23, 2000), F(47, 4000)),
    (F(0), F(47, 4000)),
)


def exact_connected():
    expected = (CONNECTED / "exact.json").read_bytes()
    replay = subprocess.run([sys.executable, "-IBS", str(CONNECTED / "verify.py")],
                            capture_output=True, check=True)
    assert not replay.stderr and replay.stdout == expected
    return json.loads(expected)


def scope(y, f, q, a):
    yl, yu = y
    fl, fu = f
    ql, qu = q
    return ((1-a-yu-fu-qu)/2, (1-a-yl-fl-ql)/2)


def evaluate_region(connected, mixed, y_cuts, q_cuts, l_cuts, f):
    core = connected["load_floor"](q_cuts[-1])
    rounding = connected["check_directed_arithmetic"](core)
    yl, yu = y_cuts[0], y_cuts[-1]
    fl, fu = f
    ql, qu = q_cuts[0], q_cuts[-1]
    slack = (l_cuts[0], l_cuts[-1])
    assert F(0) < fl <= fu < min(core["S"], core["H"] - yu - fu)
    assert qu < 1 - fu and 5*slack[1]/4 < F(1, 20)
    assert (yl, yu) == (Y_CUTS[0], core["YU"])
    assert all(lo < hi for cuts in (y_cuts, q_cuts, l_cuts) for lo, hi in pairwise(cuts))
    y_cells = tuple(pairwise(y_cuts))
    q_cells = tuple(pairwise(q_cuts))
    l_cells = tuple(pairwise(l_cuts))

    def panels(ys, qs, ls):
        rows = []
        for y, q, band in product(ys, qs, ls):
            bracket = connected["refined_floor"](core, mixed, y + f + q, band)
            assert bracket[0] > 0, (y, f, q, band, bracket)
            rows.append(dict(y_closed=y, q_closed=q, L_closed=band,
                             trace_closed=scope(y, f, q, core["A"]),
                             latitude_floor_bracket_1e12=bracket))
        return rows

    cells = panels(y_cells, q_cells, l_cells)
    minimum = min(row["latitude_floor_bracket_1e12"][0] for row in cells)
    zero_y, negative_y = Y_CUTS[1:3]
    seam_q = F(13, 25)
    seam_rows = []
    if ql <= seam_q <= qu:
        seam_rows = panels(((zero_y, zero_y), (negative_y, negative_y)), ((seam_q, seam_q),), l_cells)
    return dict(y_closed=(yl, yu), f_closed=f, q_closed=(ql, qu), L_closed=slack,
                minimum_floor_down_1e12=minimum,
                entry_cap_minimum=1-fu-qu, shifted_deficit_capacity_minimum=1-qu/(1-fu),
                directed_rounding_checks=rounding, cells=cells, exact_sign_face_replays=seam_rows)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    baseline = exact_connected()
    connected = runpy.run_path(str(CONNECTED / "verify.py"))
    mixed = runpy.run_path(str(MIXED / "verify_mixed_core.py"))["mixed"]
    f = connected["NARROW_F"]
    narrow, broad = (tuple(tuple(map(F, interval)) for interval in box)
                     for box in baseline["closed_projection_union"])
    assert (Y_CUTS[0], f, Q_CUTS[0][0], Q_CUTS[0][-1]) == (narrow[0][1], narrow[1], F(1, 2), narrow[2][1])
    assert all(left[-1] == right[0] for left, right in pairwise(Q_CUTS))
    assert all((cuts[0], cuts[-1]) == tuple(map(F, baseline["L_closed"])) for cuts in L_CUTS)
    assert [list(map(F, interval)) for interval in baseline["normalized_deficits_closed"]] == [[0, 1]] * 2

    y_cuts = (Y_CUTS, Y_CUTS, (Y_CUTS[0], Y_CUTS[-1]))
    regions = [evaluate_region(connected, mixed, y, q, l, f)
               for y, q, l in zip(y_cuts, Q_CUTS, L_CUTS, strict=True)]
    assert [len(region["cells"]) for region in regions] == [42, 84, 1]
    sign_face = {y: scope((y, y), (f[1], f[1]), (F(13, 25),)*2, connected["A"])[0]
                 for y in Y_CUTS[:3]}
    assert list(sign_face.values()) == [F(1, 2*10**9), F(0), F(-1, 2*10**9)]
    new_region = ((Y_CUTS[0], Y_CUTS[-1]), f, (Q_CUTS[0][0], Q_CUTS[-1][-1]))
    excess_minimum = min(region["minimum_floor_down_1e12"] for region in regions)
    guards = connected["crossing_margins"](Y_CUTS[0], Y_CUTS[-1])
    print(json.dumps(dict(
        trial=connected["TRIAL"], marked_square=connected["MARK"], floor_scale=10**12,
        closed_projection_union=(narrow, broad, new_region), L_closed=tuple(map(F, baseline["L_closed"])),
        normalized_deficits_closed=baseline["normalized_deficits_closed"],
        reference_margins=guards, trace_sign_probes=list(sign_face.items()),
        previous_union_floor_down_1e12=baseline["union_floor_down_1e12"],
        extension_floor_down_1e12=excess_minimum, regions=regions,
    ), indent=2, default=str))


if __name__ == "__main__":
    main()
