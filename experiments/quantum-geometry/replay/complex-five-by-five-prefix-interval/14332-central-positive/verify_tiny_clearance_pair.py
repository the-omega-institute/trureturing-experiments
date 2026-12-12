"""Replay two adjacent small-slack panels of the guarded central exclusion."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import chain, pairwise, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
PINS = {
    "verify_below_q.py": "cb6650bce952b42c721f268e7ea5d593259801ef67fba972b345617adf946f19",
    "below-q.exact.json": "0245ff01a626a13dbe9de45fe72cbdbede8b06f6a93a40575f7d8ed6ce2e343b",
    "lower-q.exact.json": "d9ed583a921daf93b7e3d31058b3f9cb2c3a9a2309107fedb51e73f7ddd3d41f",
}
Q_START, Q_JOIN = F(37, 100), F(187, 500)
L_START, L_END = F(1, 2000), F(9, 10000)
GAP_FAILURE_PATH = "000111110101011111"


def read_box(axes):
    return tuple(tuple(map(F, axis)) for axis in axes)


def panel_summary(panel, rows, trace, encode):
    _, f, q, _ = panel
    weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
    return dict(
        panel=panel, strict_trace_lower=trace,
        physical_deficit_cap_bounds=(1 - q[1] / (1 - f[1]), 1 - q[0] / (1 - f[0])),
        outer_tiles=len(rows),
        positive_leaves=sum(row["positive_leaves"] for row in rows),
        outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows),
        minimum_down_1e12=weakest["weakest"]["bracket_1e12"][0],
        weakest_tile=weakest,
        ordered_rows_sha256=sha256(encode(rows).encode()).hexdigest(),
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")

    for name, digest in PINS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    previous = run_path(str(HERE / "verify_below_q.py"))
    for name, digest in previous["SOURCE_PINS"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name
    below_fixture = json.loads((HERE / "below-q.exact.json").read_bytes())
    old_fixture = json.loads((HERE / "lower-q.exact.json").read_bytes())
    central = run_path(str(HERE / "verify.py"))
    lower_q = run_path(str(HERE / "verify_lower_q.py"))
    core, connected, _ = central["load_sources"]()
    encode = central["encode"]
    for fixture in (below_fixture, old_fixture):
        assert F(fixture["trial"]) == central["TRIAL"]
        assert F(fixture["marked_square"]) == central["MARK"]
        assert fixture["floor_scale"] == central["SCALE"]

    full, clearance = map(read_box, below_fixture["closed_union"])
    old = read_box(old_fixture["closed_cell"])
    y, f, old_q, slack = old
    q_low, q_split = previous["Q_LOW"], previous["Q_SPLIT"]
    l_cutoff, l_upper = previous["CLEARANCE"], previous["UPPER"]
    assert full == (y, f, (q_split, old_q[0]), slack)
    assert clearance == (y, f, (q_low, old_q[0]), (l_cutoff, slack[1]))
    assert q_low < Q_START < Q_JOIN < q_split
    assert slack[0] < L_START < L_END < l_cutoff < l_upper < slack[1]

    tiny = y, f, (Q_START, Q_JOIN), (L_START, L_END)
    gap = y, f, (Q_JOIN, q_split), (slack[0], l_cutoff)
    intersection = central["intersection"]
    faces = dict(
        between_new_panels=intersection(tiny, gap),
        gap_with_3519_full=intersection(gap, full),
        gap_with_3519_clearance=intersection(gap, clearance),
        between_3519_and_3509=intersection(full, old),
    )
    assert faces == dict(
        between_new_panels=(y, f, (Q_JOIN, Q_JOIN), tiny[3]),
        gap_with_3519_full=(y, f, (q_split, q_split), gap[3]),
        gap_with_3519_clearance=(y, f, gap[2], (l_cutoff, l_cutoff)),
        between_3519_and_3509=(y, f, (old_q[0], old_q[0]), slack),
    )
    assert faces["between_3519_and_3509"] == read_box(below_fixture["lower_q_face"])

    gap_knots = ((y[0], previous["Y_SPLIT"], previous["Y_TINY_SPLIT"], y[1]), f, gap[2],
                 (slack[0], F(1, 8000), F(1, 4000), L_START, L_END, l_cutoff))
    gap_tiles = tuple(product(*(pairwise(axis) for axis in gap_knots)))
    verify_cover = previous["verify_cover"]
    contains = central["contains"]
    gap_geometry = verify_cover(contains, gap, gap_tiles, (gap,))

    upper_slack = y, f, (q_low, old_q[0]), (l_upper, slack[1])
    clearance_tile = y, f, (q_low, q_split), (l_cutoff, l_upper)
    below_tiles = (*previous["partition"](full, upper_slack), clearance_tile)
    old_tiles = tuple(chain.from_iterable(lower_q["panel_groups"]().values()))
    hull = y, f, (q_low, old_q[1]), slack
    closed_union = (
        (y, f, (Q_JOIN, old_q[1]), slack),
        (y, f, hull[2], (l_cutoff, slack[1])),
        (y, f, (Q_START, old_q[1]), tiny[3]),
    )
    joined_geometry = verify_cover(
        contains, hull, (tiny, *gap_tiles, *below_tiles, *old_tiles), closed_union,
    )

    cover = central["cover"]
    guard_margins = central["guard_margins"]
    tiny_trace = guard_margins(core, connected, (*tiny[:3], slack))["strict_trace_lower"]
    gap_trace = guard_margins(core, connected, (*gap[:3], slack))["strict_trace_lower"]
    assert (tiny_trace, gap_trace) == (F(2913, 40000), F(2893, 40000))
    tiny_rows = [cover(core, connected, tiny, minimum=1)]
    gap_rows = [cover(core, connected, tile, minimum=1) for tile in gap_tiles]
    tiny_result = panel_summary(tiny, tiny_rows, tiny_trace, encode)
    gap_result = panel_summary(gap, gap_rows, gap_trace, encode)

    deficits = connected["clip_ordered"](connected["path_box"](GAP_FAILURE_PATH))
    ablation = previous["ablation"]
    whole = ablation(central, core, connected, gap, deficits)["brackets_1e12"]["total"]
    refined = [ablation(central, core, connected, tile, deficits)["brackets_1e12"]["total"]
               for tile in gap_tiles]
    assert whole == [-121139, -121138] and all(lower > 0 for lower, _ in refined)

    floor = min(tiny_result["minimum_down_1e12"], gap_result["minimum_down_1e12"],
                below_fixture["minimum_down_1e12"], old_fixture["minimum_down_1e12"])
    print(encode(dict(
        trial=central["TRIAL"], marked_square=central["MARK"],
        coordinate_order=("y", "f", "q", "L"), floor_scale=central["SCALE"],
        root_grid=core["GRID"], r291=tiny_result, r292=gap_result,
        r292_outer_knots=gap_knots, r292_partition=gap_geometry,
        shared_faces=faces, joined_closed_union=closed_union,
        joined_hull=hull, joined_geometry=joined_geometry, joined_minimum_down_1e12=floor,
        r292_unsplit_diagnostic=dict(path=GAP_FAILURE_PATH, normalized_deficits=deficits,
                                    whole=whole, refined=refined),
    ), indent=2))


if __name__ == "__main__":
    main()
