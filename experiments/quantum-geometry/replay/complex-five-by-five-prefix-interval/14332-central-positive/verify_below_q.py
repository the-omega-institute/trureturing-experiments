"""Replay the guarded central exclusion below q = 2/5."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import chain, combinations, pairwise, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SOURCE_PINS = {
    "verify.py": "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf",
    "verify_lower_q.py": "d156601fa8222ba061cffb37fc24139c572c43da171aff8c1aef487d2e8e7a42",
}
Q_LOW, Q_SPLIT, Q_TINY_SPLIT = F(7, 20), F(3, 8), F(31, 80)
Y_SPLIT, Y_TINY_SPLIT = F(27, 80), F(17, 50)
TINY, CLEARANCE, UPPER = F(1, 2000), F(1, 1000), F(1, 500)
FAILURE_PATH = "010001110101011100"


def partition(full_slack, upper_slack):
    y, f, q, slack = full_slack
    early_knot = F(1, 8000)
    early_y = pairwise((y[0], Y_SPLIT, Y_TINY_SPLIT, y[1]))
    early_slack = tuple(pairwise((slack[0], early_knot, F(1, 4000), TINY)))
    # The y-major order preserves the reviewed panel digest.
    for y_band, band in product(early_y, early_slack):
        split = band[0] == slack[0] or (band[0] == early_knot and y_band == (Y_SPLIT, Y_TINY_SPLIT))
        q_knots = (q[0], Q_TINY_SPLIT, q[1]) if split else q
        for q_band in pairwise(q_knots):
            yield y_band, f, q_band, band
    for y_band, band in product(pairwise((y[0], Y_SPLIT, y[1])), pairwise((TINY, CLEARANCE, UPPER))):
        yield y_band, f, q, band
    yield upper_slack


def verify_cover(contains, hull, panels, regions):
    for panel in panels:
        assert all(a <= lo < hi <= b for (a, b), (lo, hi) in zip(hull, panel, strict=True))
    for left, right in combinations(panels, 2):
        assert any(min(b, d) <= max(a, c) for (a, b), (c, d) in zip(left, right, strict=True))

    # Membership is constant on each endpoint or adjacent open interval stratum.
    representatives = []
    for axis in zip(hull, *panels, *regions, strict=True):
        knots = sorted({endpoint for interval in axis for endpoint in interval})
        assert (knots[0], knots[-1]) == axis[0]
        representatives.append([*knots, *((a + b) / 2 for a, b in pairwise(knots))])
    checked = covered = 0
    for point in product(*representatives):
        target = any(contains(region, point) for region in regions)
        assert any(contains(panel, point) for panel in panels) == target, point
        checked += 1
        covered += target
    return dict(strata_checked=checked, covered_strata=covered)


def ablation(central, core, connected, panel, deficits):
    y, f, q, band = panel
    box = y + f + q
    tile = core["tile"](box, band[1])
    retained = central["retained_credit"](core, connected, box, band, tile)
    physical = tuple(((1 - tile["bu"]) * a, (1 - tile["bl"]) * b) for a, b in deficits)
    mixed = central["mixed_credit"](box, band[1], tile, True, lo=core["lo"], hi=core["hi"])(physical)
    signed = core["floor"](box, deficits, band[1], slack_lower=band[0])
    detail = core["floor"](box, deficits, band[1], slack_lower=band[0], detail=True)
    bracket = core["bracket"]
    assert detail["joint"] == bracket(signed)
    return dict(panel=panel, brackets_1e12=dict(
        signed_before_shared_allocation=detail["signed"],
        shared_allocation_gain=detail["gain"],
        signed_including_shared_allocation=detail["joint"],
        mixed=bracket(mixed),
        retained=bracket(retained),
        without_mixed=bracket(signed + retained),
        without_retained=bracket(signed + mixed),
        total=bracket(signed + mixed + retained),
    ))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for name, digest in SOURCE_PINS.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest, name

    central = run_path(str(HERE / "verify.py"))
    prior = run_path(str(HERE / "verify_lower_q.py"))
    core, connected, _ = central["load_sources"]()
    y, f, prior_q, slack = (prior[name] for name in ("Y", "SMALL_SQUARE", "Q", "L"))
    accepted_cell = y, f, prior_q, slack
    full_slack = y, f, (Q_SPLIT, prior_q[0]), slack
    upper_slack = y, f, (Q_LOW, prior_q[0]), (UPPER, slack[1])
    clearance = y, f, (Q_LOW, Q_SPLIT), (CLEARANCE, UPPER)
    lower_hull = y, f, (Q_LOW, prior_q[0]), slack
    extended_hull = y, f, (Q_LOW, prior_q[1]), slack
    closed_union = (full_slack, (y, f, upper_slack[2], (CLEARANCE, slack[1])))
    joined_union = (
        (y, f, (Q_SPLIT, prior_q[1]), slack),
        (y, f, extended_hull[2], (CLEARANCE, slack[1])),
    )
    intersection = central["intersection"]
    seam = intersection(full_slack, accepted_cell)
    assert seam == (y, f, (prior_q[0],) * 2, slack)
    assert intersection(clearance, full_slack) == (y, f, (Q_SPLIT,) * 2, clearance[3])
    assert intersection(clearance, upper_slack) == (y, f, clearance[2], (UPPER,) * 2)

    panels = tuple(partition(full_slack, upper_slack))
    native_geometry = verify_cover(central["contains"], lower_hull, panels, (full_slack, upper_slack))
    geometry = verify_cover(central["contains"], lower_hull, (*panels, clearance), closed_union)
    accepted_panels = tuple(chain.from_iterable(prior["panel_groups"]().values()))
    joined_geometry = verify_cover(
        central["contains"], extended_hull, (*panels, clearance, *accepted_panels), joined_union
    )
    guards = central["guard_margins"](core, connected, lower_hull)
    assert guards["strict_trace_lower"] == F(2393, 40000)

    rows = [central["cover"](core, connected, panel, minimum=1) for panel in (*panels, clearance)]
    encode = central["encode"]
    original_digest = sha256(encode(rows[:-1]).encode()).hexdigest()
    weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
    floor = weakest["weakest"]["bracket_1e12"][0]
    assert floor == 28839 and rows[-1]["weakest"]["bracket_1e12"] == [381643, 381644]

    deficits = connected["clip_ordered"](connected["path_box"](FAILURE_PATH))
    refined = (Y_SPLIT, Y_TINY_SPLIT), f, (Q_SPLIT, Q_TINY_SPLIT), (slack[0], F(1, 8000))
    assert deficits is not None and refined in panels
    unsplit_case = ablation(central, core, connected, full_slack, deficits)
    refined_case = ablation(central, core, connected, refined, deficits)
    assert unsplit_case["brackets_1e12"]["total"] == [-870371637, -870371636]
    assert refined_case["brackets_1e12"]["total"] == [96584227, 96584228]
    for key in ("without_mixed", "without_retained"):
        assert refined_case["brackets_1e12"][key][1] < 0

    print(encode(dict(
        trial=central["TRIAL"],
        marked_square=central["MARK"],
        coordinate_order=("y", "f", "q", "L"),
        floor_scale=central["SCALE"],
        root_grid=core["GRID"],
        closed_union=closed_union,
        union_with_lower_q=joined_union,
        lower_q_face=seam,
        strict_trace_lower=guards["strict_trace_lower"],
        partition_geometry=native_geometry,
        geometry=geometry,
        geometry_with_lower_q=joined_geometry,
        panels=len(rows),
        positive_leaves=sum(row["positive_leaves"] for row in rows),
        outside_ordered_leaves=sum(row["outside_ordered_leaves"] for row in rows),
        maximum_depth=max(row["max_depth"] for row in rows),
        minimum_down_1e12=floor,
        partition_panels_sha256=original_digest,
        ordered_cover_sha256=sha256(encode(rows).encode()).hexdigest(),
        weakest_panel=weakest,
        clearance_panel=rows[-1],
        unsplit_bound_check=dict(
            path=FAILURE_PATH, normalized_deficits=deficits, unsplit=unsplit_case, refined=refined_case
        ),
    ), indent=2))


if __name__ == "__main__":
    main()
