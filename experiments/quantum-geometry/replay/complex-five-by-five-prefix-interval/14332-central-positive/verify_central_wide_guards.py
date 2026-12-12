"""Replay three guarded Central slabs with rational subdivision."""

from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path


CENTRAL = Path(__file__).resolve().parent
SOURCE_PIN = "36a2a068a4dc269c09f842c2daea38b0e5b17fe5b0e8a6e03a6943e2e7f62dbf"
COORDINATES = ("y", "f", "q", "L", "u", "v")
Y_KNOTS = tuple(map(F, ".335 .338 .34125".split()))
FULL_F = tuple(map(F, "0 .001 .0024 .0038 .0046 .0054 .0055".split()))
LOW_F = tuple(map(F, "0 .0003 .0006 .001 .0015".split()))
Q_WIDE = tuple(map(F, ".250001 .275 .30 .325 .35".split()))
Q_EAST = tuple(map(F, ".30 .32 .34 .35".split()))
SLACK_KNOTS = tuple(map(F, "0 .00025 .0005 .001 .0025 .005 .01175".split()))
COMPONENTS = (
    ("higher_slack", FULL_F, Q_WIDE, F(3, 2000)),
    ("lower_f", LOW_F, Q_WIDE, F(0)),
    ("intermediate_slack", FULL_F, Q_EAST, F(1, 1000)),
)
UNIT = (F(0), F(1))


def halves(box, axis):
    lo, hi = box[axis]
    midpoint = (lo + hi) / 2
    return tuple(box[:axis] + (child,) + box[axis + 1:]
                 for child in ((lo, midpoint), (midpoint, hi)))


def cover(panel, lower, encode):
    fingerprint = sha256()
    leaves = outside = deepest = 0
    weakest = None
    counts = [0] * len(COORDINATES)
    dyadic = F(0)

    def traverse(box, path, depths, value):
        nonlocal leaves, outside, deepest, weakest, dyadic
        deepest = max(deepest, len(path))
        if value is None or value[0] > 0:
            fingerprint.update(encode((path, value)).encode() + b"\n")
            dyadic += F(1, 2**len(path))
            if value is None:
                assert box[4][0] > box[5][1]
                outside += 1
            else:
                leaves += 1
                if weakest is None or value < weakest["bracket_1e12"]:
                    weakest = dict(bracket_1e12=value, box=box, path=path)
            return

        assert len(path) < 40 and leaves + outside < 40000, (box, path, value)
        # Start with the two deficit coordinates, then split the weakest lower bound.
        if len(path) < 4:
            eligible = (4 + len(path) % 2,)
        else:
            depth_limit = min(depths) + 5
            eligible = tuple(i for i, depth in enumerate(depths) if depth <= depth_limit)
        options = []
        for axis in eligible:
            children = halves(box, axis)
            bounds = tuple(map(lower, children))
            score = min(bound[0] for bound in bounds if bound is not None)
            options.append((score, -depths[axis], axis, children, bounds))
        _, _, axis, children, bounds = max(options)
        counts[axis] += 1
        deeper = tuple(depth + (i == axis) for i, depth in enumerate(depths))
        for bit, (child, bound) in enumerate(zip(children, bounds, strict=True)):
            traverse(child, path + ((axis, bit),), deeper, bound)

    box = panel + (UNIT, UNIT)
    traverse(box, (), (0,) * len(COORDINATES), lower(box))
    assert dyadic == 1 and sum(counts) + 1 == leaves + outside and weakest is not None
    return dict(panel=box, positive_ordered_leaves=leaves, strict_outside_leaves=outside,
                splits=dict(zip(COORDINATES, counts, strict=True)), max_depth=deepest,
                tree_sha256=fingerprint.hexdigest(), weakest=weakest)


def replay():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    source = CENTRAL / "verify.py"
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_PIN, source.name
    central = run_path(str(source))
    core, connected, rounding = central["load_sources"]()
    encode = central["encode"]
    mixed_credit = central["mixed_credit"]

    @lru_cache(maxsize=4096)
    def prepare(outer):
        y, f, q, slack = outer
        box = y + f + q
        tile = core["tile"](box, slack[1])
        retained = central["retained_credit"](core, connected, box, slack, tile)
        mixed = mixed_credit(box, slack[1], tile, True, lo=core["lo"], hi=core["hi"])
        return box, retained, mixed, 1 - tile["bu"], 1 - tile["bl"]

    def lower(box):
        ordered = connected["clip_ordered"](box[4:])
        if ordered is None:
            return None
        flat, retained, mixed, cap_lo, cap_hi = prepare(box[:4])
        slack_lo, slack_hi = box[3]
        physical = tuple((cap_lo * lo, cap_hi * hi) for lo, hi in ordered)
        signed = core["floor"](flat, ordered, slack_hi, slack_lower=slack_lo)
        return tuple(core["bracket"](signed + mixed(physical) + retained))

    component_results = {}
    for name, f_knots, q_knots, slack_start in COMPONENTS:
        slack_knots = (slack_start,) + tuple(knot for knot in SLACK_KNOTS if knot > slack_start)
        rows = []
        for q in reversed(tuple(pairwise(q_knots))):
            knots = (Y_KNOTS, f_knots, q, slack_knots)
            assert all(tuple(sorted(set(axis))) == axis for axis in knots)
            box = tuple((axis[0], axis[-1]) for axis in knots)
            full_slack = (SLACK_KNOTS[0], SLACK_KNOTS[-1])
            guards = central["guard_margins"](core, connected, box[:3] + (full_slack,))
            panels = [cover(panel, lower, encode) for panel in product(*map(pairwise, knots))]
            weakest = min(panels, key=lambda panel: panel["weakest"]["bracket_1e12"])["weakest"]
            rows.append(dict(closed_box=box, knots=knots, guards=guards, outer_panels=len(panels),
                             floor_numerator=weakest["bracket_1e12"][0], weakest=weakest,
                             maximum_depth=max(panel["max_depth"] for panel in panels),
                             positive_ordered_leaves=sum(panel["positive_ordered_leaves"] for panel in panels),
                             strict_outside_leaves=sum(panel["strict_outside_leaves"] for panel in panels),
                             panels_sha256=sha256(encode(panels).encode()).hexdigest()))
        assert {row["closed_box"][2] for row in rows} == set(pairwise(q_knots))
        component_results[name] = dict(
            closed_box=((Y_KNOTS[0], Y_KNOTS[-1]), (f_knots[0], f_knots[-1]),
                        (q_knots[0], q_knots[-1]), (slack_start, SLACK_KNOTS[-1])),
            floor_numerator=min(row["floor_numerator"] for row in rows), q_bands=rows,
        )
    result = dict(trial=central["TRIAL"], marked_square=central["MARK"],
                  floor_denominator=central["SCALE"], coordinate_order=COORDINATES,
                  source_sha256={"14332-central-positive/verify.py": SOURCE_PIN, **central["SOURCE_PINS"]},
                  directed_checks=rounding, other_deficit_order="transposition", components=component_results)
    return encode(result, indent=2)


if __name__ == "__main__":
    print(replay())
