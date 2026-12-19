"""Replay the closed Central zero-q and southern grids against #3639."""
from fractions import Fraction as F
from functools import partial
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path
import sys
from traceback import extract_tb
from types import ModuleType

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BRIDGE = "14332-central-positive/verify_central_lower_q_bridge.py"
BRIDGE_RECEIPT = "14332-central-positive/central-lower-q-bridge.exact.json"
LOW_RECEIPT = "two-coupled-directions.exact.json"
CORE = "14332-mixed-core/core_floor.py"
EAST = "14332-east/east_floor.py"
PINS = {
    BRIDGE: "d9337bc96df190fce22f15ef3d9e5ecfa3cbf37ca56cff99a9f6abf4465928d1",
    BRIDGE_RECEIPT: "5417de303be992d318f6a04a750f470f89cf88273d9a7b2faa1e882b36853761",
    LOW_RECEIPT: "19f4ce8eca16dfd0c89ad39e4d10cb6fe3c460431c888ece149f83e7d34de57b",
}
TRIAL, MARK, SCALE = F(3583, 250), F(5427, 20000), 10**12
ZERO_DOMAIN = tuple(map(F, ".335 .356 .0055 0 .05".split()))
SOUTH_DOMAIN = tuple(map(F, ".335 .356 .0055 .05 .490001".split()))
SLACK_CAP = F(47, 4000)
ZERO_AXES = (
    ".335 .337 .339 .34125 .343 .345 .347 .349 .351 .353 .355 .356",
    "0 .0001 .0003 .0006 .001 .0015 .002 .0026 .0032 .0038 .0044 .005 .0054 .0055",
    "0 .01 .02 .03 .04 .05",
    ".0028 .0035 .005 .0075 .01175",
)
SOUTH_AXES = (
    ".335 .337 .339 .34125",
    "0 .0003 .001 .0015 .0024 .0034 .004 .0046 .005 .0054",
    ".40 .405 .41 .415 .42 .425 .43 .435 .44 .445 .45 .455 .46 .465 .47 .475 .48",
    ".0034 .0045 .006 .008 .01175",
)
OLD_GUARD = b"    assert 0 < bl <= bu < 1\n"
NEW_GUARD = b"    assert 0 <= bl <= bu < 1\n"
MOMENT_GUARD = "assert theta <= 1 and theta**2*h0 <= c0"


def checked(name, digest):
    data = (ROOT / name).read_bytes()
    assert sha256(data).hexdigest() == digest, name
    return data


def prepare():
    files = {name: checked(name, pin) for name, pin in PINS.items()}
    bridge = json.loads(files[BRIDGE_RECEIPT])
    files.update({name: checked(name, digest) for name, digest in bridge["source_sha256"].items()})
    for name, relative in (("core_floor", CORE), ("east_floor", EAST)):
        # Central and East use module-name imports. Execute the checked bytes directly.
        assert name not in sys.modules, name
        module = ModuleType(name)
        module.__file__ = str(ROOT / relative)
        sys.modules[name] = module
        exec(compile(files[relative], module.__file__, "exec"), vars(module))
    central = run_path(str(HERE / "verify.py"))
    original, connected, south_rounding = central["load_sources"]()
    scope = run_path(str(ROOT / BRIDGE))["scope"]
    source = files[CORE]
    assert source.count(OLD_GUARD) == 1
    zero_source = source.replace(OLD_GUARD, NEW_GUARD, 1)
    zero = {}
    exec(compile(zero_source, str(ROOT / CORE), "exec", optimize=0), zero)
    zero_rounding = connected["check_directed_arithmetic"](zero)
    assert (central["TRIAL"], central["MARK"], central["SCALE"]) == (TRIAL, MARK, SCALE)
    assert tuple(map(F, bridge["domain"])) == SOUTH_DOMAIN
    assert bridge["coordinate_order"] == ["y", "f", "q", "L"]
    for receipt in (bridge, json.loads(files[LOW_RECEIPT])):
        assert (F(receipt["trial"]), F(receipt["marked_square"])) == (TRIAL, MARK)
    assert bridge["floor_scale"] == SCALE
    return (central, connected, original, zero, scope, bridge, json.loads(files[LOW_RECEIPT]),
            south_rounding, zero_rounding, sha256(zero_source).hexdigest())


def bind(core, domain):
    return dict(core, tile=partial(core["tile"], domain=domain),
                floor=partial(core["floor"], domain=domain))


def zero_scope(core, connected, hull):
    (yl, yu), (fl, fu), (ql, qu), (ll, lu) = hull
    assert fl == 0 and (yl, yu, fu, ql, qu) == ZERO_DOMAIN
    a, h, s = (core[name] for name in ("A", "H", "S"))
    trace, entry = (1 - a - yu - fu - qu) / 2, 1 - fu - qu
    retained, largest = h - yu - fu, max(s, h - yl + 2 * lu)
    spread = F(2, 5) / yl * (5 * lu / 4)
    min_kernel, max_kernel = 2 - a - yu - fu - spread, 3 - a - yl
    assert trace > 0 and entry > 0 and 0 < entry / (1 - fu) <= 1
    assert 0 <= ll <= lu <= SLACK_CAP < F(1, 20) and 2 * lu < yl
    assert fu < min(retained, s) and largest < min(1 - lu, 1 - s, 1 - fu)
    assert (1 + 4 * fu) / 9 <= 1 and 1 < min_kernel <= max_kernel < 3
    assert 0 < core["rho"](yl) <= core["rho"](yu) < 1
    # The mixed projection terms are bounded by 5 before the RMS debit.
    m = TRIAL / 5
    assert m - fu - qu - 1 > 0
    assert max(m + yu / 4, (m + 2 + 2 * fu + 2 * s) / 3) < 5
    return dict(entry_margin=entry, axial_disk_denominator_min=1 - qu,
                shifted_capacity_lower=entry / (1 - fu), strict_trace_lower=trace,
                retained_square_lower=retained, largest_low_square_upper=largest,
                kernel_trace_bounds=(min_kernel, max_kernel),
                mixed_credit_upper_per_q=F(15, 4),
                crossing_references=connected["crossing_margins"](yl, yu))


def omitted_credit(*_):
    return F(0)


def zero_cover(central, connected, joint_only, core, panel, moments):
    y, f, q, (lower, upper) = panel
    box = y + f + q
    tile = core["tile"](box, upper)
    retained = central["retained_credit"](core, joint_only, box, panel[3], tile)
    leaves, pending, weakest = [], [""], None
    while pending:
        path = pending.pop()
        deficits = connected["clip_ordered"](connected["path_box"](path))
        if deficits is None:
            leaves.append((path, "outside_ordered_triangle", None))
            continue
        trace = 2 - core["A"] - y[1] - f[1] + f[0] * tile["bl"]
        u0, v0 = (trace + (1 - tile["bu"]) * low for low, _ in deficits)
        moment = core["moment"](u0, v0)
        theta = tile["ku"] * (tile["inv"] + core["hi"](F(3, 5)) * tile["trace_cap"])
        margin = 1 - (u0 + v0) / 3 + moment - theta**2 * moment
        assert margin > 0 and 0 <= theta < 1
        moments["minimum_margin"] = min(moments["minimum_margin"], margin)
        moments["maximum_theta"] = max(moments["maximum_theta"], theta)
        moments["calls"] += 1
        moments["zero_incident_calls"] += (q[0] == 0)
        floor = core["floor"](box, deficits, upper, slack_lower=lower) + retained
        lo, hi = core["bracket"](floor)
        if lo > 0:
            leaves.append((path, "positive", lo))
            if weakest is None or lo < weakest["bracket_1e12"][0]:
                weakest = dict(path=path, bracket_1e12=[lo, hi], normalized_deficits=deficits)
            continue
        assert len(path) < 18, (panel, path, lo)
        pending.extend((path + "1", path + "0"))
    connected["verify_tree"](leaves)
    assert weakest is not None
    return dict(panel=panel, weakest=weakest, positive=sum(v is not None for _, _, v in leaves),
                outside=sum(v is None for _, _, v in leaves), max_depth=max(len(p) for p, _, _ in leaves),
                tree_sha256=digest(central, leaves))


def digest(central, rows):
    return sha256(central["encode"](rows).encode()).hexdigest()


def knots_and_box(axes):
    knots = tuple(tuple(map(F, axis.split())) for axis in axes)
    assert all(len(axis) >= 2 and axis == tuple(sorted(set(axis))) for axis in knots)
    return knots, tuple((axis[0], axis[-1]) for axis in knots)


def summarize(central, rows, positive, outside):
    weakest = min(rows, key=lambda row: row["weakest"]["bracket_1e12"][0])
    return dict(panels=len(rows), positive_ordered_leaves=sum(row[positive] for row in rows),
                outside_ordered_leaves=sum(row[outside] for row in rows),
                max_depth=max(row["max_depth"] for row in rows),
                floor_numerator=weakest["weakest"]["bracket_1e12"][0],
                weakest_panel=weakest, panels_sha256=digest(central, rows))


def require_error(action, kind, source=None):
    try:
        action()
    except kind as error:
        if source is not None:
            assert extract_tb(error.__traceback__)[-1].line == source
    else:
        raise AssertionError("Expected rejection")


def check_endpoints(central, original, zero):
    cap = F(".0035")
    saturated = ((F(1), F(1)),) * 2

    def box(q):
        return zero["singleton"](F(".335"), F(".0055"), F(q))

    require_error(lambda: original["tile"](box(0), cap, domain=ZERO_DOMAIN),
                  AssertionError, OLD_GUARD.decode().strip())
    tile = zero["tile"](box(0), cap)
    assert tile["bl"] == tile["bu"] == 0
    require_error(lambda: zero["floor"](box(0), saturated, cap, slack_lower=cap),
                  AssertionError, MOMENT_GUARD)
    require_error(lambda: original["floor"](box(".001"), saturated, cap,
                  slack_lower=cap, domain=ZERO_DOMAIN), AssertionError, MOMENT_GUARD)
    require_error(lambda: central["mixed_credit"](box(0), cap, tile, True)(saturated),
                  ZeroDivisionError)
    domain_assertion = ("assert y_min <= yl <= yu <= y_max and 0 <= fl <= fu <= f_max "
                        "and q_min <= ql <= qu <= q_max")
    for q in ("-.001", ".051"):
        require_error(lambda: zero["tile"](box(q), cap), AssertionError, domain_assertion)
        require_error(lambda: zero["floor"](box(q), saturated, cap, slack_lower=cap),
                      AssertionError, domain_assertion)


def joins(central, low, bridge, zero, south, zero_box, south_box):
    assert low["physical_q"] == "0 <= q <= 1-f"
    slab, = (row for row in low["closed_regions"] if F(row["L_upper"]) == zero_box[3][0])
    assert tuple(map(F, slab["y"])) == zero_box[0]
    assert (F(0), F(slab["f_upper"])) == zero_box[1]
    assert zero_box[1][1] + zero_box[2][1] < 1
    assert slab["margin_floor_in_1e12"] > 0
    joined = (*zero_box[:3], (F(0), zero_box[3][1]))
    moderate = bridge["joins"]["moderate_slack"]
    moderate_box = tuple(tuple(map(F, axis)) for axis in moderate["closed_box"])
    face = central["intersection"](moderate_box, south_box)
    assert face == (*south_box[:2], (south_box[2][0],) * 2, south_box[3])
    west = bridge["joins"]["further_west"]
    west_box = tuple(tuple(map(F, axis)) for axis in west["closed_box"])
    west_face = central["intersection"](west_box, zero_box)
    assert west_face == (*west_box[:2], (zero_box[2][1],) * 2, west_box[3])
    return dict(full_low_q=dict(closed_box=joined,
                                floor_numerator=min(zero["floor_numerator"], slab["margin_floor_in_1e12"])),
                bridge_at_two_fifths=dict(face=face, floor_numerator=min(
                    south["floor_numerator"], moderate["floor_numerator"])),
                west_at_one_twentieth=dict(face=west_face, floor_numerator=min(
                    zero["floor_numerator"], west["floor_numerator"])))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    (central, connected, original, raw_zero, scope, bridge, low, south_rounding,
     zero_rounding, zero_hash) = prepare()
    zero = bind(raw_zero, ZERO_DOMAIN)
    south = bind(original, SOUTH_DOMAIN)
    joint_only = dict(connected, first_order_credit=omitted_credit)
    check_endpoints(central, original, zero)
    zero_knots, zero_box = knots_and_box(ZERO_AXES)
    south_knots, south_box = knots_and_box(SOUTH_AXES)
    zero_guards = zero_scope(zero, connected, zero_box)
    south_guards = scope(south, connected, (*south_box[:3], (F(0), SLACK_CAP)))
    moments = dict(minimum_margin=F(1), maximum_theta=F(0), calls=0, zero_incident_calls=0)
    zero_rows = [zero_cover(central, connected, joint_only, zero, panel, moments)
                 for panel in product(*map(pairwise, zero_knots))]
    incident_rows = [row for row in zero_rows if row["panel"][2][0] == 0]
    south_rows = [central["cover"](south, connected, panel, 10**8)
                  for panel in product(*map(pairwise, south_knots))]
    zero_report = summarize(central, zero_rows, "positive", "outside")
    incident = summarize(central, incident_rows, "positive", "outside")
    south_report = summarize(central, south_rows, "positive_leaves", "outside_ordered_leaves")
    moments["minimum_margin_down_1e12"] = zero["bracket"](moments.pop("minimum_margin"))[0]
    moments["maximum_theta_up_1e12"] = zero["bracket"](moments.pop("maximum_theta"))[1]
    print(central["encode"](dict(
        trial=TRIAL, marked_square=MARK, scale=SCALE, coordinate_order=("y", "f", "q", "L"),
        input_sha256={**bridge["source_sha256"], **PINS}, zero_source_sha256=zero_hash,
        zero=dict(zero_report, closed_box=zero_box, domain=ZERO_DOMAIN, knots=zero_knots,
                  guards=zero_guards, incident_to_zero=incident, moment_guards=moments,
                  directed_checks=zero_rounding),
        southern=dict(south_report, closed_box=south_box, domain=SOUTH_DOMAIN, knots=south_knots,
                      guards=south_guards, directed_checks=south_rounding),
        joins=joins(central, low, bridge, zero_report, south_report, zero_box, south_box),
    ), indent=2))


if __name__ == "__main__":
    main()
