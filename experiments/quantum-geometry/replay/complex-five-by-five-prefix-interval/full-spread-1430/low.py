"""Replay the exact 14.30 low-spread panel certificate."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

ROOT = Path(__file__).resolve().parent
COMPARISONS = run_path(str(ROOT / "low_comparisons.py"))
TRIAL, A, MARGIN = (COMPARISONS[name] for name in ("TRIAL", "A", "MARGIN"))

FAMILIES = {
    "r358-low": (Q(623, 2500), 96, 15),
    "r359-low": (Q(1017, 4000), 5, 15),
    "r362-low": (Q(259, 1000), 8, 17),
    "r363-low-joint": (Q(269, 1000), 7, 18),
    "r365-low-choices": (Q(7, 25), 2, 22),
}
BARE = "all marked spectra by bare scalar comparison"
RECIPROCAL = "all marked spectra by reciprocal scalar comparison"
SPLIT = "closed marked split"


def bounds_of(row):
    return (*map(Q, row["closed_y"]), Q(row["mark"]))


def check_schedule(rows):
    assert tuple(dict.fromkeys(row["family"] for row in rows)) == tuple(FAMILIES)
    end = Q(0)
    for family, grouped in groupby(rows, key=lambda row: row["family"]):
        family_end, count, _ = FAMILIES[family]
        panels = list(grouped)
        assert len(panels) == count, family
        for row in panels:
            assert set(row) == {"closed_y", "mark", "family", "comparison"}
            lo, hi, u = bounds_of(row)
            assert lo == end and lo < hi <= family_end, (family, lo, hi, end)
            assert 0 < u < Q(1, 2) and min(1-A-A/u, 1+A-A/u) > 0
            if hi <= Q(11, 200):
                expected = BARE
            elif hi <= Q(31, 500):
                expected = RECIPROCAL
            else:
                expected = SPLIT
            assert row["comparison"] == expected
            end = hi
        assert end == family_end


def root_parameters(solver, bounds):
    lo, hi, u = bounds
    budget, minimum = solver["budget"], solver["minimum"]
    b = budget(lo)
    step = Q(1, solver["SCALE"])
    v = solver["root_floor"](b/6) + step
    assert (v-step)**2 <= b/6 < v*v
    k = 1/(9*(3+2*v))
    p, j, g = (2+k)*u, 2+k*(1+2*u), 5*k*u
    coarse = next(f for i in range(100, 201) for f in (Q(i, 1000),)
                  if 2*p*f+j*f*f > b+MARGIN)
    s = lambda y: 1-A-y
    r = s(hi)-u
    r_max = b/p
    large, small = p+g, p+g*(1+s(hi)/(2*u))
    large_min = minimum(lambda y: large*(s(y)-u)+g*s(y)/2-budget(y), lo, hi)
    small_min = minimum(lambda y: small*(s(y)-u)-budget(y), lo, hi)
    return {
        "R >= u": (max(Q(0), 2*u-s(lo)), min(r_max-r, (MARGIN-large_min)/large), Q(0), coarse),
        "R <= u": (Q(0), min(u-r, r_max-r, (MARGIN-small_min)/small), Q(0), coarse),
    }


def terminals(tree, box):
    label, *data = tree
    zl, zh, fl, fh = box
    if label == "z":
        mid = (zl+zh)/2
        yield from terminals(data[0], (zl, mid, fl, fh))
        yield from terminals(data[1], (mid, zh, fl, fh))
    elif label == "f":
        mid = (fl+fh)/2
        yield from terminals(data[0], (zl, zh, fl, mid))
        yield from terminals(data[1], (zl, zh, mid, fh))
    else:
        yield label, data, box


def verify_roots(panel, expected):
    remaining = dict(expected)
    for name, zl, zh in panel["empty_branches"]:
        root = remaining.pop(name)
        assert tuple(map(Q, (zl, zh))) == root[:2] and root[0] > root[1], name
    for name, zl, zh, fl, fh, _ in panel["trees"]:
        root = remaining.pop(name)
        assert tuple(map(Q, (zl, zh, fl, fh))) == root and 0 <= root[0] <= root[1], name
        assert root[2] == 0 and root[3] == Q(panel["coarse_f_cap"])
    assert not remaining, remaining


def verify_panel(solver, check_tree, row, depth):
    bounds = lo, hi, u = bounds_of(row)
    if row["comparison"] == BARE:
        assert lo == 0 and 0 < hi < Q(24, 25)*u and 1-A-hi > u
        assert min((i-2)*(i-3) for i in range(5)) == 0
        reserve = 2*u*(1-A-hi-u)-solver["budget"](hi)
        assert reserve == Q(159, 320000) > MARGIN
        return {"minimum_excess": reserve, "counts": {"bare_mark": 1}}, set(), None

    panel, used = solver["band"](*bounds, depth_limit=depth)
    assert tuple(map(Q, panel["closed_y"])) == (lo, hi)
    assert Q(panel["reference_mark"]) == u and not panel["unresolved_zf_boxes"]
    if row["comparison"] == RECIPROCAL:
        assert Q(panel["reciprocal_mark_excess"]) > MARGIN
        assert not used and not panel["trees"] and not panel["empty_branches"]
        return {"minimum_excess": Q(panel["reciprocal_mark_excess"]),
                "counts": panel["cells"]}, set(), None

    expected = root_parameters(solver, bounds)
    verify_roots(panel, expected)
    counts, unresolved, floors = Counter(), [], set()
    f_zero = 0
    affine, squared = [], []
    tree_receipts = []
    for name, *geometry, tree in panel["trees"]:
        box = tuple(map(Q, geometry))
        check_tree(tree, box, counts, unresolved, floors)
        zero_leaves = 0
        for label, values, (zl, _, fl, fh) in terminals(tree, box):
            zero_leaves += fl == 0
            if label == "empty":
                continue
            assert label != "unresolved"
            sign, gap, rho = values
            affine.append(Q(sign))
            if gap is not None:
                squared.append(Q(gap))
            if rho is not None:
                erased = min(u, 1-A-hi-u+zl-fh)
                assert Q(rho) == solver["grid_floor"](erased) and Q(rho) > 0
        assert zero_leaves > 0
        f_zero += zero_leaves
        tree_receipts.append([name, digest(tree)])
    assert not unresolved and counts == panel["cells"]
    assert floors == used == set(map(Q, panel["phase_floors"]))
    min_affine, min_squared = min(affine, default=None), min(squared, default=None)
    assert min_affine == optional_q(panel["min_exact_affine_reserve"])
    assert min_squared == optional_q(panel["min_exact_squared_gap"])
    receipt = dict(counts=dict(counts), min_affine=min_affine, min_squared=min_squared,
                   phase_floors=len(floors), f_zero_leaves=f_zero,
                   empty_branches=len(panel["empty_branches"]),
                   nonempty_branches=len(panel["trees"]), tree_hashes=tree_receipts)
    return receipt, used, panel


def optional_q(value):
    return Q(value) if value is not None else None


def digest(value):
    return sha256(encode(value).encode()).hexdigest()


def encode(value):
    return json.dumps(value, sort_keys=True, default=str, separators=(",", ":"), allow_nan=False)


def replay(landed, data):
    assert (Q(data["trial"]), Q(data["cap_A"])) == (TRIAL, A)
    rows = data["panels"]
    check_schedule(rows)
    west = COMPARISONS["load_landed"](landed)
    results = {}
    for family, grouped in groupby(rows, key=lambda row: row["family"]):
        solver = COMPARISONS["load_family"](west, family)
        panels, floors, counts = [], set(), Counter()
        for row in grouped:
            receipt, used, _ = verify_panel(solver, west["check_tree"], row, FAMILIES[family][2])
            panels.append(dict(closed_y=row["closed_y"], mark=row["mark"], **receipt))
            floors.update(used)
            counts.update(receipt["counts"])
        phase = []
        for rho in sorted(floors):
            ratio, ceiling, tiles = solver["phase"](rho)
            deficit = solver["deficit"](rho)
            assert 0 < deficit < Q(1, 5) and (2*ratio+1)*rho > 1
            assert ceiling < 0 and tiles > 0
            phase.append([rho, deficit, ratio, ceiling, tiles])
        assert phase
        results[family] = dict(panels=panels, counts=dict(counts),
                               phase_floors=len(phase), phase_tiles=sum(r[4] for r in phase),
                               phase_ceiling=max(r[3] for r in phase),
                               phase_sha256=digest(phase))
    return dict(model="MODEL", trial=TRIAL, cap_A=A, closed_y=[Q(0), Q(7, 25)],
                panel_count=len(rows), strict_budget_excess_lower=MARGIN, families=results,
                schedule_sha256=digest(data))
