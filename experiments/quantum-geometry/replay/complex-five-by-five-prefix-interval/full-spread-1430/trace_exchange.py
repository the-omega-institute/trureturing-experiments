"""Rational trace-exchange comparisons for the trial 14.30 pencil."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from inspect import getsource
import json
from pathlib import Path
from runpy import run_path


TRIAL, A, MARGIN = Q(143, 10), Q(7, 50), Q(1, 100000)
ALPHA, CUBIC, OMEGA = Q(5, 2), Q(125, 16), Q(2125, 64)
SOLVER_PINS = {
    "full-spread-1431/replay_1431.py": "8e9e0b808fd10f517efa16108048b8379789bb5d3ab359cfdc2fa9b8b00a4444",
    "full-spread-1431/west.py": "63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547",
    "full-spread-1432/replay_1432.py": "268980f0458cf66cee7c1cc1609788c76492a49258a5382a97724a7a6a6bf899",
    "verify_full_spread.py": "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967",
    "verify_reference_secant.py": "dc1e121c94e8c83d7f6c002c2f6e91874725f9ae4c622da652a2c50474bddb19",
}


def checked_bytes(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return data


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new, 1)


def load_solver(root):
    for name, digest in SOLVER_PINS.items():
        checked_bytes(root / name, digest)
    landed = run_path(str(root / "full-spread-1431/replay_1431.py"))
    loader = getsource(landed["load"])
    # R358 comparison changes carried into R364. The callback exposes the
    # landed branch coefficients for the remaining rectangles in that branch.
    patches = [
        ("TRIAL = Q(1431, 100)", "TRIAL = Q(143, 10)"),
        ('top_cap = Q(".05")', 'top_cap = Q(".055")'),
        ("                D = deficit(rho)",
         "                D = max(deficit(rho), min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))"),
        ("def cubic_floor(f_lower, T_perp, pure_share, cubic_weight):",
         "def cubic_floor(f_lower, T_perp, pure_share, cubic_weight, top):"),
        ("                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+3*cubic_weight*d0/(1-d0))",
         """                q = 3*d0/(1-d0)
                if top <= lo:
                    g = root_ceiling(Q(5,8)*top*(2*hi-top))
                    e = root_ceiling(d0**3/(1-d0))
                    for beta in (Q(1,50), Q(1,20), Q(1,10), Q(1,4), Q(1,2)):
                        eta = root_ceiling(beta*f_lower)+g+e
                        q_beta = min(q,eta**2)
                        low_beta = (1-d0)*min(pure_share*beta,
                            cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*q_beta))
                        full_high = pure_share*min((1-d0)*(d0-w), Q(3,10)*(Q(7,10)-w), (Q(7,10)-w)/8)
                        best = max(best, 2*min(low_beta, full_high))
                low = (1-d0)*cubic_weight*pure_share*f_lower/(pure_share+cubic_weight*q)"""),
        ("share*c,Q(125,16)*k)", "share*c,Q(125,16)*k,top)"),
        ("share*c_pair,Q(65,8)*k)", "share*c_pair,Q(65,8)*k,top)"),
        ('        trees.append([branch_name,',
         '        capture_branch(branch_name, locals())\n        trees.append([branch_name,'),
    ]
    hook = '    scope = dict(west)'
    before_compile = (
        '    marker = \'    scope = {"__name__":\'\n'
        '    loader = replace_once(loader, marker, injection + marker)\n'
    )
    injection = ''.join(
        f"    source = replace_once(source, {old!r}, {new!r})\n" for old, new in patches
    )
    scope = dict(landed, replace_once=replace_once, injection=injection)
    patched = replace_once(
        loader, hook, before_compile + "    scope = dict(west, replace_once=replace_once, injection=injection)"
    )
    exec(compile(patched, "<14.30 loader>", "exec"), scope)
    regional, west = scope["load"]()
    assert (regional["TRIAL"], regional["A"], regional["MARGIN"]) == (TRIAL, A, MARGIN)
    for ones in range(5):
        for last in (Q(0), Q(1)):
            squares = [Q(1)] * ones + [Q(1, 2)] * (4 - ones) + [last]
            assert (sum(squares) - 2)**2 + 2 - sum(x*x for x in squares) >= Q(1, 2)
    return landed["report"], regional, west


def side_bounds(trace, budget, k):
    assert budget < Q(1, 2)
    for cut in map(Q, (".17", ".18", ".19", ".20", ".21", ".22", ".23", ".24", ".249")):
        if trace > 2 + 3*cut and min((2+k)*t*(trace-2-t) for t in (cut, Q(1, 2))) > budget:
            break
    else:
        return None
    # Pack the top three squares into [0,1] and use sum(bottom squared) <= b².
    # Concavity lets the endpoint tests exclude every b in [small, 2*cut].
    bottom_cap = 2*cut
    if 2*bottom_cap*(trace-2-bottom_cap) > budget:
        for small in map(Q, (".15", ".16", ".17", ".18", ".19", ".20", ".21",
                             ".22", ".23", ".24", ".25", ".26", ".27", ".28", ".30")):
            if small < bottom_cap and 2*small*(trace-2-small) > budget:
                return cut, small, True
    return cut, bottom_cap, False


first_order_gap = run_path(str(Path(__file__).with_name("low_comparisons.py")))["enhanced_gap"]


def side_bounds_first_order(trace, budget, k, lo, hi, root_ceiling):
    direct = side_bounds(trace, budget, k)
    if direct is not None:
        return direct
    for cut in (Q(".23"), Q(".235"), Q(".24"), (trace-2)/3-Q(1, 100000)):
        if not 0 < cut < Q(1, 4) or trace <= 2+3*cut:
            continue
        if not first_order_gap(trace, cut, Q(1, 2), k, budget, 1-A-hi, lo, root_ceiling):
            continue
        limit = 2*cut
        for small in map(Q, (".20", ".21", ".22", ".23", ".24", ".25", ".26", ".27", ".28", ".30")):
            if small < limit and min(2*b*(trace-2-b) for b in (small, limit)) > budget:
                return cut, small, True
        return cut, limit, False
    return None


def marked_comparison(box, v):
    zl, zh, fl, fh = box
    r, rmax = v["r"], v["Rmax"]
    lo, hi, u = v["lo"], v["hi"], v["u"]
    curvature, slope, penalty = v["curvature"], v["pack_slope"], v["penalty"]
    left = fl*(slope*r-penalty-curvature*fl)
    secant = slope*(r+zl)-penalty-curvature*(fl+fh)
    left += min(Q(0), secant)*(fh-fl)
    rate = v["rate"] + slope*fl
    delta_floor = max(Q(0), 2*fl-v["r0"](lo)-zh)
    left += v["delta_credit"]*delta_floor-v["slack"]
    if v["rate"] == v["large"]:
        rl, rh = r+zl, min(rmax, v["r0"](lo)+zh)
        if rl > rh:
            return None
        h = 1+(v["s"](hi)-fh)/(2*max(u, rh))
        leverage = v["J"]+v["leverage"]
        alternative = v["P"]*rl+leverage*min(fl*(rl-fl), fh*(rl-fh))+v["G"]*h*(rl-fh)
        alternative += v["delta_credit"]*delta_floor-v["cross_penalty"]*fh-v["B"]-MARGIN
        if alternative > left+rate*zl:
            rate = v["P"]+leverage*fl+v["G"]*h
            left = alternative-rate*zl
    return left, rate


def witness_extra(d, bottom_cap, fl, top, hi, max_pure, slope, up, down):
    if fl == 0:
        return Q(0)
    overlap = up(Q(5, 8)*top*(2*hi-top))
    best = Q(0)
    for cut in (d+Q(1, 200), d+Q(1, 100), d+Q(1, 50), d+Q(3, 100)):
        b = min(bottom_cap, max_pure/(1-cut))
        error = up(cut**3/(1-cut))
        residual = max(Q(0), (1-b)*down(fl)-up(b)*(overlap+error))
        near = (1-cut)*CUBIC*residual**2
        far = (slope-OMEGA*bottom_cap)*(cut-d)
        best = max(best, min(near, far))
    return best


def exchange(box, v, reg, tighten=True, allow_first_order=False):
    comparison = marked_comparison(box, v)
    if comparison is None:
        return "empty", None, None
    left, rate = comparison
    zl, zh, fl, fh = box
    lo, hi, u, budget, k, r = (v[name] for name in ("lo", "hi", "u", "B", "k", "r"))
    marked = left+rate*zl
    if marked > 0:
        return "marked", marked, None
    assert rate > 0
    top = min(zh, -left/rate)
    assert 0 <= zl <= top <= zh
    if top > lo:
        return "open", None, None
    up, down = reg["root_ceiling"], reg["root_floor"]
    trace = 3-A+(lo-top)/4-up(Q(15, 16)*top*(2*hi-top))
    bounds = (side_bounds_first_order(trace, budget, k, lo, hi, up)
              if allow_first_order else side_bounds(trace, budget, k))
    if bounds is None:
        return "open", None, None
    cut, bottom_cap, tightened = bounds
    if not tighten:
        bottom_cap, tightened = 2*cut, False
    erased = min(u, r+zl-fh)
    rho = reg["grid_floor"](erased)
    assert 0 < rho <= erased and 0 <= fl <= fh < Q(1, 3)
    d = max(reg["deficit"](rho), min(Q(19999, 100000), (rho+fl)/(2*(1-fl)+rho)))
    assert 0 < d < Q(1, 5)
    best = None
    slopes = sorted({OMEGA*bottom_cap, OMEGA*(1-d), Q(8), Q(12), Q(16), Q(20), Q(24)})
    for slope in slopes:
        if not OMEGA*bottom_cap <= slope <= OMEGA*(1-d):
            continue
        wit = witness_extra(d, bottom_cap, fl, top, hi, (MARGIN-marked)/(k*OMEGA), slope, up, down)
        for small in map(Q, (".01", ".016", ".024", ".036")):
            if not small < d or slope > OMEGA*(1-small):
                continue
            eta = 2/(1-small)+(1/(1-small)**2+Q(3, 2)/(1-small))*up(bottom_cap)
            mu = 1+3*ALPHA/CUBIC
            loss = ALPHA*(2*rho*eta+mu*rho*rho)
            if rho <= eta*small or mu*small >= 1 or slope <= loss:
                continue
            near = ALPHA*rho*rho+(slope-loss)*min(small, fl/(2-fl))
            comp = min(near, slope*small)
            reserve = min(left+rate*z+k*(slope*(-4*A+lo-z+2*d)+2*(comp+wit)) for z in (zl, top))
            row = (reserve, rho, d, slope, small, comp, wit, cut, bottom_cap, trace, top, tightened)
            if best is None or row > best:
                best = row
    if best is None:
        return "open", None, None
    return ("exchange" if best[0] > 0 else "open"), best[0], best[1:]


def canonical(value):
    return json.dumps(value, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()


def replay_panel(lo, hi, mark, depth, extra, report, reg, west, allow_first_order=False):
    branches = {}

    def capture_branch(name, values):
        assert name not in branches
        branches[name] = dict(values)

    reg["capture_branch"] = capture_branch
    original, floors = report(reg, west, (lo, hi, mark), depth)
    assert (tuple(map(Q, original["closed_y"])), Q(original["reference_mark"])) == ((lo, hi), mark)

    records, roots, first_boxes = [], {}, []
    counts = Counter()
    branch_counts = {}
    control_open = 0
    fields = (
        "rho", "D", "trace_slope", "small_deficit_cut", "completion_each_over_k",
        "witness_cubic_each_over_k", "forbidden_band_lower", "bottom_sum_upper",
        "trace_lower", "active_z_upper", "bottom_sum_tightened",
    )

    def cover(branch, box, depth_left):
        nonlocal control_open
        how, reserve, data = exchange(box, branches[branch], reg, allow_first_order=allow_first_order)
        if how == "open":
            assert depth_left, (branch, box, reserve)
            zl, zh, fl, fh = box
            split_z = 2*(zh-zl) >= fh-fl and zl < zh
            a, b = (zl, zh) if split_z else (fl, fh)
            faces = reg["split"](a, b)
            reg["closed_partition"](faces, a, b)
            for a, b in faces:
                cover(branch, (a, b, fl, fh) if split_z else (zl, zh, a, b), depth_left-1)
            return
        counts[how] += 1
        branch_counts[branch][how] += 1
        row = {"branch": branch, "closed_zf": list(map(str, box)), "comparison": how}
        if reserve is not None:
            assert reserve > 0
            row["reserve_above_margin"] = str(reserve)
        if data is not None:
            floors.add(data[0])
            row.update(zip(fields, (*map(str, data[:-1]), data[-1]), strict=True))
            if data[-1] and exchange(box, branches[branch], reg, tighten=False, allow_first_order=allow_first_order)[0] == "open":
                control_open += 1
        records.append(row)

    for branch, *encoded, tree in original["trees"]:
        root = tuple(map(Q, encoded))
        roots[branch] = encoded
        branch_counts[branch] = Counter()
        boxes = []
        west["check_tree"](tree, root, Counter(), boxes, set())
        first_boxes.extend(boxes)
        for box in boxes:
            cover(branch, tuple(map(Q, box)), extra)
    assert set(branches) == set(roots)
    assert first_boxes == original["unresolved_zf_boxes"]
    minimum = min((row for row in records if "reserve_above_margin" in row),
                  key=lambda row: Q(row["reserve_above_margin"]), default=None)
    affine = original["min_exact_affine_reserve"]
    signed = original["min_exact_squared_gap"]
    assert all(Q(value) > 0 for value in (affine, signed) if value is not None)
    inherited_counts = dict(original["cells"])
    finite_latitude_only = inherited_counts.pop("finite_latitude_only_at_same_cell", 0)
    actual = {
        "closed_y": original["closed_y"], "reference_mark": str(mark),
        "marked_deficit_cap": str(Q(".055")), "inherited_depth": depth, "extra_depth": extra,
        "root_boxes": roots, "empty_branches": original["empty_branches"],
        "inherited_counts": inherited_counts, "first_pass_unresolved": len(first_boxes),
        "finite_latitude_only_at_same_cell": finite_latitude_only,
        "min_inherited_affine_reserve_above_margin": affine, "min_inherited_signed_square_reserve": signed,
        "terminal_counts": dict(counts), "added_counts_by_branch": branch_counts,
        "tightened_bottom_sum_cells": sum(row.get("bottom_sum_tightened", False) for row in records),
        "same_cell_controls_open_with_only_2c_bottom_cap": control_open,
        "min_added_reserve_above_margin": minimum["reserve_above_margin"] if minimum else None,
        "minimum_added_cell": minimum, "added_ledger_sha256": sha256(canonical(records)).hexdigest(),
        "phase_floors": len(floors), "open_cells": 0, "worst_open": None,
    }
    return actual, floors, records
