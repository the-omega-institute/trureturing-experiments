"""Exact finite central cover for the Chapter 39 trial 14333/1000."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import runpy
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
BARRIER = HERE / "sources" / "barrier.py"
EXPECTED = HERE / "expected"
TARGET = F(14333, 1000)
D_FULL, D_LOW = F(1, 20), F(21, 1600)
SLACK_CUT = F(21, 2000)
SCALE = 10**12
MARGIN = F(1, SCALE)

def json_text(value):
    return json.dumps(value, allow_nan=False, indent=2, default=str)

def packed_sha(value):
    return sha256(json.dumps(value, separators=(",", ":"), default=str).encode()).hexdigest()

def load():
    old = runpy.run_path(str(BARRIER))
    package = old["load_pins"]()
    pr = old["load_pr"](package, TARGET)
    ext, exterior = old["load_exterior"](package, pr)
    fixture = json.loads((EXPECTED / "guards.json").read_bytes())
    residual = json.loads((EXPECTED / "residual.json").read_bytes())
    assert json.loads(json_text(pr["check_preliminary"]())) == fixture["retargeted_guards"]
    assert pr["SPREAD"] == D_FULL
    assert pr["TRIAL"] == TARGET and pr["s"] == F(5427, 20000)
    assert F(residual["Delta_max"]) == D_LOW and residual["slices"] == 64
    return old, package, pr, ext, exterior, fixture, residual

def make_bottom(old, package, spread, adaptive_depth):
    """The R259 joint floor on a larger interval, with exact adaptive deficit slices."""
    path = package["COFACTOR"] / "verify.py"
    # Capture the exact source after the pinned trial and endpoint replacements.
    factory = old["load_bottom"].__globals__
    bind = factory["bind"]
    try:
        factory["bind"] = lambda _, source: source
        source = old["load_bottom"](package, TARGET, parts=64, spread=spread, endpoint=True)
    finally:
        factory["bind"] = bind
    source = old["patch"](source, {
        "assert 0 < b_l <= b_u < 1 and fu+qu < 1":
            "assert 0 <= b_l <= b_u < 1 and fu+qu < 1",
        "    floors = []\n    for i in range(PARTS):\n        left, right = end*F(i, PARTS), end*F(i+1, PARTS)":
            "    def slice_floor(left, right):",
        "        assert 0 < h3 and 0 < c3 and theta <= 1 and theta**2*h3 <= c3":
            "        assert 0 < h3 and 0 < c3\n"
            "        if theta > 1 or theta**2*h3 > c3:\n"
            "            return None",
        "        assert min(d_credit, z_credit, spread_credit) > 0":
            "        if min(d_credit, z_credit, spread_credit) <= 0:\n"
            "            return None",
        "        assert endpoint_credit > 0\n"
        "        floors.append(max(core-root**2/(4*d_credit),\n"
        "                          core+endpoint-(root+endpoint_root)**2/(4*endpoint_credit)))\n"
        "    return min(floors)":
            "        bound = core-root**2/(4*d_credit)\n"
            "        if endpoint_credit > 0:\n"
            "            bound = max(bound, core+endpoint-(root+endpoint_root)**2/(4*endpoint_credit))\n"
            "        return bound\n"
            "    pending = [(F(0), end, 0)]\n"
            "    minimum = F(1)\n"
            "    while pending:\n"
            "        left, right, depth = pending.pop()\n"
            "        floor = slice_floor(left, right)\n"
            "        if floor is not None and floor > MARGIN:\n"
            "            minimum = min(minimum, floor)\n"
            "            continue\n"
            "        if depth == ADAPTIVE_DEPTH or floor is None:\n"
            "            return F(0) if floor is None else floor\n"
            "        mid = (left + right)/2\n"
            "        assert left < mid < right\n"
            "        pending.extend(((mid, right, depth+1), (left, mid, depth+1)))\n"
            "    return minimum",
    })
    ns = bind(path, source)
    floor = ns["norm_floor"]
    floor.__globals__.update(RESIDUAL=(F(1,4), F(2,5), F(0), F(7,200), F(0), F(1)),
                             ADAPTIVE_DEPTH=adaptive_depth, MARGIN=MARGIN)
    return floor

def slack_coefficients(pr, cell):
    """R256 linear high-slack enclosure, retargeted on any central tile."""
    yl, yu, fl, fu, ql, qu = cell
    s, h, d = pr["s"], pr["h"], pr["d"]
    cert = pr["cert"]
    wl = h - yu - fu
    m = min(s, wl)
    t = F(1, 8) + s + h - yl + F(5, 4)*fu
    retained = pr["Nplus"] * max(1, wl/s)
    surplus = retained/t - 1
    if surplus <= 0:
        return None
    assert m > s*d and pr["N"] + 9*fu/4 + d < pr["Nplus"]
    rho_lo, rho_hi = cert.rho(yl), cert.rho(yu)
    r_hi = min(pr["r_cap"], (pr["B"] - pr["gamma"]*yl**2)/cert.c_pre)
    young = 99*9*s*fu/(32*(1-d))
    delta_debit = s/2 + young + (s*surplus + 15*m*retained/(16*t**2))*qu/2
    z_debit = m*retained*qu/(2*t**2)
    e4_credit = rho_lo*(s + (1 + (2-d)*s)*fl)/5
    return (pr["scalar_floor"](yl, yu, fl, fu) + rho_lo*m*surplus*ql/2,
            2*(1-r_hi+fl-d) - rho_hi*delta_debit,
            2*(s+fl) + e4_credit - rho_hi*z_debit,
            F(5,6) - rho_hi*s/(5*yl))

def slack_floor(pr, cell):
    bounds = slack_coefficients(pr, cell)
    if bounds is None:
        return F(0)
    base, delta, z, spread = bounds
    factor = min(delta, 2*z, 5*spread/4)
    if factor <= 0:
        return F(0)
    return base + factor*SLACK_CUT

def midpoint(cell):
    return tuple((a+b)/2 for a,b in zip(cell[::2], cell[1::2]))

def eligible_bottom(cell):
    return cell[3] + cell[5] < 1

def singleton(point):
    return tuple(v for x in point for v in (x,x))

def make_assessor(old, package, pr, exterior, depth):
    full = make_bottom(old, package, D_FULL, depth)
    low = make_bottom(old, package, D_LOW, depth)
    methods = (("three-plane", lambda cell: pr["exterior_floor"](*cell[:4])), *exterior[1:])
    def assess(cell, all_methods=False):
        evidence = {}
        for name, fn in methods:
            if name == "#3441 restricted":
                # Its restricted trace guard may fail on wide tiles. The same
                # theta guard is checked by the original function when it runs.
                yl,yu,fl,fu,_,_ = cell
                wl, wu = pr["h"]-yu-fu, pr["h"]-yl-fl
                x = 2-pr["A"]-yu-fu
                theta = pr["hi"](fu)*(pr["hi"](1/min(pr["s"],wl))
                        + pr["SIGMA"]*pr["hi"]((1-wl)/wl)/pr["s"]
                        * max(abs(pr["s"]-wl), abs(pr["s"]-wu)))
                if theta > 1 or theta**2 * pr["overlap"](x) > pr["overlap"](3-x):
                    continue
            value = fn(cell)
            evidence[name] = value
            if not all_methods and value > MARGIN:
                return name, value
        if eligible_bottom(cell):
            evidence["joint cofactor, full spread"] = full(cell)
            if not all_methods and evidence["joint cofactor, full spread"] > MARGIN:
                return "joint cofactor, full spread", evidence["joint cofactor, full spread"]
            evidence["high slack"] = slack_floor(pr, cell)
            if all_methods or evidence["high slack"] > MARGIN:
                evidence["joint cofactor, low spread"] = low(cell)
            if not all_methods and evidence["high slack"] > MARGIN and evidence["joint cofactor, low spread"] > MARGIN:
                return "joint cofactor and high slack", min(evidence["high slack"], evidence["joint cofactor, low spread"])
        if all_methods:
            return evidence
        return None, None
    return assess

def scan():
    old, package, pr, ext, exterior, fixture, residual = load()
    assess = make_assessor(old, package, pr, exterior, 7)
    failed, passed = [], Counter()
    for y, f, q in product((250, 290, 305, 320, 327, 329, 334, 338, 345, 356, 380, 400),
                           (0, 1, 4, 10, 24, 36, 60, 100, 200, 350),
                           (0, 10, 30, 36, 46, 49, 52, 60, 70, 72, 74, 80, 85, 90, 94, 99, 100)):
        point = F(y,1000), F(f,10000), F(q,100)
        if point[1]+point[2] > 1:
            continue
        cell = singleton(point)
        method, _ = assess(cell)
        if method:
            passed[method] += 1
        else:
            failed.append((y, f, q))
    return {"passed": dict(passed), "failed_scaled": failed}

def volume(cell):
    dy, df, dq = (b-a for a,b in zip(cell[::2], cell[1::2]))
    return dy*df*dq

def contains(cell, point):
    return all(a <= x <= b for a,b,x in zip(cell[::2], cell[1::2], point))

def children(pr, cell):
    yl, yu, fl, fu, ql, qu = cell
    widths = (yu-yl, pr["hi"](fu)-pr["lo"](fl), (qu-ql)/5)
    axis = 2*max(range(3), key=widths.__getitem__)
    a, b = cell[axis:axis+2]
    mid = ((pr["lo"](a)+pr["lo"](b))/2)**2 if axis == 2 else (a+b)/2
    assert a < mid < b
    return (cell[:axis+1]+(mid,)+cell[axis+2:],
            cell[:axis]+(mid,)+cell[axis+1:])

def traverse(pr, assess, root, start_depth=0, frontier_depth=23):
    pending = [(root, start_depth)]
    proved, gaps = [], []
    while pending:
        cell, depth = pending.pop()
        if cell[2] + cell[4] > 1:
            proved.append((cell, "bottom entry cap", None, depth))
            continue
        method, floor = assess(cell)
        if method:
            proved.append((cell, method, floor*SCALE//1, depth))
            continue
        if depth == frontier_depth:
            gaps.append((cell, depth))
            continue
        left, right = children(pr, cell)
        assert contains(cell, left[::2]) and contains(cell, right[1::2])
        assert volume(left)+volume(right) == volume(cell)
        pending.extend(((right, depth+1), (left, depth+1)))
    assert sum(volume(cell) for cell, *_ in (*proved, *gaps)) == volume(root)
    return proved, gaps

def summarize_root(root, proved, gaps):
    numeric = [(floor, cell, method) for cell, method, floor, _ in proved if floor is not None]
    return {
        "root": root,
        "closed_leaves": len(proved),
        "methods": dict(Counter(method for _,method,_,_ in proved)),
        "max_depth": max((row[-1] for row in (*proved, *gaps)), default=0),
        "minimum_floor_leaf": min(numeric, default=None),
        "leaf_sha256": packed_sha(proved),
        "gaps": gaps,
    }

def cover_root(pr, assess, root):
    return summarize_root(root, *traverse(pr, assess, root))

def cover(group):
    old, package, pr, ext, exterior, fixture, residual = load()
    assess = make_assessor(old, package, pr, exterior, 7)
    roots = []
    for index in product(range(3), range(3), range(4)):
        if group is not None and index[0] != group:
            continue
        cuts = ext["Y_CUTS"], ext["F_CUTS"], ext["Q_CUTS"]
        root = tuple(x for i,axis in zip(index,cuts) for x in axis[i:i+2])
        if index == ext["REMAINING_INDEX"]:
            assert tuple(map(F, residual["root_y_f_q"])) == root
            row = {"root": root, "reuse_R259_residual": residual, "gaps": []}
        else:
            row = cover_root(pr, assess, root)
        roots.append({"index": index, **row})
        print(f"{index} checks={row.get('closed_leaves', 'R259')} gaps={len(row['gaps'])}", file=sys.stderr, flush=True)
    return roots

if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["scan"]:
        result = scan()
    elif args[0] == "cover":
        assert len(args) in (1, 2)
        result = cover(int(args[1]) if len(args) == 2 else None)
    elif args == ["old-root"]:
        old, package, *_ = load()
        result = old["residual_cover"](package)
        assert json.loads(json_text(result)) == json.loads((EXPECTED / "residual.json").read_bytes())
    else:
        raise ValueError(args)
    print(json_text(result))
