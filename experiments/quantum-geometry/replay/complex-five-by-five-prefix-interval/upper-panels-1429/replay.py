"""Replay the exact Chapter 39 upper panels from six local canonical sources."""
import argparse
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CANONICAL = HERE.parent
MARK = Q(26137, 100000)
BOUNDS = {
    "west": (Q(145291, 400000), Q(36323, 100000), MARK),
    "frontier": (Q(36323, 100000), Q(72647, 200000), MARK),
}
REPLAY_PIN = "0e0bede57ed944292d6b974e596371f45cf9b2a147f469f43d9c59fc0c9075a8"
A = Q(71, 500)
MARGIN = Q(1, 1000000)
TOP_CAP = Q(53, 1000)


def digest(data):
    return sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False,
                      default=str).encode() + b"\n"


def replace_once(source, before, after):
    assert source.count(before) == 1, before
    return source.replace(before, after, 1)


def filed_replay():
    path = HERE / "regional.py"
    data = path.read_bytes()
    assert digest(data) == REPLAY_PIN
    scope = {"__file__": str(path), "__name__": "filed_r380"}
    exec(compile(data, str(path), "exec"), scope)
    return scope


@contextmanager
def track_canonical_reads(root):
    paths = Counter()
    root = root.resolve()
    def audit(event, args):
        if event == "open" and isinstance(args[0], str):
            path = Path(args[0])
            if path.is_absolute() and path.is_relative_to(root):
                paths[str(path.relative_to(root))] += 1
    active = True
    def hook(event, args):
        if active:
            audit(event, args)
    sys.addaudithook(hook)
    try:
        yield paths
    finally:
        active = False


def reduced_solver(filed, root, margin, top_cap):
    secant = "verify_reference_secant.py"
    for name, pin in filed["PIN"].items():
        if name != secant:
            assert digest((root / name).read_bytes()) == pin, name
    path = root / "full-spread-1430/trace_exchange.py"
    trace = path.read_text()
    assert trace.count("Q(143, 10)") == 2 and trace.count('Q(".055")') == 2
    trace = trace.replace("Q(143, 10)", "Q(1429, 100)").replace('Q(".055")', f'Q("{top_cap}")')
    trace = replace_once(trace, "Q(7, 50)", "Q(71, 500)")
    assert trace.count("Q(1, 100000)") == 2
    margin_text = f"Q({margin.numerator}, {margin.denominator})"
    trace = trace.replace("Q(1, 100000)", margin_text)
    trace = replace_once(trace, f'    "{secant}": "{filed["PIN"][secant]}",\n', "")
    patch = '        ("TRIAL = Q(1431, 100)", "TRIAL = Q(1429, 100)"),'
    trace = replace_once(trace, patch, patch + f'''
        ("MARGIN = Q(1, 100000)", "MARGIN = {margin_text}"),
        ('secants = load(SECANTS)\\nguards = secants["tools"]\\nassert secants["source"] == phase_source',
         'guards = {{"__name__": "phase_guards"}}\\nexec(compile(phase_source, str(input_path(GUARDS)), "exec"), guards)'),
        ('secants["quadratic_extreme"]', 'guards["extreme"]'),''')
    scope = {"__name__": "r382_reduced", "__file__": str(path)}
    exec(compile(trace, "<reduced trace exchange>", "exec"), scope)
    report, reg, west = scope["load_solver"](root)
    assert (reg["TRIAL"], reg["A"], reg["MARGIN"]) == (Q(1429, 100), A, margin)
    return scope, report, reg, west


def integer_root(x, high):
    assert x >= 0
    scale = 10**12
    n = isqrt((x.numerator * scale**2) // x.denominator)
    assert Q(n, scale)**2 <= x < Q(n+1, scale)**2
    return Q(n+int(high and Q(n, scale)**2 != x), scale)


def split_box(box, axis):
    lo, hi = box[axis:axis+2]
    assert lo < hi
    mid = (lo+hi)/2
    return box[:axis] + (lo, mid) + box[axis+2:], box[:axis] + (mid, hi) + box[axis+2:]


def inherited_leaves(original):
    leaves = []
    def walk(branch, box, node):
        label, *data = node
        if label in ("z", "f"):
            for child, half in zip(data, split_box(box, 0 if label == "z" else 2), strict=True):
                walk(branch, half, child)
            return
        if label == "unresolved":
            assert not data
        elif label == "empty":
            assert data == [None, None, None]
        else:
            sign, gap, rho = data
            assert Q(sign) > 0
            assert Q(gap) > 0 if label.startswith("pair") else gap is None
            assert Q(rho) > 0 if label.startswith(("pair", "four")) else rho is None
        leaves.append(dict(branch=branch, box=list(map(str, box)), label=label, data=data))
    for branch, *b, tree in original["trees"]:
        walk(branch, tuple(map(Q, b)), tree)
    return leaves


def cover_exact(inherited, rows):
    leaf_map = {(row["branch"], tuple(map(Q, row["closed_zf"]))): row for row in rows}
    assert len(leaf_map) == len(rows)
    maximum = 0
    def visit(branch, box, depth):
        nonlocal maximum
        maximum = max(maximum, depth)
        assert depth <= 24
        if leaf_map.pop((branch, box), None) is not None:
            return
        zl, zh, fl, fh = box
        axis = 0 if 2*(zh-zl) >= fh-fl and zl < zh else 2
        for half in split_box(box, axis):
            visit(branch, half, depth+1)
    for row in inherited:
        if row["label"] == "unresolved":
            visit(row["branch"], tuple(map(Q, row["box"])), 0)
    assert not leaf_map
    return maximum


def quadratic_min(a, b, c, lo, hi):
    x = min(hi, max(lo, -b/(2*a)))
    return a*x*x+b*x+c


def roots_and_guards(bounds, roots):
    lo, hi, u = bounds
    budget = lambda y: Q(25,24)*((4*A)**2-y*y)
    slope_b = Q(25,24)
    B = budget(lo)
    # The kernel uses floor(B/6) + one unit even at an exact square.
    k = 1/(9*(3+2*(integer_root(B/6, False)+Q(1,10**12))))
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u
    r0 = lambda y: 1-A-u-y
    r = r0(hi)
    equal = (max(Q(0),u-r0(lo)), u-r)
    f_cut = next(f for i in range(100, 201) for f in (Q(i, 1000),)
                 if 2*P*f+J*f*f > B+MARGIN)
    high_rate, low_rate = P+G, P+G*(1+(1-A-hi)/(2*u))
    # Check the univariate affine-minus-budget polynomials by their vertex.
    high_min = quadratic_min(slope_b, -high_rate-G/2,
                             high_rate*r0(0)+G*(1-A)/2-budget(0), lo, hi)
    low_min = quadratic_min(slope_b, -low_rate, low_rate*r0(0)-budget(0), lo, hi)
    cap_guard = quadratic_min(slope_b, -P+2*TOP_CAP,
                              P*r0(0)+2*TOP_CAP*(1-r0(0)-TOP_CAP)-budget(0), lo, hi)
    expected = {"R >= u": (equal[0], min(B/P-r, (MARGIN-high_min)/high_rate), Q(0), f_cut),
                "R <= u": (Q(0), min(equal[1], B/P-r, (MARGIN-low_min)/low_rate), Q(0), f_cut)}
    assert {key: tuple(map(Q, box)) for key, box in roots.items()} == expected
    assert equal[0] <= equal[1] == expected["R <= u"][1] <= expected["R >= u"][1]
    counts = 1-A-A/u, 1+A-A/u
    cutoff = 2*P*f_cut+J*f_cut*f_cut-B
    assert min(counts) > 0 and cap_guard > MARGIN and cutoff > MARGIN
    return dict(count_reserves=counts, top_deficit_reserve=cap_guard, above_f_cutoff_reserve=cutoff,
                equality_z=equal, f_cut=f_cut, budget=B, k=k)


def mark_affine(box, v):
    zl, zh, fl, fh = box
    rl = v["r"]+zl
    u, k = v["u"], v["k"]
    packing = min(f*(rl-f) for f in (fl, fh))
    delta = max(Q(0), 2*fl-v["r0"](v["lo"])-zh)
    slope = v["pack_slope"]
    left = fl*(slope*v["r"]-v["penalty"]-v["curvature"]*fl)
    left += min(Q(0), slope*rl-v["penalty"]-v["curvature"]*(fl+fh))*(fh-fl)
    left += v["delta_credit"]*delta-v["slack"]
    rate = v["rate"]+slope*fl
    if v["rate"] == v["large"]:
        rh = min(v["Rmax"], v["r0"](v["lo"])+zh)
        if rl > rh:
            return None
        h = 1+(v["s"](v["hi"])-fh)/(2*max(u,rh))
        leverage = v["J"]+v["leverage"]
        at_zl = v["P"]*rl+leverage*packing+v["G"]*h*(rl-fh)
        at_zl += v["delta_credit"]*delta-v["cross_penalty"]*fh-v["B"]-MARGIN
        if at_zl > left+rate*zl:
            rate = v["P"]+leverage*fl+v["G"]*h
            left = at_zl-rate*zl
    slack = max(Q(0), v["B"]-2*u*rl-2*packing)
    mean = max(k, 1/(9*(3+2*integer_root(slack/48, True))))
    atom = max(k, 1/(9*(3+2*integer_root(slack/3, True))))
    assert 0 <= fl <= fh < min(Q(1,3), rl)
    assert 2+u+v["Rmax"]+8*v["coarse"] < 8
    h = 1+(v["s"](v["hi"])-fh)/2
    assert h > 0 and v["side_debit"]+(atom-k)*u/v["lo"] < Q(5,6)
    credit = (mean-k)*(u*rl+(1+2*u)*packing)+5*(atom-k)*u*(rl-fh)*h
    return left+credit, rate


def verify_added(rows, branches, reg):
    counts = Counter()
    alpha, cubic, omega = Q(5,2), Q(125,16), Q(2125,64)
    for row in rows:
        kind = row["comparison"]
        box = tuple(map(Q, row["closed_zf"]))
        zl, zh, fl, fh = box
        v = branches[row["branch"]]
        affine = mark_affine(box, v)
        counts[kind] += 1
        if kind == "empty":
            assert affine is None
            continue
        left, rate = affine
        marked = left+rate*zl
        if kind == "marked":
            assert marked == Q(row["reserve_above_margin"]) > 0
            continue
        assert kind == "exchange" and rate > 0 and marked <= 0
        end = min(zh,-left/rate)
        assert 0 <= zl <= end <= zh and end <= v["lo"]
        assert end == Q(row["active_z_upper"])
        trace = 3-A+(v["lo"]-end)/4-integer_root(Q(15,16)*end*(2*v["hi"]-end), True)
        assert trace == Q(row["trace_lower"])
        cut, bottom = Q(row["forbidden_band_lower"]), Q(row["bottom_sum_upper"])
        assert 0 < cut < Q(1,4) and trace > 2+3*cut
        if min((2+v["k"])*x*(trace-2-x) for x in (cut,Q(1,2))) <= v["B"]:
            first_order = v["first_order"]
            assert first_order(trace, cut, Q(1,2), v["k"], v["B"], 1-A-v["hi"],
                               v["lo"], lambda x: integer_root(x, True))
            counts["selected_first_order"] += 1
        if row["bottom_sum_tightened"]:
            assert bottom < 2*cut
            assert min(2*x*(trace-2-x) for x in (bottom,2*cut)) > v["B"]
        else:
            assert bottom == 2*cut
        rho, D, g, small = (Q(row[k]) for k in ("rho", "D", "trace_slope", "small_deficit_cut"))
        erased = min(v["u"],v["r"]+zl-fh)
        grid = 100000 if Q(".2385") <= erased <= Q(".2415") else 10000
        assert 0 < rho == Q((erased*grid)//1,grid) <= erased
        assert D == max(reg["deficit"](rho),min(Q(19999,100000),(rho+fl)/(2*(1-fl)+rho)))
        assert 0 < small < D < Q(1,5) and omega*bottom <= g <= omega*(1-D)
        assert g <= omega*(1-small)
        eta = 2/(1-small)+(1/(1-small)**2+Q(3,2)/(1-small))*integer_root(bottom,True)
        mu = 1+3*alpha/cubic
        loss = alpha*(2*rho*eta+mu*rho*rho)
        assert rho > eta*small and mu*small < 1 and g > loss
        completion = min(alpha*rho*rho+(g-loss)*min(small,fl/(2-fl)),g*small)
        assert completion == Q(row["completion_each_over_k"])
        witness = Q(0)
        if fl:
            overlap = integer_root(Q(5,8)*end*(2*v["hi"]-end),True)
            pure_cap = (MARGIN-marked)/(v["k"]*omega)
            for offset in (Q(1,200),Q(1,100),Q(1,50),Q(3,100)):
                cap = D+offset
                b = min(bottom,pure_cap/(1-cap))
                error = integer_root(cap**3/(1-cap),True)
                residual = max(Q(0),(1-b)*integer_root(fl,False)-integer_root(b,True)*(overlap+error))
                witness = max(witness,min((1-cap)*cubic*residual**2,(g-omega*bottom)*offset))
        assert witness == Q(row["witness_cubic_each_over_k"])
        reserve = min(left+rate*z+v["k"]*(g*(-4*A+v["lo"]-z+2*D)+2*(completion+witness))
                      for z in (zl,end))
        assert reserve == Q(row["reserve_above_margin"]) > 0
    return counts


def compute(filed, bounds, root, sharpened=True):
    mode = "reduced"
    with track_canonical_reads(root) as files:
        scope, report, reg, west = reduced_solver(filed, root, MARGIN, TOP_CAP)
        filed["with_marked_credit"](scope, reg)
        filed["with_harmonic_floors"](reg, sharpened=sharpened)
        signed_checks = [0]
        regional = reg["band"].__globals__
        canonical_extreme = regional["extreme"]
        assert canonical_extreme is regional["guards"]["extreme"]
        def checked_extreme(a, b, c, lo, hi):
            answer = quadratic_min(a, b, c, lo, hi)
            assert answer == canonical_extreme(a, b, c, lo, hi)
            signed_checks[0] += 1
            return answer
        regional["extreme"] = checked_extreme
        first_order = scope.get("first_order_gap")
        fallback = Counter()
        if first_order:
            def counted(*args):
                result = first_order(*args)
                fallback["calls"] += 1
                fallback["passes"] += bool(result)
                return result
            scope["first_order_gap"] = counted
        capture = {}
        def record_report(solver, checker, args, depth):
            original_capture = solver["capture_branch"]
            def record(name, values):
                capture[name] = dict(values, first_order=first_order)
                original_capture(name, values)
            solver["capture_branch"] = record
            panel, floors = report(solver, checker, args, depth)
            capture["original"] = panel
            return panel, floors
        try:
            panel, floors, rows = scope["replay_panel"](*bounds, 8, 24, record_report, reg, west,
                                                      allow_first_order=True)
        except AssertionError as error:
            if len(error.args) != 1 or not isinstance(error.args[0],tuple) or len(error.args[0]) != 3:
                raise
            branch, box, reserve = error.args[0]
            assert branch in ("R >= u","R <= u") and len(box) == 4
            how, repeated, data = scope["exchange"](box, capture[branch], reg,
                                                    allow_first_order=True)
            assert (how,repeated) == ("open", reserve)
            return dict(closed=False, mode=mode, bounds=bounds, box=box, branch=branch, reserve=reserve,
                        data=data, fallback=fallback, files=files)
        inherited = inherited_leaves(capture.pop("original"))
        guards = roots_and_guards(bounds, panel["root_boxes"])
        added_depth = cover_exact(inherited, rows)
        independent = verify_added(rows, capture, reg)
        phase_rho, old_D, new_D = Q(".24038"), Q(".12717"), Q(".12718")
        matched = []
        if sharpened:
            old_phase = reg["band"].__globals__["guards"]["phase_with_ratio"](phase_rho, old_D, 14)
            assert old_phase is not None and old_phase[0] < 0
            original_deficit = reg["deficit"]
            for row in rows:
                if row.get("rho") != str(phase_rho) or row["D"] != str(new_D):
                    continue
                branch = row["branch"]
                box = tuple(map(Q, row["closed_zf"]))
                reg["deficit"] = lambda rho: old_D if rho == phase_rho else original_deficit(rho)
                try:
                    old_kind, old_reserve, old_data = scope["exchange"](
                        box, capture[branch], reg, allow_first_order=True)
                finally:
                    reg["deficit"] = original_deficit
                assert old_data[:2] == (phase_rho, old_D)
                matched.append(dict(branch=branch, box=box, old_kind=old_kind,
                                    old_reserve=old_reserve, new_reserve=row["reserve_above_margin"],
                                    rho=phase_rho, old_D=old_D, new_D=new_D,
                                    old_ceiling_e12=-reg["floor_scaled"](-old_phase[0]),
                                    old_tiles=old_phase[1]))
        phases = [(rho, reg["deficit"](rho), *reg["phase"](rho)) for rho in sorted(floors)]
        assert all(0 < D < Q(1,5) and (2*n+1)*rho > 1 and ceiling < 0 and tiles > 0
                   for rho,D,n,ceiling,tiles in phases)
        assert scope["canonical"](rows) and digest(scope["canonical"](rows)) == panel["added_ledger_sha256"]
        f_zero = {key: dict(Counter(row["comparison"] for row in rows if row["branch"] == key
                                   and Q(row["closed_zf"][2]) == 0)) for key in panel["root_boxes"]}
        f_zero_inherited = {key: dict(Counter(row["label"] for row in inherited if row["branch"] == key
                                             and row["label"] != "unresolved" and Q(row["box"][2]) == 0))
                            for key in panel["root_boxes"]}
        assert all(f_zero.values())
        return dict(closed=True, mode=mode, bounds=bounds, panel=panel, guards=guards, inherited=inherited,
                    rows=rows, phases=phases, f_zero=f_zero, f_zero_inherited=f_zero_inherited,
                    fallback=fallback, files=files, independent=independent, max_added_depth=added_depth,
                    matched_floors=matched, independent_signed_pair_checks=signed_checks[0])


def replay(mode):
    filed = filed_replay()
    if mode in ("east", "old-phase", "constants"):

        def load(root, margin, top_cap):
            return reduced_solver(filed, root, margin, top_cap)

        filed["load"] = load
        with track_canonical_reads(CANONICAL) as files:
            result = filed["replay"](CANONICAL, mode)
    else:
        panel = "west" if mode == "west-old-floor" else mode
        result = compute(filed, BOUNDS[panel], CANONICAL, sharpened=mode != "west-old-floor")
        files = result["files"]
    assert set(files) == {name for name in filed["PIN"] if name != "verify_reference_secant.py"}
    assert result["closed"] == (mode in ("west", "frontier", "east"))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=(*BOUNDS, "east", "west-old-floor", "old-phase", "constants"))
    args = parser.parse_args()
    sys.stdout.buffer.write(canonical(replay(args.panel)))
