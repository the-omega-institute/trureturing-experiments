"""Replay the Chapter 39 upper panels with exact standard-library arithmetic."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from inspect import getsource
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CANONICAL = HERE.parent
LOW, HIGH = "R <= u", "R >= u"
BRANCHES = LOW, HIGH
TRIAL, A, DEBIT = Q(1429, 100), Q(71, 500), Q(1, 10**6)
SCALE = 40_000_000
EDGES = (14444983, 14420983, 14416983, 14408983, 14406183, 14406043, 14401243,
         14391243, 14361243, 14341243, 14340243)
ROUNDS = (*range(404, 411), 413, 415, 417)
MARKS = {n: Q(26137, 100000) for n in range(404, 409)} | {
    409: Q(1309, 5000), 410: Q(1311, 5000), 413: Q(5249, 20000), 415: Q(2627, 10000),
    417: Q(2627, 10000),
}
MARKS[411] = MARKS[409]
CAPS = {410: Q(27, 500), 413: Q(109, 2000), 415: Q(267, 5000), 417: Q(267, 5000)}
EXACT_MARK = {
    404: (Q(".14035"), Q(12), "square", 26),
    405: (Q(".1404"), Q(12), "weighted", 26),
    406: (Q(".14055"), Q(12), "variable", 26),
    407: (Q("0.14056325"), Q(49, 4), "variable", 32),
    408: (Q(".14056412"), Q(611419, 50000), "multiscale", 44),
    409: (Q(".140814329"), Q("12.20309"), "multiscale", 44),
    410: (Q(28209427, 200000000), Q(608983, 50000), "multiscale", 44),
    411: (Q(70407167, 500000000), Q("12.20309"), "reciprocal", 36),
    413: (Q(70596339, 500000000), Q(152063, 12500), "reciprocal", 36),
    415: (Q(141338241, 1000000000), Q(243009, 20000), "reciprocal", 36),
}
EXACT_MARK[417] = EXACT_MARK[415]
EXCHANGE_FIELDS = (
    "rho", "D", "trace_slope", "small_deficit_cut", "completion_each_over_k",
    "witness_cubic_each_over_k", "forbidden_band_lower", "bottom_sum_upper",
    "trace_lower", "active_z_upper", "bottom_sum_tightened",
)
PIN = "ba849ecfa2418c00bbd9ebd553ef2e654ad49da16b3cf682bdcfac89f38afe00"


def digest(data):
    return sha256(data).hexdigest()


def load_json(path, pin=None):
    data = path.read_bytes()
    if pin is not None:
        assert digest(data) == pin, path.name
    return json.loads(data)


@cache
def phase_namespace(kind):
    return run_path(str(HERE / "phase" / (kind + ".py")))


def phase_kernel(kind):
    return phase_namespace(kind)["certify" if kind in ("square", "signed", "reciprocal")
                                 else "certificate"]


def exact_phase(rho, deficit, ratio, method, limit):
    prove = phase_kernel(method)
    if method == "weighted":
        return prove(rho, deficit, (ratio,), depth_limit=limit, half_width=Q(5, 2))
    return prove(rho, deficit, (ratio,), depth_limit=limit)


def directed_phase(proof):
    ceiling = proof["ceiling"]
    ticks = proof["ceiling_e12"]
    assert ceiling <= Q(ticks, 10**12) < 0 and proof["tiles"] > 0
    assert min(proof["minimum_denominator"], proof["minimum_norm_guard"]) > 0
    return ticks, proof["tiles"]


def ceiling_stamp(proof):
    ceiling, tiles = proof
    return -((-ceiling*10**12)//1), tiles


def phase_menu(panel, number, canonical_phase, encode):
    u = MARKS[number]
    exact_d, exact_n, kind, depth = EXACT_MARK[number]

    if number == 410:
        certified = {}
        for r, d, n, archived in panel["phase_rows"]:
            rho, deficit, ratio = Q(r), Q(d), Q(n)
            assert 0 < rho <= u and 0 < deficit < Q(1, 5)
            assert (rho, deficit) not in certified
            if rho == u:
                assert (deficit, ratio) == (exact_d, exact_n)
            proof = exact_phase(rho, deficit, ratio, kind, depth)
            assert json.loads(encode(proof)) == archived
            certified[rho, deficit] = directed_phase(proof)
        menu = {Q(q): tuple(map(Q, entry)) for q, entry in panel["phase_menu"].items()}
        assert len(menu) == len(panel["phase_menu"])
        assert set(menu.values()) == set(certified)
        assert menu[u] == (u, exact_d)
        assert all(0 < r <= q <= u for q, (r, _) in menu.items())
        return menu, certified

    rows = panel["phases"] if "phases" in panel else panel["phase_rows"] + panel["inherited_phase_rows"]
    certified = {}
    menu = {}
    for r, d, ratio_name, ticks, tiles in rows:
        rho, deficit = Q(r), Q(d)
        assert 0 < rho <= u and 0 < deficit < Q(1, 5) and ticks < 0 < tiles
        key = (rho, deficit)
        if key in certified:
            assert certified[key] == (ticks, tiles)
            continue
        if rho == u:
            assert deficit == exact_d and isinstance(ratio_name, str) and ratio_name.startswith(f"R{number} ")
            proof = exact_phase(rho, deficit, exact_n, kind, depth)
            if number == 411:
                assert json.loads(encode(proof)) == panel["exact_phase"]
            expected = directed_phase(proof)
        elif ratio_name == "R396 coupled harmonics":
            expected = directed_phase(exact_phase(rho, deficit, Q(14), "square", 22))
        elif (rho, deficit) == (Q(".2613"), Q(".1402")):
            expected = directed_phase(exact_phase(rho, deficit, Q(12), "square", 26))
        else:
            ratio = Q(ratio_name)
            assert (2*ratio+1)*rho > 1
            proof = canonical_phase(rho, deficit, ratio)
            if proof is None or ceiling_stamp(proof) != (ticks, tiles):
                signed = phase_kernel("signed")(rho, deficit, ratio)
                if signed is not None:
                    assert signed["ceiling"] < 0
                    assert min(signed["minimum_signed_denominator"], signed["minimum_norm_guard"]) > 0
                    proof = signed["ceiling"], signed["tiles"]
            assert proof is not None and proof[0] <= Q(ticks, 10**12) < 0
            expected = ceiling_stamp(proof)
        assert expected == (ticks, tiles), (number, r, d, ratio_name, expected, (ticks, tiles))
        certified[key] = expected
        menu.setdefault(rho, key)
    assert menu[u] == (u, exact_d)
    return menu, certified


def load_panel(number, provenance):
    pin = provenance["panels"][str(number)]["bundled_panel_sha256"]
    return load_json(HERE / "panels" / f"r{number}.json", pin)


def adaptive_phase_menu(panel, number, provenance, encode):
    u = MARKS[number]
    exact_d, exact_n, kernel, depth = EXACT_MARK[number]
    mark = u, exact_d, exact_n
    prior = {tuple(map(Q, (r, d, n))): proof
             for r, d, n, proof in load_panel(410, provenance)["phase_rows"]}
    inherited_pins = {}
    for earlier in (413, 415):
        if earlier < number:
            pins = {tuple(map(Q, (r, d, n))): pin
                    for r, d, n, pin in load_panel(earlier, provenance)["phase_proofs"]}
            assert not (prior.keys() | inherited_pins.keys()) & pins.keys()
            inherited_pins.update(pins)
    fresh = {tuple(map(Q, (r, d, n))): pin for r, d, n, pin in panel["phase_proofs"]}
    if number == 417:
        anchors = sorted(prior.keys() | inherited_pins.keys() | fresh.keys())
        choices = panel["floor_assignments"]
        assert all(0 <= index < len(anchors) for _, index in choices)
        assignments = {Q(tick, 10000): anchors[index] for tick, index in choices}
    else:
        choices = panel["phase_menu"]
        assignments = {Q(q): tuple(map(Q, entry)) for q, entry in choices.items()}
    assert len(fresh) == len(panel["phase_proofs"])
    assert len(assignments) == len(choices) and assignments[u] == mark
    assert all(0 < r <= q <= u and 0 < d < Q(1, 5) for q, (r, d, _) in assignments.items())
    anchors = set(assignments.values())
    assert {key for key in anchors if key[0] == u} == {mark}
    inherited = prior.keys() | inherited_pins.keys()
    reciprocal_pins = inherited_pins | fresh
    assert fresh.keys() == anchors - inherited
    assert (mark in inherited) == (number == 417)
    # Recompute the exact-mark proof and its uncoupled comparison on the same tiles.
    mark_proof, open_tiles = phase_namespace(kernel)["reciprocal_control"](*mark)
    certified = {}
    for key in sorted(anchors):
        r, d, n = key
        if key in prior:
            proof = exact_phase(r, d, n, *EXACT_MARK[410][2:])
            assert json.loads(encode(proof)) == prior[key]
        else:
            proof = mark_proof if key == mark else exact_phase(r, d, n, kernel, depth)
            assert digest(encode(proof)) == reciprocal_pins[key]
        assert (r, d) not in certified
        certified[r, d] = directed_phase(proof)
    control = dict(D=exact_d, ratio=exact_n, proof=mark_proof,
                   uncoupled_open_tiles=len(open_tiles), example=open_tiles[-1])
    report = dict(inherited_anchors=len(anchors & inherited), fresh_certificates=len(fresh),
                  proof_queries=len(assignments), exact_mark_phase=control)
    if number in (415, 417):
        report["fresh_phase_tiles"] = sum(certified[r, d][1] for r, d, _ in fresh)
    return {q: (r, d) for q, (r, d, _) in assignments.items()}, certified, report


def inherited_cover(api, filed, bounds, cap, phase_functions, native_grid=False):
    scope, report, reg, west = api["reduced_solver"](filed, CANONICAL, DEBIT, cap)
    filed["with_marked_credit"](scope, reg)
    guards = reg["band"].__globals__["guards"]
    if not phase_functions:
        phase_functions.append(cache(guards["phase_with_ratio"]))
    guards["phase_with_ratio"] = phase_functions[0]
    filed["with_harmonic_floors"](reg, sharpened=True)
    regional = reg["band"].__globals__
    if native_grid:
        harmonic_grid = reg["grid_floor"]

        def grid_floor(value, size=None):
            return harmonic_grid(value, regional["GRID"] if size is None else size)

        reg["grid_floor"] = regional["grid_floor"] = grid_floor
    contexts = {}
    def capture(branch, args):
        assert branch not in contexts
        contexts[branch] = dict(args, first_order=scope["first_order_gap"])
    reg["capture_branch"] = capture
    original, phase_requests = report(reg, west, bounds, 8)
    used = [(rho, regional["deficit"](rho), *regional["phase"](rho))
            for rho in sorted(phase_requests)]
    return scope, reg, contexts, original, used


def check_cover(boxes, root, seam, partition_seam=True):
    z_lo, z_hi, f_lo, f_hi = root
    assert all(z_lo <= a < b <= z_hi and f_lo <= c < d <= f_hi for a, b, c, d in boxes)
    assert len(set(boxes)) == len(boxes) and f_lo == 0 < f_hi
    slab_edges = {z_lo, z_hi} | {z for a, b, _, _ in boxes for z in (a, b)}
    boundaries = slab_edges | set(seam)
    edges = sorted(boundaries if partition_seam else slab_edges)
    assert all(z_lo <= z <= z_hi for z in boundaries)
    for a, b in zip(edges, edges[1:]):
        intervals = sorted((c, d) for lo, hi, c, d in boxes if lo <= a < b <= hi)
        end = f_lo
        for c, d in intervals:
            assert c == end
            end = d
        assert end == f_hi
    for z in sorted(boundaries):
        check_section(boxes, z, f_hi)
    zero = sorted((a, b) for a, b, c, _ in boxes if c == 0)
    end = z_lo
    for a, b in zero:
        assert a == end
        end = b
    assert end == z_hi
    return dict(closed_z_slabs=len(edges)-1, boundary_z_checks=len(edges),
                f_zero_intervals=len(zero), seam_sections=sum(seam[0] <= z <= seam[1] for z in boundaries))


def check_section(boxes, z, f_hi):
    intervals = sorted({(c, d) for a, b, c, d in boxes if a <= z <= b})
    end = Q(0)
    for c, d in intervals:
        assert c <= end
        end = max(end, d)
    assert end == f_hi
    return len(intervals)


def expand_rows(panel, inherited, contexts, exchange, reg, menu, encode):
    parents = [(leaf["branch"], tuple(map(Q, leaf["box"]))) for leaf in inherited
               if leaf["label"] == "unresolved"]
    steps = panel["subdivision_grid"]
    assert steps > 0 and steps & (steps-1) == 0
    rows = []
    for index, a, b, c, d in panel["cells"]:
        assert 0 <= index < len(parents) and 0 <= a < b <= steps and 0 <= c < d <= steps
        branch, (zl, zh, fl, fh) = parents[index]
        box = (zl+Q(a, steps)*(zh-zl), zl+Q(b, steps)*(zh-zl),
               fl+Q(c, steps)*(fh-fl), fl+Q(d, steps)*(fh-fl))
        kind, reserve, fields = exchange(box, contexts[branch], reg, allow_first_order=True)
        assert kind in ("exchange", "marked") and reserve > 0
        row = dict(branch=branch, closed_zf=box, comparison=kind, reserve_above_margin=reserve)
        if kind == "exchange":
            row.update(zip(EXCHANGE_FIELDS, fields, strict=True))
            row["phase_anchor"] = menu[fields[0]][0]
        rows.append(row)
    return json.loads(encode(rows))


def verify_panel(number, api, filed, provenance, phase_functions):
    record = provenance["panels"][str(number)]
    panel = load_panel(number, provenance)
    encode = api["canonical"]
    u = MARKS[number]
    if number == 411:
        bounds = Q(14400943, SCALE), Q(14401243, SCALE), u
    else:
        west_index = ROUNDS.index(number) + 1
        bounds = Q(EDGES[west_index], SCALE), Q(EDGES[west_index-1], SCALE), u
    lo, hi, _ = bounds
    if number != 417:
        assert tuple(map(Q, panel["bounds"])) == bounds
    cap = CAPS.get(number, Q(53, 1000))
    assert Q(record["cap"]) == cap
    scope, reg, contexts, original, used = inherited_cover(
        api, filed, bounds, cap, phase_functions, native_grid=number == 417)
    assert set(contexts) == set(BRANCHES)
    assert all(v["top_cap"] == cap and (v["lo"], v["hi"], v["u"]) == bounds for v in contexts.values())
    inherited = api["inherited_leaves"](original)
    if number != 417:
        assert json.loads(encode(inherited)) == panel["inherited"], (number, "inherited leaves")
        for name, value in panel["inherited_minima"].items():
            assert Q(original[name]) == Q(value) > 0
        if "inherited_phase_rows" in panel:
            assert json.loads(encode(used)) == panel["inherited_phase_rows"]

    roots = {branch: box for branch, *box, _ in original["trees"]}
    guard_fn = api["roots_and_guards"]
    guard_scope = guard_fn.__globals__
    guard_scope["TOP_CAP"] = cap
    guards = guard_fn(bounds, roots)
    if number != 417:
        assert roots == panel["root_boxes"]
        assert json.loads(encode(guards)) == panel["guards"]
    seam = lo+2*u+A-1, hi+2*u+A-1
    assert guards["equality_z"] == seam
    cutoff = guards["f_cut"]
    p, j = (2+guards["k"])*u, 2+guards["k"]*(1+2*u)
    assert min(p, j, *guards["count_reserves"]) > 0
    assert 2*p*cutoff+j*cutoff**2 > guards["budget"]+DEBIT
    assert guards["top_deficit_reserve"] > DEBIT
    old_cap_guard = None
    if number in (410, 413):
        old_cap, r = Q(53, 1000), 1-A-lo-u
        old_cap_guard = p*r+2*old_cap*(1-r-old_cap)-guards["budget"]
        assert old_cap_guard < 0

    canonical_phase = reg["band"].__globals__["guards"]["phase_with_ratio"]
    if number in (413, 415, 417):
        menu, certified, phase_report = adaptive_phase_menu(panel, number, provenance, encode)
    else:
        menu, certified = phase_menu(panel, number, canonical_phase, encode)
    for rho, d, ratio, ticks, tiles in used:
        assert 0 < rho <= u and 0 < d < Q(1, 5) and (2*ratio+1)*rho > 1 and ticks < 0 < tiles
        ceiling, count = canonical_phase(rho, d, ratio)
        assert ceiling <= Q(ticks, 10**12) < 0 and count == tiles

    grid = reg["grid_floor"]
    reg.update(grid_floor=lambda erased: u if erased == u else grid(erased),
               deficit=lambda rho: menu[rho][1])
    checker = api["verify_added"]
    source = api["replace_once"](getsource(checker), "assert 0 < rho == Q((erased*grid)//1,grid) <= erased",
        'assert 0 < rho == (v["u"] if erased == v["u"] else Q((erased*grid)//1,grid)) <= erased')
    if number == 417:
        # R417 uses the native grid for the added comparisons as well.
        source = api["replace_once"](
            source, '        grid = 100000 if Q(".2385") <= erased <= Q(".2415") else 10000',
            '        grid = 10000')
    checker_scope = dict(checker.__globals__)
    exec(compile(source, "<exact-mark reserve audit>", "exec"), checker_scope)
    rows = (expand_rows(panel, inherited, contexts, scope["exchange"], reg, menu, encode)
            if number == 417 else panel["rows"])
    independent = checker_scope["verify_added"](rows, contexts, reg)
    if number == 417:
        minima = {name: Q(original[name]) for name in ("min_exact_affine_reserve", "min_exact_squared_gap")}
        assert min(minima.values()) > 0
        native = dict(bounds=bounds, cap=cap, panel=dict(root_boxes=roots), rows=rows,
                      inherited=inherited, guards=guards, inherited_phase_rows=used,
                      inherited_minima=minima, independent=independent)
        assert digest(encode(native)) == record["original_panel_sha256"]
    else:
        assert dict(independent) == panel["independent"]

    boxes = {branch: [] for branch in BRANCHES}
    parents = {branch: [] for branch in BRANCHES}
    counts = {branch: Counter() for branch in BRANCHES}
    mark_uses, zero_exchanges = Counter(), Counter()
    phase_queries = set()
    old_floor_reserves, erasure_surpluses = [], []
    for leaf in inherited:
        branch = leaf["branch"]
        box = tuple(map(Q, leaf["box"]))
        if leaf["label"] == "unresolved":
            parents[branch].append(box)
        else:
            assert leaf["label"] != "empty"
            boxes[branch].append(box)
            counts[branch]["inherited"] += 1
    for row in rows:
        branch, kind = row["branch"], row["comparison"]
        box = tuple(map(Q, row["closed_zf"]))
        a, b, c, d = box
        assert sum(i <= a < b <= j and k <= c < d <= l for i, j, k, l in parents[branch]) == 1
        boxes[branch].append(box)
        counts[branch][kind] += 1
        assert kind in ("exchange", "marked")
        outcome, reserve, fields = scope["exchange"](box, contexts[branch], reg, allow_first_order=True)
        assert (outcome, reserve) == (kind, Q(row["reserve_above_margin"]))
        if kind == "exchange":
            assert json.loads(encode(dict(zip(EXCHANGE_FIELDS, fields, strict=True)))) == {
                key: row[key] for key in EXCHANGE_FIELDS}
            rho = Q(row["rho"])
            phase_queries.add(rho)
            anchor, deficit = menu[rho]
            erased = min(u, 1-A-hi-u+a-d)
            assert 0 < anchor <= rho <= erased <= u
            assert certified[anchor, deficit][0] < 0
            if "phase_anchor" in row:
                assert Q(row["phase_anchor"]) == anchor
            if rho == u:
                assert branch == HIGH and anchor == u == erased
                mark_uses[branch] += 1
                if number == 411:
                    old_d = EXACT_MARK[409][0]
                    old_reg = dict(reg, deficit=lambda q: old_d if q == u else menu[q][1])
                    old_kind, old_reserve, old_fields = scope["exchange"](
                        box, contexts[branch], old_reg, allow_first_order=True)
                    assert old_kind == "exchange" and old_reserve > 0 and old_fields[:2] == (u, old_d)
                    old_floor_reserves.append(old_reserve)
                    erasure_surpluses.append(1-A-hi-2*u+a-d)
            if c == 0:
                assert Q(row["witness_cubic_each_over_k"]) == 0
                if number in (413, 415, 417):
                    assert Q(row["D"]) == deficit
                zero_exchanges[branch] += 1
    assert mark_uses[LOW] == 0 < mark_uses[HIGH]
    if number in (410, 413, 415, 417):
        assert phase_queries == set(menu)
    coverage = {}
    for branch in BRANCHES:
        root = tuple(map(Q, roots[branch]))
        coverage[branch] = check_cover(boxes[branch], root, seam, partition_seam=number not in (413, 415, 417))
        coverage[branch].update(counts[branch], root=root, exact_mark_exchanges=mark_uses[branch],
                                f_zero_exchanges=zero_exchanges[branch])
    gap = min(Q(row["reserve_above_margin"]) for row in rows)
    report = dict(round=number, closed_y=(lo, hi), mark=u, cap=cap, equality_z=seam,
                  f_cutoff=cutoff, branches=coverage, phase_certificates=len(certified),
                  minimum_added_reserve_e12=(gap*10**12//1, gap*10**12//1+1),
                  direct_comparisons=dict(independent))
    if old_cap_guard is not None:
        report["old_cap_guard_at_west_edge"] = old_cap_guard
    if number in (413, 415, 417):
        partition = provenance["r417_audit"]["partition"] if number == 417 else panel["partition"]
        for branch, expected in partition.items():
            assert {key: coverage[branch][key] for key in expected} == expected
        report.update(phase_report, minimum_added_reserve=gap,
                      packing_and_erasure=adaptive_controls(bounds, cap, guards, number))
    if number in (415, 417):
        audit = provenance[f"r{number}_audit"]
        assert gap == Q(audit["minimum_added_reserve"])
        assert len(certified) == audit["unique_applied"]
        assert phase_report["fresh_certificates"] == audit["fresh_certificates"]
        assert phase_report["fresh_phase_tiles"] == audit["phase_tiles"]
        assert phase_report["proof_queries"] == audit["queried_floors"]
        for branch in BRANCHES:
            assert counts[branch]["inherited"] == audit["terminal_counts"][branch]["inherited"]
            assert counts[branch]["exchange"] + counts[branch]["marked"] == audit["terminal_counts"][branch]["added"]
            assert mark_uses[branch] == audit["exact_mark_exchanges"][branch]
            assert zero_exchanges[branch] == audit["f_zero_exchanges"][branch]
        assert report["packing_and_erasure"]["equality_erasure_countermodel"]["discriminant"] == Q(
            audit["seam_countermodel_discriminant"])
    if number == 411:
        assert min(old_floor_reserves) == Q(panel["old_floor_same_leaves_minimum_reserve"]) > 0
        assert min(erasure_surpluses) == Q(panel["exact_mark_min_erasure_surplus"]) > 0
        report["old_floor_same_leaves_minimum_reserve"] = min(old_floor_reserves)
        report["exact_mark_min_erasure_surplus"] = min(erasure_surpluses)
    return report, boxes


def adaptive_controls(bounds, cap, guards, number):
    lo, hi, u = bounds
    b, k, budget = (guards[key] for key in ("f_cut", "k", "budget"))
    p = (2+k)*u
    r_lo, r_hi = 1-A-lo-u, 1-A-hi-u
    # Majorization bounds the high-f cost on both sides of R=2b.
    slope = 2*(u+2*b-1) + k*(b*b*(1+u)+2*u*b)
    assert 0 < b < Q(1, 3) and b < r_hi <= r_lo < u < Q(1, 2)
    assert 2*u > budget and p > 2*cap and budget/p+2*cap < 1
    assert 1+r_hi >= 3*b and slope < 0
    # R=u alone is insufficient for an exact-mark phase anchor at positive f.
    f = Q(1, 1000)
    rho = u-f
    floor = EXACT_MARK[number][0]
    x = floor-Q(1, 10000)
    discriminant = rho*(x*x-2*x+rho)
    assert 0 < x < floor and discriminant < 0
    upper = floor+Q(3, 10**8)
    assert (1-upper)**2 < 1-u < (1-floor)**2
    return dict(low_R_tail_slope=slope, above_f_cutoff_reserve=guards["above_f_cutoff_reserve"],
                top_pair_reserve=guards["top_deficit_reserve"],
                equality_erasure_countermodel=dict(y=hi, z=hi+2*u+A-1, f=f,
                                                    rho=rho, X=x, discriminant=discriminant),
                rank_one_limit=dict(rho=u, X_lower=floor, X_upper=upper))


def verify_join(west, east, west_boxes, east_boxes):
    y = west["closed_y"][1]
    assert y == east["closed_y"][0]
    sections = {}
    for panel, boxes in ((west, west_boxes), (east, east_boxes)):
        u = panel["mark"]
        seam = y+2*u+A-1
        assert panel["equality_z"][0] <= seam <= panel["equality_z"][1]
        sections[panel["round"]] = dict(mark=u, seam_z=seam, branches={
            branch: check_section(boxes[branch], seam, panel["f_cutoff"]) for branch in BRANCHES})
    ua, ub = west["mark"], east["mark"]
    midpoint = y+A+ua+ub-1
    signs = tuple(1-A-y-2*u+midpoint for u in (ua, ub))
    assert signs == (ub-ua, ua-ub)
    if ua != ub:
        assert signs[0]*signs[1] < 0
        for sign, panel, boxes in zip(signs, (west, east), (west_boxes, east_boxes), strict=True):
            branch = LOW if sign < 0 else HIGH
            sections[panel["round"]]["midpoint_branch"] = branch
            sections[panel["round"]]["midpoint_f_sections"] = check_section(
                boxes[branch], midpoint, panel["f_cutoff"])
    return dict(y=y, sections=sections, midpoint_z=midpoint, midpoint_R_minus_u=signs)


def main():
    if not __debug__:
        raise RuntimeError("Exact replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=int, choices=sorted(MARKS), nargs="?")
    args = parser.parse_args()
    provenance = load_json(HERE / "provenance.json")
    for name, pin in provenance["phase"].items():
        assert digest((HERE / "phase" / name).read_bytes()) == pin["bundled_sha256"]
    path = CANONICAL / "upper-panels-1429" / "replay.py"
    assert digest(path.read_bytes()) == PIN
    api = run_path(str(path))
    filed = api["filed_replay"]()
    rounds = (args.panel,) if args.panel else ROUNDS
    phase_functions = []
    results = [verify_panel(number, api, filed, provenance, phase_functions) for number in rounds]
    reports = [report for report, _ in results]
    joins = [verify_join(west, east, west_boxes, east_boxes)
             for (east, east_boxes), (west, west_boxes) in zip(results, results[1:])]
    receipt = dict(trial=TRIAL, A=A, debit=DEBIT, panels=reports, joins=joins,
                   closed_y=(reports[-1]["closed_y"][0], reports[0]["closed_y"][1]))
    if args.panel is None:
        overlap, boxes = verify_panel(411, api, filed, provenance, phase_functions)
        r409, r409_boxes = results[ROUNDS.index(409)]
        r410, _ = results[ROUNDS.index(410)]
        assert r410["closed_y"][0] < overlap["closed_y"][0] < overlap["closed_y"][1] == r410["closed_y"][1]
        receipt["overlapping_panel"] = overlap
        receipt["overlapping_panel_join"] = verify_join(overlap, r409, boxes, r409_boxes)
        context = provenance["r415_extension"]
        continuation = provenance["r417_extension"]
        r415, _ = results[ROUNDS.index(415)]
        inherited_west, east = map(Q, context["inherited_upper_closed_y"])
        r413, _ = results[ROUNDS.index(413)]
        assert r415["closed_y"][1] == inherited_west == r413["closed_y"][0]
        assert r413["closed_y"][1] == r410["closed_y"][0]
        assert inherited_west <= receipt["closed_y"][1] <= east
        joined = receipt["closed_y"][0], east
        assert (r415["closed_y"][0], east) == tuple(map(Q, context["joined_upper_closed_y"]))
        assert joined == tuple(map(Q, continuation["joined_upper_closed_y"]))
        receipt["joined_upper_closed_y"] = joined
        join = joins[-2]
        assert join["y"] == inherited_west
        assert join["midpoint_R_minus_u"] == (-Q(1, 4000), Q(1, 4000))
        for number in (413, 415):
            assert join["sections"][number]["seam_z"] == Q(context["seam_z"][str(number)])
        shared = joins[-1]
        assert reports[-1]["closed_y"] == tuple(map(Q, continuation["added_closed_y"]))
        assert shared["y"] == r415["closed_y"][0] == Q(continuation["shared_y"])
        assert shared["midpoint_R_minus_u"] == (0, 0)
        for number in (415, 417):
            assert shared["sections"][number]["seam_z"] == Q(continuation["shared_seam_z"])
    sys.stdout.buffer.write(api["canonical"](receipt))


if __name__ == "__main__":
    main()
