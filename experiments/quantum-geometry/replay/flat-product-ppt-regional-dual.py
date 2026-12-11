"""Replay the fixed-mask PPT dual on a closed region at 1/10200."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import pairwise, product
from json import dumps
from pathlib import Path
from runpy import run_path
from sys import argv

WIDTH = Q(1, 10200)
STRIP = (Q(449, 4), Q(225, 2))
T_EDGES = tuple(Q(i, 10000) for i in range(9996, 10001))
V_EDGES = (Q(1933, 2000), Q(495, 512), Q(9671, 10000))
PARENT_PATHS = ("1111111110111111101", "1111111110111111111")
UNIT_BOX = (Q(0), Q(1), Q(0), Q(1))
MASK_HASH = "0e0f207b76d03989563032fd7105cc42e089a5f1f393fb1b6ea33f55ed18de30"
ALPHA = Q(13, 5)
ORIGINAL_BOX = (Q(9999, 10000), Q(1), Q(9667, 10000), Q(2417, 2500))
COVER_DEPTH = 19
CALIBRATION = Path(__file__).with_name("flat-product-four-port-calibration.py")
# SHA-256 of the canonical regional object in the R151 certificate.
REGIONAL_SHA256 = "eb96ecfdc52fb7acf28998fb4d429cb7bef22f846ebd4b68681faf155c97ddb8"


def encode(data):
    return dumps(data, sort_keys=True, separators=(",", ":"), default=str,
                 allow_nan=False)


def affine_support(z, k, p, el, eh, H, gamma, A, J, gain, q, gap, charge):
    """Return a lower bound and verify its affine dual decomposition."""
    slope = A/k - 1
    B = 2*A*k - k*k + slope*H/2
    D = gain*(p-gamma)/2 - k*k - slope*J/2
    # The complement charge is at least (2/3) pos(gap2 + z*j + gamma_slope*g)^2.
    gap2 = gap + ALPHA*z*(eh + el/2)
    gamma_slope = z*Q(3, 2)*(gain-ALPHA)

    # Select the intersection with the coupled trace plane.
    if gamma == eh:
        g0 = (eh-H)/(2-gain)
        j0 = eh-g0
        assert j0 + g0 == eh
    else:
        j0, g0 = Q(0), gamma
    assert 0 <= j0 <= J and 0 <= g0 <= gamma
    assert j0 + g0 <= eh and j0 + (gain-1)*g0 == H

    # Supporting squares at j0 and at x0 for the complement lower bound.
    x0 = max(Q(0), gap2+z*j0+gamma_slope*g0)
    constant = z*z*(A*A*el + k*k*p - slope*j0*j0/2)
    constant += charge*(-Q(5, 6)*z*z*j0*j0 + Q(2, 3)*(2*x0*gap2-x0*x0))
    cj = z*z*(-B+slope*j0) + charge*(Q(10, 3)*q*z + Q(5, 3)*z*z*j0 + Q(4, 3)*x0*z)
    cg = z*z*D + charge*Q(4, 3)*x0*gamma_slope

    # Match constant+cj*j+cg*g = lower + sum_i multiplier_i*(rhs_i-a_i*j-b_i*g).
    if gamma == eh:
        coupled = (cj-cg)/(gain-2)
        other = (-cj-coupled, Q(1), Q(1), eh)
    else:
        coupled = -cg/(gain-1)
        other = (cj+coupled, Q(-1), Q(0), Q(0))
    constraints = ((coupled, Q(1), gain-1, H), other)
    assert all(mult >= 0 for mult, _, _, _ in constraints)
    assert cj == -sum(mult*a for mult, a, _, _ in constraints)
    assert cg == -sum(mult*b for mult, _, b, _ in constraints)
    lower = constant - sum(mult*rhs for mult, _, _, rhs in constraints)
    assert lower == constant+cj*j0+cg*g0
    return dict(lower=lower, support_point=(j0,g0), complement_support=x0,
                affine=(constant,cj,cg), dual_terms=constraints)


def replay_tile(api, box, use_dual):
    a,b = STRIP
    z,d,h,g,k0,_,T,budget = api['_common_trace_geometry'](WIDTH,a,b,projection=True)
    inherited,wbar,gain = api['_product_overlap_response_hooks'](d,h,g,k0,Counter(),Counter())
    assert 0 < wbar < k0 and 1 < gain < 2
    cell = actual_box(box, h, d)
    feedback, comparisons, duals = [], [], []
    state = None

    def parameters(z,u,p,k,el,eh,y,q):
        nonlocal state
        old = inherited['joint_parameters'](z,u,p,k,el,eh,y,q)
        if use_dual:
            assert old is not None
            H = 2-p-2*k*k-y/z
            assert H > 0
            gamma = min(eh,H/(gain-1))
            A = ALPHA*api['lower_root'](1-u)
            assert 0 <= el <= eh and 0 <= gamma < p and A > k >= k0
            J = min(old[-1], H)
            assert J >= 0
            state = (u,p,k,el,eh,y,H,gamma,A,J)
        return old

    def response(z,params,q,gap,weak,strong,parity,norm,metrics,incoming):
        control = inherited['physical_response'](
            z,params,q,gap,weak,strong,parity,norm,metrics,incoming,
        )
        if not use_dual:
            return control
        u,p,k,el,eh,y,H,gamma,A,J = state
        orientation = {}
        for bob_is_weak, metric_index in ((True, 0), (False, 1)):
            base,extra,energy = metrics[metric_index]
            bw,bs = (base+extra,base) if bob_is_weak else (base,base+extra)
            dual = affine_support(z,k,p,el,eh,H,gamma,A,J,gain,q,gap,bw)
            cap = energy*(norm-bw*weak-bs*strong-dual['lower'])
            orientation['bob_weak' if bob_is_weak else 'bob_strong'] = dict(
                cap=cap, metric_index=metric_index, energy=energy,
                weak_charge=bw,strong_charge=bs,**dual,
            )
        result = min(control, max(o['cap'] for o in orientation.values()))
        duals.append(dict(control=control, new=result, orientations=orientation,
                          bounds=dict(u=u,p=p,k=k,el=el,eh=eh,y=y,H=H,Gamma=gamma,A=A,J=J),
                          response_inputs=dict(q=q,gap=gap,weak=weak,strong=strong,
                                               parity=parity,norm=norm)))
        return result

    row,margin = api['_common_trace_cover'](
        WIDTH,a,b,0,mode='physical',cell=cell,
        joint_parameters=parameters,physical_response=response,
        on_response=lambda demand,cap: comparisons.append((demand,cap)),
        on_feedback=feedback.append,
    )
    geometry = dict(z=z,d=d,h=h,g=g,k0=k0,T=T,wbar=wbar,G=gain,budget=budget)
    return dict(row=row,margin=margin,comparisons=comparisons,duals=duals,
                feedback=feedback,cell=cell,geometry=geometry)


def area(box):
    left, right, low, high = box
    return (right-left)*(high-low)


def contains(outer, inner):
    return (outer[0] <= inner[0] < inner[1] <= outer[1]
            and outer[2] <= inner[2] < inner[3] <= outer[3])


def child(box, depth, side):
    pieces = list(box)
    axis = 2*(depth % 2)
    pieces[axis + (side == "0")] = (pieces[axis]+pieces[axis+1])/2
    return tuple(pieces)


def actual_box(box, h, d):
    t0, t1, v0, v1 = box
    return (h+(d-h)*t0, h+(d-h)*t1, v0, v1)


def check_parents(api, geometry):
    _, d, h, g, k0, *_ = geometry
    visited = {}
    parents = {}
    for path in PARENT_PATHS:
        box = UNIT_BOX
        for depth in range(len(path)+1):
            prefix = path[:depth]
            cell = actual_box(box, h, d)
            if prefix not in visited:
                hooks, _, _ = api["_product_overlap_response_hooks"](
                    d, h, g, k0, Counter(), Counter())
                comparisons = []
                row, margin = api["_common_trace_cover"](
                    WIDTH, *STRIP, 0, mode="physical", cell=cell,
                    on_response=lambda demand, cap: comparisons.append((demand, cap)),
                    **hooks)
                assert row["unresolved"] == 1 and row["leaves"] == 0 and margin is None
                assert row["checked_area"] and Q(row["unresolved_area"]) == area(cell)
                assert row["unresolved_cells"] == [list(map(str, cell))]
                assert all(0 < demand and demand*demand <= cap for demand, cap in comparisons)
                visited[prefix] = dict(
                    normalized_cell=box, physical_cell=cell, row=row,
                    comparisons=len(comparisons),
                    exact_best_squared_gap=max(
                        (demand*demand-cap for demand, cap in comparisons), default=None))
            if depth < len(path):
                box = child(box, depth, path[depth])
        assert len(path) == 19
        parents[path] = box
    assert tuple(parents.values()) == (
        (Q(1023, 1024), Q(1), Q(247, 256), Q(495, 512)),
        (Q(1023, 1024), Q(1), Q(495, 512), Q(31, 32)),
    )
    return parents, visited


def check_tile(api, box, parent, geometry):
    _, d, h, *_ = geometry
    cell = actual_box(box, h, d)
    control = replay_tile(api, box, False)
    dual = replay_tile(api, box, True)
    older, newer = control["row"], dual["row"]
    assert control["cell"] == cell == dual["cell"]
    assert control["geometry"] == dual["geometry"]
    assert older["checked_area"] and newer["checked_area"]
    assert older["unresolved"] == 1 and older["leaves"] == 0
    assert control["margin"] is None and older["unresolved_cells"] == [list(map(str, cell))]
    assert newer["unresolved"] == 0 and newer["leaves"] == newer["counts"]["moment"] == 1
    assert newer["unresolved_cells"] == [] and Q(newer["unresolved_area"]) == 0
    assert Q(newer["excluded_area"]) == Q(newer["domain_area"]) == Q(older["unresolved_area"]) == area(cell)

    control_pairs = control["comparisons"]
    assert control_pairs and all(0 < lhs and lhs*lhs <= cap for lhs, cap in control_pairs)
    pairs = dual["comparisons"]
    assert len(pairs) == len(dual["duals"]) == 3*len(dual["feedback"])
    index = next(i for i, (lhs, cap) in enumerate(pairs) if lhs*lhs > cap)
    assert index // 3 == len(dual["feedback"])-1
    demand, cap = pairs[index]
    witness = dual["duals"][index]
    orientation_caps = [item["cap"] for item in witness["orientations"].values()]
    assert set(witness["orientations"]) == {"bob_weak", "bob_strong"}
    assert cap == witness["new"] == max(orientation_caps) >= 0
    assert cap < demand*demand <= witness["control"]
    unsquared = demand-api["upper_root"](cap)
    assert unsquared == dual["margin"] == Q(newer["exact_minimum_margin"]) > 0
    for item in witness["orientations"].values():
        assert demand*demand > item["cap"]
        assert all(multiplier >= 0 for multiplier, *_ in item["dual_terms"])
    return dict(
        normalized_cell=box, physical_cell=cell, containing_parent=parent,
        normalized_area=area(box), physical_area=area(cell),
        inherited_row=older, dual_row=newer, feedback=dual["feedback"],
        support=("separate", "joint", "split")[index % 3],
        feedback_step=index//3+1, demand=demand, response_cap=cap,
        squared_gap=demand*demand-cap, unsquared_gap=unsquared,
        inherited_best_squared_gap=max(lhs*lhs-cap for lhs, cap in control_pairs),
        same_feedback_inherited_squared_gap=demand*demand-witness["control"],
        orientation_witnesses=witness["orientations"],
        bounds=witness["bounds"], response_inputs=witness["response_inputs"],
        inherited_comparisons_sha256=sha256(encode(control_pairs).encode()).hexdigest(),
        dual_replay_sha256=sha256(encode(dual).encode()).hexdigest(),
    )


def verify_region(api):
    with redirect_stdout(StringIO()):
        mask = api["check_traded_masked_threshold"](mask_only=True)
    ports = set(api["traded_ports"]())
    assert len(ports) == 400 and mask <= ports and (len(mask), len(ports-mask)) == (48, 352)
    canonical = dumps(sorted((a, b, s, t) for (a, s), (b, t) in mask), separators=(",", ":"))
    assert sha256(canonical.encode()).hexdigest() == MASK_HASH

    geometry = api["_common_trace_geometry"](WIDTH, *STRIP, projection=True)
    z, d, h, g, k0, metrics, trace, budget = geometry
    assert 0 < h < d < 1 and g > 1 and k0 > 0
    root_input = Q(min(1266, 2597-11*STRIP[0]), 10)*api["TRADED_SCHMIDT_CAP"]
    assert z == (1+(25*WIDTH)*(Q(9, 4)+api["upper_root"](root_input)))**2
    parents, ancestors = check_parents(api, geometry)
    region = (T_EDGES[0], T_EDGES[-1], V_EDGES[0], V_EDGES[-1])
    original_box = ORIGINAL_BOX
    assert contains(region, original_box)
    assert area(region) == Q(3, 12500000) == 24*area(original_box)

    assert all(low < high for low, high in pairwise(T_EDGES))
    assert all(low < high for low, high in pairwise(V_EDGES))
    tiles = []
    for (t0, t1), (v0, v1) in product(pairwise(T_EDGES), pairwise(V_EDGES)):
        box = (t0, t1, v0, v1)
        parent, = (path for path, larger in parents.items() if contains(larger, box))
        tiles.append(check_tile(api, box, parent, geometry))
    assert len(tiles) == 8
    # The Cartesian product covers all closed edges and vertices by construction.
    assert sum(tile["normalized_area"] for tile in tiles) == area(region)
    physical = actual_box(region, h, d)
    assert sum(tile["physical_area"] for tile in tiles) == area(physical) == area(region)*(d-h)
    squared = min(tile["squared_gap"] for tile in tiles)
    unsquared = min(tile["unsquared_gap"] for tile in tiles)
    return dict(
        projective_center=Q(1, 25), projective_widths=(WIDTH, WIDTH/2),
        povm_center=Q(1, 400), povm_widths=(WIDTH/16, WIDTH/32),
        raw_width=25*WIDTH, mask_sha256=MASK_HASH, strip=STRIP, purity_floor=Q(49, 625),
        geometry=dict(z=z, d=d, h=h, g=g, k0=k0, metrics=metrics, T=trace, budget=budget),
        normalized_region=region, physical_region=physical,
        normalized_area=area(region), physical_area=area(physical), area_ratio_to_r150=24,
        original_normalized_region=original_box, partition_edges=dict(t=T_EDGES, v=V_EDGES),
        parent_paths=parents, inherited_path_audit=ancestors, tiles=tiles,
        minimum_squared_gap=squared, minimum_squared_gap_interval=api["traded_interval"](squared),
        minimum_unsquared_gap=unsquared, minimum_unsquared_gap_interval=api["traded_interval"](unsquared),
    )


def closed_remainder(parent, inside):
    """Split a closed parent through the endpoints of its closed subrectangle."""
    assert contains(parent, inside)
    left, right, low, high = parent
    t0, t1, v0, v1 = inside
    candidates = (
        (left, t0, low, high),
        (t1, right, low, high),
        (t0, t1, low, v0),
        (t0, t1, v1, high),
    )
    remainder = [box for box in candidates if area(box) > 0]
    assert all(contains(parent, box) for box in remainder)
    assert sum(map(area, remainder)) + area(inside) == area(parent)
    return remainder


def check_cover(api, regional):
    """Match the eight certified tiles to actual terminal paths at this width."""
    a, b = STRIP
    _, d, h, g, k0, *_ = api["_common_trace_geometry"](WIDTH, a, b, projection=True)
    root = (h, d, Q(0), Q(1))
    hooks, _, _ = api["_product_overlap_response_hooks"](d, h, g, k0, Counter(), Counter())
    splits = {}

    def record_split(cell, depth):
        assert cell not in splits
        splits[cell] = depth

    row, margin = api["_common_trace_cover"](
        WIDTH, a, b, COVER_DEPTH, mode="physical", on_split=record_split, **hooks,
    )
    terminals = api["_closed_cover_paths"](root, splits)
    unresolved = {tuple(map(Q, cell)) for cell in row["unresolved_cells"]}
    assert len(unresolved) == row["unresolved"]
    assert len(terminals) == len(unresolved) + row["leaves"] == len(splits) + 1
    assert unresolved <= {cell for cell, _ in terminals}
    assert row["checked_area"] and area(root) == Q(row["domain_area"])
    assert sum(area(cell) for cell, _ in terminals) == area(root)
    assert len({cell for cell, _ in terminals}) == len(terminals)
    assert sum(map(area, unresolved)) == Q(row["unresolved_area"])
    assert margin is None or margin > 0

    terminal_paths = []
    open_boxes = []
    patched = set()
    regional_area = Q(0)
    for cell, path in sorted(terminals, key=lambda terminal: terminal[1]):
        normalized = ((cell[0]-h)/(d-h), (cell[1]-h)/(d-h), *cell[2:])
        if cell not in unresolved:
            terminal_paths.append(dict(path=path, status="excluded_by_inherited_cover"))
            continue
        assert len(path) == COVER_DEPTH
        if path in PARENT_PATHS:
            assert normalized == regional["parent_paths"][path]
            left, right, low, high = regional["normalized_region"]
            inside = (left, right, max(low, normalized[2]), min(high, normalized[3]))
            tiles = [tile for tile in regional["tiles"] if tile["containing_parent"] == path]
            assert len(tiles) == 4
            assert all(contains(inside, tile["normalized_cell"]) for tile in tiles)
            assert sum(tile["normalized_area"] for tile in tiles) == area(inside)
            remainder = closed_remainder(normalized, inside)
            patched.add(path)
            regional_area += area(inside)*(d-h)
            terminal_paths.append(dict(path=path, status="partially_excluded_by_regional_dual",
                                       excluded_rectangle=inside))
        else:
            remainder = [normalized]
            terminal_paths.append(dict(path=path, status="unresolved"))
        open_boxes.extend(dict(path=path, normalized_box=box, physical_box=actual_box(box, h, d))
                          for box in remainder)
    assert patched == set(PARENT_PATHS)
    assert regional_area == regional["physical_area"]
    assert row["leaves"] == 102 and len(unresolved) == 54 and len(open_boxes) == 56
    remainder_area = sum((area(box["physical_box"]) for box in open_boxes), Q(0))
    assert Q(row["excluded_area"]) + regional_area + remainder_area == area(root)
    return dict(strip=STRIP, depth=row["depth"], inherited_leaves=row["leaves"],
                inherited_unresolved=len(unresolved), inherited_excluded_area=Q(row["excluded_area"]),
                inherited_minimum_margin=margin, domain=root, regional_excluded_area=regional_area,
                remaining_area=remainder_area, remaining_boxes=open_boxes,
                terminal_paths=terminal_paths)


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    if argv[1:]:
        raise SystemExit("Usage: flat-product-ppt-regional-dual.py")
    api = run_path(str(CALIBRATION))
    regional = verify_region(api)
    assert sha256(encode(regional).encode()).hexdigest() == REGIONAL_SHA256
    cover = check_cover(api, regional)
    # The registered F0/M^2 partition is closed across the strip endpoints.
    endpoints = (Q(0), Q(108)) + tuple(Q(i, 4) for i in range(436, 493))
    strips = tuple(pairwise(endpoints))
    assert endpoints[0] == 0 and endpoints[-1] == 123 and len(strips) == 58
    assert all(a < b for a, b in strips) and STRIP in strips
    cover.update(depth_limit=COVER_DEPTH, partition=tuple(strips), strips_checked=1,
                 full_width_bound_established=False)
    print(encode(dict(regional=regional, cover=cover, regional_sha256=REGIONAL_SHA256)))


if __name__ == "__main__":
    main()
