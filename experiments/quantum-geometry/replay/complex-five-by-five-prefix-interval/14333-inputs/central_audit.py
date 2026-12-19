"""Check same-pencil margins, central joins, overlap, and gap witnesses."""
from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
from pathlib import Path
import json
import runpy

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
EXPECTED = HERE / "expected"
central = runpy.run_path(str(HERE / "central.py"))
old, package, pr, ext, exterior, fixture, residual = central["load"]()
contains = central["contains"]
SCALE = central["SCALE"]

def fraction_cell(strings):
    return tuple(map(F, strings))

def same_pencil():
    a, b, h, s, gamma = (pr[name] for name in ("A","B","h","s","gamma"))
    d, r_cap, spread = (pr[name] for name in ("d","r_cap","spread"))
    yl, yu, join, cap = (pr[name] for name in ("Y_LO","Y_HI","F_JOIN","F_CAP"))
    values = {}
    for level, endpoint, side in ((pr["LOW_REFERENCE"], yl, "lower"),
                                  (pr["HIGH_REFERENCE"], yu, "upper"),
                                  (s, None, "final")):
        weight = pr["constant_reciprocal_crossing_weight"](level)
        out = {
            "level": level,
            "count_lower_margin": 1-a-a/level,
            "count_upper_margin": 1-a*(1/level-1),
            "uniform_R_lower": 1-5*a-level,
        }
        if endpoint is not None:
            vertex = weight/(2*gamma)
            out["reference_vertex_side_margin"] = (vertex-endpoint if side == "lower" else endpoint-vertex)
            out["reference_excess"] = gamma*endpoint**2+weight*(1-a-level-endpoint)-b
        assert min(out.values()) > 0
        values[side] = out
    c = pr["cert"].c_pre
    defect = b-c*h+c*c/(4*gamma)
    rt = (b-gamma*yl**2)/c
    values["final_budget"] = {
        "F4_plus_5Delta_over_6_upper": defect,
        "Delta_upper": 6*defect/5,
        "R_upper": rt,
        "margins": {
            "spread": spread-6*defect/5,
            "R": r_cap-rt,
            "majorization_defect": 2*d*(1-d-r_cap)-defect,
            "majorization_sorted": 1-r_cap-2*d,
            "w_at_f_cap": h-yu-cap,
            "top_entries_above_s": 1-d-s,
            "s_plus_r3_below_1": 1-s-r_cap-d,
            "f_cap_below_s": s-cap,
            "retained_trace_at_f_join": 2-a-yu-join-F(2,5)*spread/yl-1,
            "constant_reciprocal": 6*F(9,40)**2-b,
            "rho_denominator": pr["denominator"](yu),
            "cofactor_extraction_norm_squared": 1-(1+4*cap)/9,
        },
    }
    assert min(values["final_budget"]["margins"].values()) > 0
    assert pr["Y_LO"] <= ext["Y_CUTS"][0] < ext["Y_CUTS"][-1] <= pr["Y_HI"]
    assert package["correction_witness"]()["corrected_headroom_in_120Z_over_q"] == F(4,25)
    return values

def replay_slack():
    root = fraction_cell(residual["root_y_f_q"])
    minima = [F(10)]*4
    for y, f, q in product(range(305,356), range(36), range(52,72)):
        cell = (F(y,1000), F(y+1,1000), F(f,10000), F(f+1,10000), F(q,100), F(q+1,100))
        bounds = central["slack_coefficients"](pr,cell)
        assert bounds is not None
        minima = [min(a,b) for a,b in zip(minima,bounds)]
    assert root == tuple(map(F, ("61/200","89/250","0","9/2500","13/25","18/25")))
    cut = central["SLACK_CUT"]
    assert cut == F(4,5)*central["D_LOW"]
    assert minima[0]+cut > 0
    assert all(v>=a for v,a in zip(minima[1:],(F(1),F(1,2),F(4,5))))
    directed = [v*SCALE//1 for v in minima]
    replay = {
        "slack_variables": ["delta","z","Delta"],
        "coefficients": (F(1), F(1,2), F(4,5)),
        "grid_closed_tiles": 36720,
        "necessary_strict_upper": cut,
        "rounded_down_base_and_credits_1e12": [F(v,SCALE) for v in directed],
        "minimum_floor_on_excluded_slacks_down_1e12": F((minima[0]+cut)*SCALE//1,SCALE),
    }
    assert json.loads(central["json_text"](replay)) == fixture["high_slack_on_old_residual_root"]
    return replay

def strata(cuts):
    return sorted([*cuts, *((a+b)/2 for a,b in pairwise(cuts))])

def evaluate_joins(rows):
    cuts = ext["Y_CUTS"], ext["F_CUTS"], ext["Q_CUTS"]
    indices = tuple(range(len(a)-1) for a in cuts)
    universe = dict((index, tuple(x for i,axis in zip(index,cuts) for x in axis[i:i+2]))
                    for index in product(*indices))
    assert len(universe) == len(rows) == 36
    for row in rows:
        assert fraction_cell(row["root"]) == universe[tuple(row["index"])]
        assert not row["gaps"], row["index"]
    old_index = ext["REMAINING_INDEX"]
    old_cell = universe[old_index]
    old_only = 0
    joins = Counter()
    probes = tuple(map(strata,cuts))
    for point in product(*probes):
        owners = {i for i,root in universe.items() if contains(root,point)}
        assert owners
        y,f,q = point
        yl,yu,fl,fu,ql,qu = old_cell
        assert (old_index in owners) == contains(old_cell, point)
        exclusive_old = yl<y<yu and fl<=f<fu and ql<q<qu
        assert (owners == {old_index}) == exclusive_old
        old_only += exclusive_old
        joins["shared between central roots"] += len(owners)>1
        joins["shared with old residual root"] += old_index in owners and len(owners)>1
        joins["left wing seam"] += y == cuts[0][0]
        joins["right wing seam"] += y == cuts[0][-1]
        joins["scalar band seam"] += f == cuts[1][-1]
        joins["q=0"] += q == 0
        joins["q=1"] += q == 1
    volume = central["volume"]
    central_cell = tuple(x for axis in cuts for x in (axis[0],axis[-1]))
    assert sum(map(volume,universe.values())) == volume(central_cell)
    assert old_only == 2 and joins["shared with old residual root"] == 25
    return {
        "domain_y_f_q": central_cell,
        "central_strata": len(probes[0])*len(probes[1])*len(probes[2]),
        "join_strata": dict(joins),
        "old_root_only_strata": old_only,
        "old_root_only_region": "(61/200,89/250) × [0,9/2500) × (13/25,18/25)",
        "old_root_volume": volume(old_cell),
        "central_volume": volume(central_cell),
        "physical_cap": "f+q ≤ 1. Strict cap discards require f_l+q_l > 1.",
        "wing_faces": [cuts[0][0],cuts[0][-1]],
        "scalar_face": cuts[1][-1],
    }

def gap_probes():
    assess = central["make_assessor"](old, package, pr, exterior, 7)
    to_point = central["singleton"]
    witnesses = []
    for point in ((F(327,1000),F(1,1000),F(9,20)),
                  (F(329,1000),F(1,10000),F(37,50))):
        cell = to_point(point)
        errors = old["exterior_values"](pr,exterior,cell)
        errors = {name: bounds for name,bounds in errors.items() if bounds != [0,0]}
        assert all(bounds[1]<0 for bounds in errors.values())
        values = assess(cell,True)
        floor = values["joint cofactor, full spread"]
        assert floor>0 and not contains(fraction_cell(residual["root_y_f_q"]),point)
        witnesses.append({
            "y_f_q": point,
            "inherited_directed_intervals_scaled_1e12": errors,
            "joint_full_spread_floor_down_1e12": floor*SCALE//1,
            "high_slack_floor_down_1e12": values["high slack"]*SCALE//1,
        })
    return witnesses

def main():
    rows = []
    for i in range(3):
        rows.extend(json.loads((EXPECTED / f"central-{i}.json").read_bytes()))
    methods = Counter()
    for row in rows:
        methods.update(row.get("methods", {}))
    new_floor, new_worst, new_method = min(
        row["minimum_floor_leaf"] for row in rows if row.get("minimum_floor_leaf") is not None)
    assert new_floor > 0
    slack = replay_slack()
    result = {
        "trial": central["TARGET"],
        "crossing": pr["s"],
        "scope": "Finite rational certificate of the closed central domain under the pinned analytic same-pencil reductions.",
        "guards": same_pencil(),
        "joins": evaluate_joins(rows),
        "old_root": {"low_spread": residual, "high_slack": slack},
        "gap_probes": gap_probes(),
        "new_leaves": sum(methods.values()),
        "new_method_counts": dict(methods),
        "new_max_depth": max(row.get("max_depth",0) for row in rows),
        "new_minimum_floor_down_1e12": new_floor,
        "new_minimum_cell": new_worst,
        "new_minimum_method": new_method,
        "minimum_floor_down_1e12_including_reuse": min(new_floor, residual["minimum_floor_down_1e12"],
            int(F(slack["minimum_floor_on_excluded_slacks_down_1e12"])*SCALE)),
        "uncovered_central_tiles": [],
    }
    print(central["json_text"](result))

if __name__ == "__main__":
    main()
