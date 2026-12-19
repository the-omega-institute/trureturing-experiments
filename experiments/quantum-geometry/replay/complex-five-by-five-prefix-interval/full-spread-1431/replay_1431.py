"""Replay the closed 14.31 proof and reproduce its exact numerical receipt."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import inspect
import json
import subprocess
import sys
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

ROOT = Path(__file__).resolve().parent
WEST = ROOT / "west.py"
EXPECTED = ROOT / "bridge.exact.json"

def load():
    assert sha256(WEST.read_bytes()).hexdigest() == "63975d94c71d16fe45a89296e1a0617c537bf70a7b30f82af05a8656a67c5547"
    west = run_path(str(WEST))
    west["verify_moments"]()
    loader = inspect.getsource(west["load_regional"])
    assert loader.count("    for old, new in changes:") == 1
    loader = loader.replace("    for old, new in changes:", """
    changes.extend([
        ('    young = Q(".75")', '    young = Q(".65")'),
        ('    delta_credit = 2*(1-Xmax)-young-G*s(lo)/(2*r)',
         '    gamma = 1+coarse/3\\n'
         '    leverage = (2*G/3)*(1/max(u,Rmax)-1)\\n'
         '    assert leverage > 0\\n'
         '    debit = G*((s(lo)/2+coarse/6)/r+(1-r)*gamma)\\n'
         '    delta_credit = 2*(1-Xmax)-young-debit'),
        ('        pack_slope = J if rate == large else curvature',
         '        pack_slope = (J if rate == large else curvature)+leverage\\n'
         '        curvature += leverage'),
        ('            mu = 3+hi\\n            trace = 5+Q(13,4)*hi+2*fh',
         '            mu = 3+Q(3,4)*hi\\n            trace = 5+3*hi+2*fh'),
        ('            mark_sign = left+z_rate*zl', '''            Rl, Rh = r+zl, min(Rmax,r0(lo)+zh)
            assert Rl <= Rh
            h = 1+(s(hi)-fh)/(2*max(u,Rh))
            alternative = P*Rl+(J+leverage)*min(fl*(Rl-fl), fh*(Rl-fh))+G*h*(Rl-fh)
            alternative += delta_credit*delta_floor-cross_penalty*fh-B-MARGIN
            alternative_rate = P+(J+leverage)*fl+G*h
            if alternative > left+z_rate*zl:
                left, z_rate = alternative-alternative_rate*zl, alternative_rate
            mark_sign = left+z_rate*zl'''),
        ('range(8, 33)', 'range(8, 61)'),
    ])
    for old, new in changes:""")
    scope = dict(west)
    exec(compile(loader, "<combined R356 comparisons>", "exec"), scope)
    return scope["load_regional"](), west

def branch_boxes(regional, bounds):
    lo, hi, u = bounds
    cap, margin = regional["A"], regional["MARGIN"]
    budget = regional["budget"]
    minimum = regional["minimum"]
    b = budget(lo)
    step = Q(1, regional["SCALE"])
    v = regional["root_floor"](b / 6) + step
    assert (v - step)**2 <= b / 6 < v**2
    k = 1 / (9 * (3 + 2*v))
    p, j, g = (2+k)*u, 2+k*(1+2*u), 5*k*u
    coarse = next(f for i in range(100, 201) for f in [Q(i, 1000)]
                  if 2*p*f + j*f*f > b + margin)
    s = lambda y: 1 - cap - y
    r = s(hi) - u
    r_max = b / p
    rate_large = p + g
    rate_small = p + g*(1 + s(hi)/(2*u))
    large_min = minimum(lambda y: rate_large*(s(y)-u) + g*s(y)/2 - budget(y), lo, hi)
    small_min = minimum(lambda y: rate_small*(s(y)-u) - budget(y), lo, hi)
    return {
        "R >= u": (max(Q(0), 2*u-s(lo)), min(r_max-r, (margin-large_min)/rate_large), Q(0), coarse),
        "R <= u": (Q(0), min(u-r, r_max-r, (margin-small_min)/rate_small), Q(0), coarse),
    }


def report(regional, west, bounds, depth):
    panel, used = regional["band"](*bounds, depth_limit=depth)
    counts, open_cells, floors = Counter(), [], set()
    expected = branch_boxes(regional, bounds)
    for name, zl, zh in panel["empty_branches"]:
        box = expected.pop(name)
        assert (Q(zl), Q(zh)) == box[:2] and box[0] > box[1], "empty branch"
    for name, zl, zh, fl, fh, tree in panel["trees"]:
        box = tuple(map(Q, (zl, zh, fl, fh)))
        assert box == expected.pop(name) and box[0] <= box[1], "branch root"
        west["check_tree"](tree, box, counts, open_cells, floors)
    assert not expected, "missing branch"
    assert floors == used == set(map(Q, panel["phase_floors"]))
    assert open_cells == panel["unresolved_zf_boxes"]
    assert counts == {name: value for name, value in panel["cells"].items()
                      if name != "finite_latitude_only_at_same_cell"}
    return panel, used

def inherited_replay(workdir, script, script_pin, receipt, receipt_pin):
    for name, pin in ((script, script_pin), (receipt, receipt_pin)):
        assert sha256((workdir / name).read_bytes()).hexdigest() == pin
    child = "import runpy, sys; sys.stdout.reconfigure(newline='\\n'); runpy.run_path(sys.argv[1], run_name='__main__')"
    output = subprocess.run([sys.executable, "-IBS", "-c", child, script],
                            cwd=workdir, check=True, stdout=subprocess.PIPE).stdout
    assert output == (workdir / receipt).read_bytes(), receipt
    return json.loads(output)

def schedule():
    west_marks = (
        3160, 3160, 3136, 3131, 3106, 3091, 3106, 3091, 3076, 3061,
        3046, 3021, 3016, 3001, 2986, 2971, 2971, 2961, 2946, 2931,
        2901, 2906, 2901, 2886, 2871, 2856, 2821, 2826, 2801, 2776,
        2761, 2756, 2731, 2711, 2696, 2686, 2661, 2651, 2636, 2621,
    )
    first = [(Q(130+i,500), Q(131+i,500), Q(mark,10000))
             for i, mark in enumerate(west_marks)]
    second = [(Q(170+i,500), min(Q(171+i,500),Q(1003,2500)), Q(2621-10*i,10000))
              for i in range(31)]
    return first + second

def replay():
    regional, west = load()
    trial, A, margin = (regional[k] for k in ("TRIAL", "A", "MARGIN"))
    assert (trial, A, margin) == (Q(1431,100), Q(69,500), Q(1,100000))
    lo, hi = Q(13,50), Q(1003,2500)
    physical = (Q(0), 4*A)
    scheduled = schedule()
    partition = regional["closed_partition"]
    intervals = [panel[:2] for panel in scheduled]
    partition(intervals, lo, hi)
    for bad in (intervals[:20]+intervals[21:],
                intervals[:40]+[(intervals[40][0]+Q(1,10**8), intervals[40][1])]+intervals[41:]):
        try:
            partition(bad, lo, hi)
        except AssertionError:
            pass
        else:
            raise AssertionError("accepted a gap in the closed cover")

    # Verify the two spectral cube comparisons required for the witness bounds.
    for units in range(5):
        for last in (0, 1):
            squares = [Q(1)]*units + [Q(1,2)]*(4-units) + [Q(last)]
            assert (sum(squares)-2)**2+2-sum(x*x for x in squares) >= Q(1,2)
    for units, choose_four in enumerate((0,0,0,0,1,5)):
        assert choose_four-units+3 >= 0

    counts, floors, rows = Counter(), set(), []
    for bounds in scheduled:
        panel, used = report(regional, west, bounds, 12)
        assert tuple(map(Q,panel["closed_y"])) == bounds[:2]
        assert not panel["unresolved_zf_boxes"], (bounds, panel["unresolved_zf_boxes"][:1])
        counts.update(panel["cells"])
        floors.update(used)
        rows.append({
            "closed_y": panel["closed_y"], "reference_mark": panel["reference_mark"],
            "affine_e12": panel["affine_reserve_e12"], "squared_e12": panel["squared_gap_e12"],
            "exact_affine": panel["min_exact_affine_reserve"],
            "exact_squared": panel["min_exact_squared_gap"],
        })
    partition([tuple(map(Q,row["closed_y"])) for row in rows], lo, hi)
    affine = min(Q(row["exact_affine"]) for row in rows if row["exact_affine"] is not None)
    squared = min(Q(row["exact_squared"]) for row in rows if row["exact_squared"] is not None)
    assert affine > 0 and squared > 0
    phases = [regional["phase"](rho) for rho in sorted(floors)]
    phase_ceiling = max(ceiling for _,ceiling,_ in phases)
    assert phase_ceiling < 0

    original_low = inherited_replay(
        ROOT / "low", "verify.py",
        "2d015be9ad995642176b4940614937dc298c501a280c34fb9f466bd1cdc24115",
        "trial-1431-low.exact.json",
        "36cf2bad5d7fa750d44a1c356a7a0ed02749f2bdb4e7b243cf3242d1651cc0c1",
    )
    low_extension = inherited_replay(
        ROOT / "low-extension", "verify.py",
        "bd3c15d22595cd0408f145ab4a6d74d2efdde82584dee9ea1f9c21a95025973b",
        "extension.exact.json",
        "9f6617b31ac9111ce3450a7f154f06034818f9e8155ac577c1470eaf9892945f",
    )
    east = inherited_replay(
        ROOT / "east", "replay.py",
        "b602023b184d8ed464f002df9122edd623afdb19a1b2d359d07fb95bac42054d",
        "closure.exact.json",
        "3d6595bbb74a247b8d988a3b344afb7497149fbc541a1da5b9b739986cfe1b95",
    )
    upper = inherited_replay(
        ROOT / "upper", "verify.py",
        "0538ced76c659b4d1003369276316c1891f81a800d887a093f3c90f58599b794",
        "upper-1431.exact.json",
        "7745e55222eab3c57ec9c57fde6a46bcbabe9eb8cb46d43cf2bf6ab0e39caeaf",
    )
    for receipt in (original_low, east, upper):
        assert (Q(receipt["trial"]), Q(receipt["A"])) == (trial,A)
    # The extension's pinned driver asserts the trial and cap internally.
    for receipt, signed_key in ((original_low,"signed_squared_gap_e12"),
                                (low_extension,"signed_squared_reserve_e12"),
                                (east,"squared_e12")):
        assert receipt[signed_key] > 0 and receipt["phase_ceiling_e12"] < 0
        assert receipt.get("affine_reserve_e12",receipt.get("affine_e12",0)) > 0
        assert Q(receipt.get("strict_budget_excess_lower",receipt.get("margin","0"))) == margin

    new_band = [str(lo),str(hi)]
    chain = [original_low["joined_closed_y"], low_extension["closed_y"], new_band,
             east["closed_y"], *upper["closed_chain"]]
    partition([tuple(map(Q,panel)) for panel in chain], *physical)
    bridge = [low_extension["closed_y"][1], upper["closed_y"][0]]
    assert bridge == ["13/50", "462057/1000000"]
    exact_upper = min(Q(panel["minimum_excess"]) for panel in upper["panels"])
    assert exact_upper == Q(upper["minimum_excess"]) and 0 < exact_upper < margin
    return {
        "trial": str(trial), "A": str(A), "physical_y": list(map(str,physical)),
        "closed_chain": chain, "bridge_closed_y": bridge, "new_closed_y": new_band,
        "whole_spread_excluded": True,
        "checked_global_budget_excess_lower": str(exact_upper),
        "strict_bridge_budget_excess_lower": str(margin),
        "new_panel_count": len(rows), "new_panels": rows,
        "new_terminal_cells": {k:v for k,v in counts.items() if k!="finite_latitude_only_at_same_cell"},
        "new_min_affine_reserve_e18": int(affine*10**18),
        "new_min_signed_squared_reserve_e18": int(squared*10**18),
        "new_min_exact_affine_reserve": str(affine),
        "new_min_exact_signed_squared_reserve": str(squared),
        "new_phase_floors": len(phases),
        "new_phase_tiles": sum(tiles for _,_,tiles in phases),
        "new_phase_ceiling_e12": phase_ceiling,
        "new_phase_max_ratio": max(ratio for ratio,_,_ in phases),
        "inherited_receipts_byte_matched": 4,
        "omitted_panel_rejected": True, "perturbed_endpoint_rejected": True,
        "inherited_margins": {
            "R355_low": {"margin": str(margin), "affine_e12": original_low["affine_reserve_e12"],
                         "squared_e12": original_low["signed_squared_gap_e12"]},
            "R356_low_extension": {"margin": str(margin), "affine_e12": low_extension["affine_reserve_e12"],
                                   "squared_e12": low_extension["signed_squared_reserve_e12"]},
            "R356_east": {"margin": str(margin), "affine_e12": east["affine_e12"],
                          "squared_e12": east["squared_e12"]},
            "R355_upper": {"panels_exact_minima": [p["minimum_excess"] for p in upper["panels"]]},
        },
    }

if __name__ == "__main__":
    expected = EXPECTED.read_bytes()
    assert sha256(expected).hexdigest() == "d9706dc71352d9f01031c0e21e7f719d59212f3978ef6f065835eaae278adcf0", EXPECTED
    actual = json.dumps(replay(), sort_keys=True, allow_nan=False) + "\n"
    assert actual.encode() == expected, "R357 bridge receipt mismatch"
    sys.stdout.buffer.write(actual.encode())
