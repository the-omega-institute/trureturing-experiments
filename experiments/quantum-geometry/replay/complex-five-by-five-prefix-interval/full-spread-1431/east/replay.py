"""Exact replay of the four-slice and pair comparisons at trial 14.31."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ADAPTATION = HERE.parent / "low/adapt.py"
ADAPTATION_PIN = "f0ea252e55e9d92b0d949781e4f2dae06818639089a8c84b10144297c77b8fb3"
assert sha256(ADAPTATION.read_bytes()).hexdigest() == ADAPTATION_PIN
donor = run_path(str(ADAPTATION))
Q = donor["scope"]["Q"]
LO, HI = Q("0.4012"), Q("0.462057")

def load(use_witnesses=True):
    source = donor["source"]
    replacement = """            Rl, Rh = r+zl, min(Rmax,r0(lo)+zh)
            assert Rl <= Rh
            h = 1+(s(hi)-fh)/(2*max(u,Rh))
            alternative = P*Rl+J*min(fl*(Rl-fl), fh*(Rl-fh))+G*h*(Rl-fh)
            alternative += delta_credit*delta_floor-cross_penalty*fh-B-MARGIN
            alternative_rate = P+J*fl+G*h
            if alternative > left+z_rate*zl:
                left, z_rate = alternative-alternative_rate*zl, alternative_rate
            mark_sign = left+z_rate*zl"""
    changes = [
        ("range(8, 33)", "range(8, 61)"),
        ("for j2 in (Q(0), None):", "for j2 in (Q(0),):"),
        ("            mark_sign = left+z_rate*zl", replacement),
        ("            Wlo, Whi = r+zl-fh, min(Rmax,r0(lo)+zh)-fl",
         "            raise AssertionError('cofactor function reached')\n"
         "            Wlo, Whi = r+zl-fh, min(Rmax,r0(lo)+zh)-fl"),
    ]
    if not use_witnesses:
        changes.extend([
            ("c = Q(2125,64)*k", "c = Q(0)"),
            ("c_pair = Q(555,16)*k", "c_pair = Q(0)"),
        ])
    for old,new in changes:
        assert source.count(old) == 1, old
        source = source.replace(old,new,1)
    scope = dict(__name__="r356", __file__=str(donor["DONOR"]))
    exec(compile(source,"<r356-adapted-verifier>","exec"),scope)
    return scope

def replay():
    scope = load()
    assert scope["TRIAL"] == Q(1431,100) and scope["A"] == Q(69,500)
    assert Q(4)*scope["A"] == Q(69,125)
    for n in range(5):
        for fifth in (0,1):
            squares = [Q(1)]*n+[Q(1,2)]*(4-n)+[Q(fifth)]
            assert (sum(squares)-2)**2+2-sum(x*x for x in squares) >= Q(1,2)
    for n,choose_four in enumerate((0,0,0,0,1,5)):
        assert choose_four-n+3 >= 0

    schedule_path = HERE / "schedule.txt"
    schedule = [tuple(map(Q,line.split())) for line in schedule_path.read_text().splitlines()]
    assert all(len(panel)==3 for panel in schedule)
    def partition(panels):
        scope["closed_partition"]([row[:2] for row in panels], LO, HI)
    partition(schedule)
    try:
        partition(schedule[:15]+schedule[16:])
    except AssertionError:
        pass
    else:
        raise AssertionError("omitted panel accepted")
    try:
        load(False)["band"](*schedule[0],depth_limit=22)
    except ValueError as exc:
        assert exc.args[0][0] == "unresolved cell"
    else:
        raise AssertionError("witness-free control closed the first panel")

    totals, used, rows = Counter(), set(), []
    for lo,hi,u in schedule:
        row, floors = scope["band"](lo, hi, u, depth_limit=24)
        totals.update(row["cells"])
        used.update(floors)
        rows.append(row)
    partition([tuple(map(Q, row["closed_y"])) for row in rows])
    assert used == {Q(rho) for row in rows for rho in row["phase_floors"]}
    exact_results = {}
    guard = scope["guards"]["phase_with_ratio"]

    def traced_guard(rho, deficit, ratio):
        result = guard(rho, deficit, ratio)
        if result is not None:
            exact_results[rho, deficit, ratio] = result
        return result

    scope["guards"]["phase_with_ratio"] = traced_guard
    phases = []
    for rho in sorted(used):
        ratio, ceiling, tiles = scope["phase"](rho)
        deficit = scope["deficit"](rho)
        key = (rho, deficit, ratio)
        assert key in exact_results, "missing phase calculation for a terminal floor"
        exact_ceiling, exact_tiles = exact_results.pop(key)
        assert tiles == exact_tiles and tiles > 0
        scale = scope["SCALE"]
        assert exact_ceiling <= Q(ceiling, scale) < exact_ceiling + Q(1, scale)
        assert ceiling < 0
        phases.append((ratio, ceiling, tiles))
    assert not exact_results, "phase calculation outside the terminal floors"
    receipt = {
        "trial": str(scope["TRIAL"]),
        "A": str(scope["A"]),
        "closed_y": [str(LO),str(HI)],
        "margin": str(scope["MARGIN"]),
        "panels": len(rows),
        "cells": dict(totals),
        "terminal_cells": sum(value for key,value in totals.items() if key != "empty_branch"),
        "affine_e12": min(row["affine_reserve_e12"] for row in rows if row["affine_reserve_e12"] is not None),
        "squared_e12": min(row["squared_gap_e12"] for row in rows if row["squared_gap_e12"] is not None),
        "phase_count": len(used),
        "phase_ceiling_e12": max(bound for _,bound,_ in phases),
        "phase_tiles": sum(tiles for _,_,tiles in phases),
        "max_ratio": max(ratio for ratio,_,_ in phases),
        "schedule_sha256": sha256(schedule_path.read_bytes()).hexdigest(),
        "cofactor_used": False,
        "omitted_panel_rejected": True,
        "witness_free_control_first_panel_unresolved": True,
    }
    assert receipt["affine_e12"] > 0 and receipt["squared_e12"] > 0
    assert receipt["phase_ceiling_e12"] < 0
    return receipt

if __name__ == "__main__":
    print(json.dumps(replay(),sort_keys=True))
