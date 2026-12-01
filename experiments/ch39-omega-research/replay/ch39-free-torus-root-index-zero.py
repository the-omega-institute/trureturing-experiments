"""Audit the fixed thirteen-tower gauge-root cover as a net-zero magnetic cover.

The four JSONL inputs are the published numerical replays. This program checks
identities, reconstructs the integer partition and inherited parameter boxes,
and computes a full-kernel gap and finite height-table filter. The numerical
interval certificates are premises, reproducible with their original scripts.
"""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
SIZE = 512
FINE = 1024
SCALE = 2**40
SOURCE_SHA = "f3991a496c4bcbaa521011590affb1ee8008a892ccc4c03addcb7f924ca84076"
INPUTS = {
    "baseline": "11a9060d1e29d35ff9f708a7c9658ae32323b1b360f362dbc1db8c781258660d",
    "refinement": "4a58cadf10c10f3bdca30bc1d2a904a49c9208b8769a0b565c84580683005c84",
    "newton": "054bb67648f8a98e05504200f244638f9fbad4f9fc227daf467cb79c61cd56ee",
    "remainder": "ba9957e3aecb5c0045e7e1290124067d3addd87b9562b767592e70f876750df0",
    "positive_control": "e8172a72c3e9f39609752f4354f758ed4791feca19691c267040a1164dfb88d8",
}
SOURCES = {
    "ch39-free-reference-chiral-gauge.py": "8a28264ba1ac774c36c95e29b42bedf97e4ac44206c243600fefb1cd2c0b54c5",
    "ch39-continuous-target-gauge-refinement.py": "3a924c879c99d162b7b0d6ae10b3e39738ece5d255fbbe7e6f3ac678bb1ea230",
    "ch39-free-torus-newton-cover.py": "7d1a30149430c13b64bba66fe4fcdf523547c082178bd5b2f96467b22e4b53c4",
    "ch39-newton-remainder-reference.py": "6c5ff2ba6124dfd04ae863147f1e6d6b0705fafaf2d11a3b53bd0b6688072fec",
    "ch39-self-reference-global-joint.py": "ff2376dcc87e1cd7c94ca852a287566953ee58a01b478a2cee17de5a1ebb73a0",
    "ch39-unit-gauge-root-index-range-zero.py": "2cb9c0ec272e47ebe0fee5b7b099b0596892a38285f35aa919eb34130035edbd",
    "ch39-joint-gauge-chiral-index-area.py": "adc0a5af41837c3324734395e1f8616031bc50073bcdfc1cfa8a06bea339a237",
    "ch39-closed-five-link-three-clock38.py": "a7696c4b71136c6e4a59c705806fadef42e7afe42780f6aa90033aab09605fb1",
    "ch39-refined-340-gauge.py": "c9d4be61dd8cdafc764999419e6722ee4bfb495d0ebb6b7a8f2d196d33657acc",
}


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def read_input(name, path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == INPUTS[name], name
    return json.loads(raw.splitlines()[-1])


def cells_in(tile):
    i, j, width = tile
    return set(product(range(i, i+width), range(j, j+width)))


def reflect(cells, size):
    return {(size-1-i, size-1-j) for i, j in cells}


def full(cells, size):
    assert all(0 <= i < size//2 and 0 <= j < size for i, j in cells)
    return cells | reflect(cells, size)


def check_cells(cells, size, count, fingerprint):
    expanded = full(cells, size)
    assert len(expanded) == count and digest(sorted(expanded)) == fingerprint
    return expanded


def from_list(values):
    ordered = list(map(tuple, values))
    assert ordered == sorted(set(ordered))
    return set(ordered)


def fixed_sources():
    for name, fingerprint in SOURCES.items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == fingerprint, name
    up = runpy.run_path(str(ROOT/"ch39-free-torus-newton-cover.py"))
    loaded = {}
    with patch.object(runpy, "run_path", up["source_loader"](loaded)):
        free = runpy.run_path(str(ROOT/"ch39-free-reference-chiral-gauge.py"))
        assert len(loaded) == 36
        assert digest(sorted(loaded.items())) == "f18393f6479e7f4ef621565fb84fd4d74509eaf91913ce9092694a250a926f47"
        runpy.run_path(str(ROOT/"ch39-refined-340-gauge.py"))
    assert len(loaded) == 37 and digest(sorted(loaded.items())) == SOURCE_SHA
    return free, up


def magnetic_partition(free):
    same = free["same"]
    boxes = same["zero"]["covering"]()
    assert len(boxes) == len(set(boxes)) == 297
    origin = (-6, -6, 12)
    def lift(box):
        i, j, w = box
        cells = {(a % SIZE, b % SIZE) for a, b in cells_in((2*i, 2*j, 2*w))}
        return cells | reflect(cells, SIZE)
    ordinary = set().union(*(lift(box) for box in boxes))
    central = lift(origin)
    magnetic = ordinary | central
    assert magnetic == same["magnetic_cover"](SIZE)
    assert len(magnetic) == 14400 and magnetic == reflect(magnetic, SIZE)
    return magnetic, {"boxes_union": len(ordinary), "origin_box": len(central),
                      "intersection": len(ordinary & central),
                      "new_origin_cells": len(central-ordinary)}


def integer_trace(live, newton, arb):
    """Rebuild every spatial deletion and parameter-box inheritance at 1024."""
    assert digest(newton["trace"]) == newton["trace_sha256"]
    assert len(newton["trace"]) == newton["proof_boxes"] == 1099
    assert newton["trace_parameter_scale"] == SCALE
    assert newton["base_tile_limit"] is None
    initial = newton["trace"][0][1]
    for (lo, hi), left, right in zip(initial, (-arb(9)/20, 12*arb(10).log()),
                                      (-arb(2)/5, 13*arb(10).log()), strict=True):
        assert arb(lo)/SCALE < left and right < arb(hi)/SCALE
    endpoints = {}
    gaps = []
    overhang = 0
    for tile, current, coarse, exclusions, narrowed in newton["trace"]:
        i, j, width = tile
        tile = tuple(tile)
        assert width in (16, 8, 4) and i % width == j % width == 0
        region = cells_in(tile)
        assert live & region
        if tile in endpoints:
            assert current == endpoints[tile]
        elif width == 16:
            assert current == initial
        else:
            parent_width = 2*width
            parent = (i//parent_width*parent_width, j//parent_width*parent_width, parent_width)
            assert current == endpoints[parent]
        for lo, hi in current:
            assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        if coarse:
            assert tuple(coarse[0]) == tile and not exclusions
        for cell, axis, gap in ([coarse] if coarse else exclusions):
            assert axis in (0, 1) and isinstance(gap, int) and gap > 0
            removed = cells_in(cell)
            assert removed <= region
            if not coarse:
                assert removed <= live and cell[2] in (1, 2)
            live -= removed
            gaps.append(gap)
        if live & region:
            assert narrowed and not coarse
            for (a, b), (lo, hi) in zip(narrowed, current, strict=True):
                assert a <= b and a <= hi and lo <= b
                overhang = max(overhang, lo-a, b-hi)
            endpoints[tile] = narrowed
        else:
            assert not narrowed
    records = newton["remaining"]
    assert digest(records) == newton["remaining_sha256"]
    residual = set()
    for cell, tile, bounds in records:
        i, j, width = cell
        assert width == 1 and tile[2] == 4 and (i,j) in cells_in(tile)
        assert bounds == endpoints[tuple(tile)] and (i,j) not in residual
        residual.add((i,j))
    assert residual == live
    return residual, min(gaps), overhang


def partition(baseline, refinement, newton, remainder, magnetic, arb):
    half = set(product(range(SIZE//2), range(SIZE)))
    base = baseline["cover"]
    assert base["size"] == SIZE
    candidates = from_list(base["representative_cells"])
    assert digest(sorted(candidates)) == base["representative_cells_sha256"]
    check_cells(candidates, SIZE, 12276, refinement["baseline_full_sha256"])
    magnets = magnetic & half
    assert not magnets & candidates
    first = half - magnets - candidates
    assert base["representative_counts"] == {"prior_magnetic": len(magnets), "gauge": len(first)}
    assert len(magnets) == 7200 and len(first) == 117734
    assert refinement["size"] == SIZE and refinement["baseline_full_cells"] == 12276
    assert refinement["global_remaining_full_cells"] == 12276
    assert newton["baseline_size"] == SIZE and newton["baseline_full_cells"] == 12076
    refined = from_list(refinement["remaining_representatives"])
    assert refined <= candidates
    check_cells(refined, SIZE, 12076, newton["baseline_full_cells_sha256"])
    assert refinement["remaining_full_sha256"] == newton["baseline_full_cells_sha256"]
    second = candidates - refined
    check_cells(second, SIZE, 200, refinement["excluded_full_sha256"])
    fine = set().union(*(cells_in((2*i, 2*j, 2)) for i, j in refined))
    residual, min_gap, overhang = integer_trace(fine.copy(), newton, arb)
    check_cells(residual, FINE, 718, newton["remaining_full_fine_sha256"])
    third = fine - residual
    check_cells(third, FINE, 47586, newton["excluded_full_fine_sha256"])
    assert remainder["candidate_sha256"] == INPUTS["newton"]
    assert remainder["dependencies_sha256"] == SOURCE_SHA
    assert remainder["upstream_script_sha256"] == SOURCES["ch39-free-torus-newton-cover.py"]
    assert remainder["input_full_cells_sha256"] == newton["remaining_full_fine_sha256"]
    assert remainder["angle_scale"] == FINE and remainder["parameter_scale"] == SCALE
    assert remainder["minimum_width"] == 4 and remainder["local_budget"] == 1024
    assert remainder["finish_individually"] and remainder["remaining_full_fine_cells"] == 0
    assert remainder["residual"] == [] and remainder["residual_sha256"] == digest([])
    fourth = from_list(remainder["excluded_representatives"])
    assert fourth == {(i,j,1) for i,j in residual}
    assert digest(sorted(fourth)) == remainder["excluded_representatives_sha256"]
    def expand(group):
        return set().union(*(cells_in((2*i,2*j,2)) for i,j in group))
    groups = [expand(magnets), expand(first), expand(second), third, residual]
    seen = set()
    for group in groups:
        assert not seen & group
        seen |= group
    assert seen == set(product(range(FINE//2), range(FINE)))
    counts = [2*len(group) for group in groups]
    assert counts == [57600, 941872, 800, 47586, 718]
    return {"magnetic_full_sha256": digest(sorted(magnetic)),
            "stage_counts_1024": counts,
            "stage_areas": [str(Fraction(n,FINE**2)) for n in counts],
            "stage_coordinate_sha256": [digest(sorted(full(g,FINE))) for g in groups],
            "trace_minimum_gap_ticks": min_gap,
            "outward_endpoint_overhang_ticks": overhang}


def gap_bounds(free, arb, acb, ctx):
    with ctx.workprec(128):
        # Same five-direction Fourier denominator as the public free Green inverse.
        roots = [acb(0,2*arb.pi()*j/13).exp() for j in range(13)]
        lower = arb(1)
        for k in product(range(13), repeat=4):
            z = [roots[j%13] for j in (*k,-sum(k))]
            sines = [v.imag for v in z]
            d = ((arb(61)/40-sum(v.real for v in z))**2
                 +sum(s*s for s in sines)-sum(sines)**2/5)
            lower = min(lower,d.lower())
        assert lower > (arb(7)/50)**2
        area = free["same"]["zero"]["area"]
        delta = Fraction(1,256)-Fraction(1,10**6)-Fraction(1036+80,area["SCALE"])
        assert delta == Fraction(11636529,4096000000)
        closed = area["closed"]
        edge_map, sites = closed["paths"]()
        assert len(sites) == 259 and len(edge_map) == 425
        address_slopes = [max(abs(p)+abs(q) for (_,tag),(p,q) in edge_map.items() if tag==j)
                          for j in range(5)]
        assert address_slopes == [3,3,2,2,5]
        # Each spin hop has norm <1. Both orientations and phase difference <=2
        # give ||V|| <= 20. The resolvent identity eliminates ||G^{-1}||.
        h, v = Fraction(50,7), 20
        def full_gap(schur):
            return 1/(h+h*h*(v+v*v/schur))
        return {"free_squared_gap_lower": lower.str(20),
                "schur_gap_lower": str(delta),
                "full_gap_lower": str(full_gap(delta)),
                "full_gap_lower_decimal": float(full_gap(delta)),
                "root_neighborhood_radius_radians": str(delta/60),
                "neighbor_schur_gap_lower": str(delta/2),
                "neighbor_full_gap_lower": str(full_gap(delta/2)),
                "neighbor_full_gap_lower_decimal": float(full_gap(delta/2))}


def catalogue(magnetic, arb, ctx):
    path = ROOT/"ch39-prime-two-zero-heights.u96be"
    raw = path.read_bytes()
    assert len(raw) == 72152*12
    assert sha256(raw).hexdigest() == "73b60f125cab28726957fdb45eafe704103079a85f743d65cabaab921b4951ef"
    with ctx.workprec(192):
        def theta(d):
            return (1-arb(d)/1734).acos()
        slopes = [SIZE*(theta(d)-theta(244))/(2*arb.pi()) for d in (724,804)]
        candidates = []
        ambiguous = 0
        examples = {}
        for n in range(1, 72153):
            code = int.from_bytes(raw[12*(n-1):12*n],"big")
            height = arb(code)/2**80+arb(0,arb(1)/2**81)
            axes = []
            for slope in slopes:
                t = slope*height
                # Include both closed grid cells at an exact integer endpoint.
                a = int(t.lower().ceil().unique_fmpz())-1
                b = int(t.upper().floor().unique_fmpz())
                axes.append({j % SIZE for j in range(a,b+1)})
            cells = set(product(*axes))
            if cells & magnetic:
                candidates.append(n)
                if cells - magnetic:
                    ambiguous += 1
            if n in (48067,48068):
                assert cells <= magnetic
                examples[str(n)] = sorted(cells)
        return {"table_count": 72152, "candidate_count": len(candidates),
                "boundary_ambiguous_count": ambiguous,
                "candidate_indices_sha256": digest(candidates),
                "candidate_indices": candidates, "positive_target_cells": examples}


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = ArgumentParser(description=__doc__)
    for name in INPUTS:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    reports = {name: read_input(name,getattr(args,name)) for name in INPUTS}
    free, up = fixed_sources()
    arb, acb, ctx = up["arb"], up["acb"], up["ctx"]
    ctx.prec, ctx.threads = 160, 1
    magnetic, overlap = magnetic_partition(free)
    report = partition(reports["baseline"],reports["refinement"],reports["newton"],
                       reports["remainder"],magnetic,arb)
    control = reports["positive_control"]["positive_control"]
    assert control["target"] == 48067 and control["reference"] == 35
    for box, image, left, right in zip(control["box"], control["image"],
                                      (-arb(9)/20, 12*arb(10).log()),
                                      (-arb(2)/5, 13*arb(10).log()), strict=True):
        lo, hi = map(arb, box)
        a, b = map(arb, image)
        assert left < lo < a < b < hi < right
    assert 0 < arb(control["contraction_upper"]) < 1
    report.update({"input_sha256": INPUTS, "source_sha256": SOURCES,
                   "dependency_sha256": SOURCE_SHA, "magnetic_union_512": len(magnetic),
                   "magnetic_union_area": str(Fraction(len(magnetic),SIZE**2)),
                   "magnetic_overlap_512": overlap,
                   "positive_control": control, "gap": gap_bounds(free,arb,acb,ctx),
                   "catalogue": catalogue(magnetic,arb,ctx)})
    print(json.dumps(report,sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    main()
