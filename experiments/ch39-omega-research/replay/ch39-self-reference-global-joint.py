"""Cover the original closed gauge window with thirteen copies of the target spectrum."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import json

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
residual = run_path(str(ROOT / "ch39-unit-joint-residual-exclusion.py"))
area, gauge, tower = (residual[k] for k in ("area", "gauge", "tower"))
flow, square = gauge["flow"], gauge["square"]
charges, dot, pi = gauge["charges"], gauge["dot"], gauge["pi"]
zero = run_path(str(ROOT / "ch39-unit-gauge-root-index-range-zero.py"))
COPIES, LEVELS = 13, 9
THRESHOLDS = COPIES * LEVELS
CORNERS = tuple(product(range(2), repeat=2))


def load_model():
    native = square["equal"]["native"]
    ctx.prec = 384
    native["refresh_geometry"]()
    model = native["six"]["spectrum"].__globals__["finite"]["pencil"].__globals__["model"]
    ctx.prec = 160
    return model


def thresholds(bands, cut):
    assert charges == (1, -4, 6, 2, -3)
    assert len(flow["species"]) == len(bands) == len(charges)
    tables = []
    for q in charges:
        row = []
        assert len(bands[q]) == LEVELS
        for rank, (lo, hi) in enumerate(bands[q]):
            lo = max(lo, cut) if rank == 0 else lo
            assert 0 < lo <= hi < 20000
            row.append(lo.union(hi).log()/2 - arb(32).log())
        table = row * COPIES
        assert len(table) == THRESHOLDS == 117
        assert all(table[tower*LEVELS+rank] is row[rank]
                   for tower, rank in product(range(COPIES), range(LEVELS)))
        # Check each rank's 13 contributions to the exact compensated identity.
        for rank, value in enumerate(row):
            direct = sum(table[tower*LEVELS+rank] for tower in range(COPIES))
            energy_log = 2*(value+arb(32).log())
            assert direct.overlaps(arb(13)/2*energy_log-13*arb(32).log())
        tables.append(table)
    return tables


def audit_projection():
    expected_b = ("-90 67 23 44 -44", "-7/15 4/15 1/5 1/15 -1/15",
                  "-1/6 1/6 0 1/6 -1/6", "-3/10 1/10 1/5 -1/10 1/10",
                  "-2/15 -1/15 1/5 -4/15 4/15")
    expected_b2 = ("-183/25", "-76/375", "11/150", "-69/250", "-131/375")
    cast = flow["q"]
    assert len(gauge["rows"]) == len(expected_b) == len(expected_b2)
    for row, values, total in zip(gauge["rows"],expected_b,expected_b2):
        assert sum(row) == 0
        projected = [dot(row,b) for b,_ in flow["species"]]
        assert all(value.overlaps(cast(exact)) for value,exact in zip(projected,values.split(),strict=True))
        _, vectors, weights = gauge["projection"](row)
        assert sum(dot(v,gauge["probe"]) for v in vectors).overlaps(cast(total))
        assert sum(weights).overlaps(cast(total)/(8*pi**2))


def parameters(model, bands, cuts, parts, steps):
    specs = [gauge["projection"](row) for row in gauge["rows"]]
    endpoints = [(12+arb(i)/parts)*arb(10).log() for i in range(parts+1)]
    prefixes = [gauge["prefix"](a,b,specs) for a,b in zip(endpoints,endpoints[1:])]
    constants = []
    for cut in cuts:
        tables = thresholds(bands, cut)
        boxes = []
        for i,j in product(range(parts), repeat=2):
            w = (-arb(9)/20+arb(i)/20/parts).union(-arb(9)/20+arb(i+1)/20/parts)
            length = endpoints[j].union(endpoints[j+1])
            shifts = flow["mass_shifts"](w)
            high = square["charged"]["high"]
            for table, shift in zip(tables, shifts):
                assert high+shift > 0
                assert all(-8 < value+shift < 0 for value in table)
            observed = []
            flow["evolve"]((tables[0],high),w,length,False,steps,
                           heavy_span=8,species_light=tables,split_down=True,
                           observe_heavy=lambda counts,g: observed.append((counts,g)))
            assert len(observed) == steps
            offsets = []
            for h,(row,(sm,vecs,weight)) in enumerate(zip(gauge["rows"],specs)):
                integrated = arb(0)
                for counts,g in observed:
                    diff = [a-b for a,b in zip(g,gauge["probe"])]
                    separate = sum(n*dot(v,diff) for n,v in zip(counts,vecs))
                    combined = dot([sum(n*c for n,c in zip(counts,col)) for col in zip(*vecs)],diff)
                    integrated += dot(sm,g)+separate.intersection(combined)
                wm = w.mid()
                derivative = weight[1]*5/(1+5*w)-weight[2]*5/(1-5*w)
                derivative += weight[3]*(-1/(1-w)-4/(1+4*w))
                shift = dot(weight,flow["mass_shifts"](wm))+derivative*(w-wm)
                base = dot(row,flow["source"])-dot(row,flow["sm"]["BETA"])*length/(2*pi)
                base += THRESHOLDS * (shift-arb(32).log()*sum(weight))
                offsets.append(base+prefixes[j][h]-integrated/(steps*pi**2))
            boxes.append(offsets)
        constants.append(boxes)
    # The original candidate function multiplies by 6. Scale its spectral weights
    # by 13/12 so its correlated spectral-product interval has coefficient 13/2.
    weights = [[arb(13)/12*c for c in spec[2]] for spec in specs]
    return model,bands,None,constants,weights


def candidates(size, cells, model, bands, cuts, parts, prepared=None):
    with patch.dict(gauge, {"cuts":cuts}):
        return residual["candidates"](size, cells, prepared or parameters(model,bands,cuts,parts,256))


def opposite(i, j, size):
    return size-1-i, size-1-j


def magnetic_cover(size):
    assert size % 256 == 0
    scale = size//256
    cells = set()
    for i,j,w in zero["covering"]() + [(-6,-6,12)]:
        for a,b in product(range(i*scale,(i+w)*scale),range(j*scale,(j+w)*scale)):
            a,b = a % size,b % size
            cells.update(((a,b),opposite(a,b,size)))
    return cells


def report(stages, size, cells, name):
    count = 2*len(cells)
    assert all(0 <= i < size//2 and 0 <= j < size for i,j in cells)
    fraction = Fraction(count,size**2)
    stages.append({"stage":name,"size":size,"representative_count":len(cells),
                   "full_count":count,"normalized_area_upper":str(fraction)})
    print(name, "grid",size,"representatives",len(cells),"full",count,
          "area upper",fraction,flush=True)


def fine_gauge(model, bands, cells):
    # Retain the original sparse Fourier-vertex evaluation and local spectral
    # grid, replacing the fixed-reference constants and weights.
    def compensated(_reference, local):
        return parameters(model,local,(arb(0),),8,1024)[3:]

    with patch.dict(gauge, {"compensated_boxes":compensated}):
        return residual["fine_projection"]((model,bands,None,None,None),cells)


def cover():
    stages = []
    model = load_model()
    audit_projection()
    bands = tower["rank_bounds"](model)
    cuts = gauge["cuts"]
    size = 128
    global_parameters = parameters(model,bands,cuts,4,256)
    cells = candidates(size,product(range(size//2),range(size)),model,bands,cuts,4,prepared=global_parameters)
    report(stages,size,cells,"global coarse gauge")
    size *= 2
    cells = {(2*i+a,2*j+b) for i,j in cells for a,b in CORNERS}
    cells -= magnetic_cover(size)
    report(stages,size,cells,"existing zero boxes removed")
    cells = candidates(size,cells,model,bands,cuts,4,prepared=global_parameters)
    report(stages,size,cells,"global fine gauge")
    zero_cut = (arb(0),)
    if cells:
        local = residual["spectral_ranges"](model,cells,bands)
        cells = candidates(size,cells,model,local,zero_cut,8)
        report(stages,size,cells,"local spectra")
    groups = {}
    for i,j in sorted(cells):
        groups.setdefault(((i+16)//32,(j+16)//32),set()).add((i,j))
    survivors = set()
    for key, group in groups.items():
        local = residual["spectral_ranges"](model,group,bands,divisions=2)
        surviving = candidates(size,group,model,local,zero_cut,8)
        survivors.update(surviving)
        print("local group",key,len(group),len(surviving),flush=True)
    report(stages,size,survivors,"local groups")
    fine_groups = {}
    for i,j in sorted(survivors):
        fine_groups.setdefault((i//8,j//8),set()).add((i,j))
    final = set()
    group_counts = []
    for key, group in fine_groups.items():
        children = {(2*i+a,2*j+b) for i,j in group for a,b in CORNERS}
        remaining = fine_gauge(model,bands,group)
        assert remaining <= children
        final.update(remaining)
        group_counts.append({"tile":list(key),"input_representatives":len(children),
                             "remaining_representatives":len(remaining)})
        print("fine gauge group",key,len(children),len(remaining),flush=True)
    assert sum(group["input_representatives"] for group in group_counts) == 4*len(survivors)
    report(stages,2*size,final,"final sparse gauge")
    return {"size":2*size,"representative_cells":sorted(final),
            "normalized_area_upper":stages[-1]["normalized_area_upper"],
            "stages":stages,"fine_parent_size":size,
            "fine_parent_representatives":sorted(survivors),"fine_groups":group_counts}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = cover()
    print(json.dumps(payload,separators=(",",":")),flush=True)
    if args.output:
        args.output.write_text(json.dumps(payload,indent=2)+"\n",encoding="utf-8")
    assert not payload["representative_cells"], "The joint cover still contains undecided cells"
