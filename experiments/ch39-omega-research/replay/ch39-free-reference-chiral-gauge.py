"""Closed torus cover for twelve target towers and one free reference tower."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

if not __debug__:
    raise RuntimeError("Replay requires Python assertions")

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, ctx, fmpq

ROOT = Path(__file__).resolve().parent
same = run_path(str(ROOT / "ch39-self-reference-global-joint.py"))
gauge, tower, flow, square = (same[k] for k in ("gauge", "tower", "flow", "square"))
fourier = gauge["area"]["determinant_grid"]
CHARGES = (1, -4, 6, 2, -3)
CORNERS = tuple(product((0, 1), repeat=2))
# Integer covectors in the coordinates (A1-A2,A3-A2).
DIRECTIONS = ((115, 218), (1, 0), (0, 1), (1, -1), (1, -2),
              (1, 1), (1, 2), (2, 3), (2, 5), (1, 3))
ROWS = tuple((a, -a-b, b) for a, b in DIRECTIONS)
BASELINE = "bf85cb121c42f3b088cb2ead14bde5ebe00a6fc1"


def hull(values):
    values = tuple(values)
    return min(a.lower() for a in values).union(max(a.upper() for a in values))


class SpectralProjection:
    """Enclose half the weighted continuous log determinants on closed cells."""
    def __init__(self, model, bands, size, weights):
        self.size = size
        self.weights = weights
        self.surfaces = []
        self.floors = []
        self.losses = []
        with patch.dict(fourier.__globals__, {"N": size}):
            for q in CHARGES:
                fixed, moving = tower["fixed_and_moving"](model, q)
                self.surfaces.append(fourier(fixed, moving, q, arb(0)))
                self.floors.append(sum(lo.log() for lo, _ in bands[q]).exp().lower())
                self.losses.append(sum((arb("1.001")+arb(".00007")/lo).log()
                                       for lo, _ in bands[q]).upper())

    @cache
    def vertex(self, i, j):
        return tuple(grid[i,j].real.log() for grid, _ in self.surfaces)

    def cell(self, i, j, width):
        n = self.size
        vertices = [self.vertex((i+a*width)%n, (j+b*width)%n)
                    for a,b in CORNERS]
        independent, errors = [], []
        half = arb.pi()*width/n
        for values, (_, curvature), floor, loss in zip(
                zip(*vertices), self.surfaces, self.floors, self.losses, strict=True):
            least = min(v.lower() for v in values)
            greatest = max(v.upper() for v in values)
            low, high = least.exp().lower(), greatest.exp().upper()
            eps = (curvature*half**2).upper()
            det_floor = max(floor, (low-eps).lower())
            independent.append(det_floor.log().union((high+eps).log()) + (-loss).union(0))
            small = max((1-eps/low).lower(), (floor/high).lower())
            large = (1+eps/low).log()+(high/low).log()**2/8
            errors.append((small.log()-loss).union(large))
        return tuple(
            (hull(flow["dot"](w, corner) for corner in vertices)+flow["dot"](w, errors))
            .intersection(flow["dot"](w, independent))/2 for w in self.weights
        )


def free_support(reference):
    lows, highs = [None]*len(ROWS), [None]*len(ROWS)
    n = reference.size
    # Simultaneous angle reversal preserves each charged spectrum.
    for i,j in product(range(n//2), range(n)):
        for k, score in enumerate(reference.cell(i,j,1)):
            a,b = score.lower(),score.upper()
            lows[k] = a if lows[k] is None else min(a,lows[k])
            highs[k] = b if highs[k] is None else max(b,highs[k])
    return tuple(a.union(b) for a,b in zip(lows,highs,strict=True))


def make_tables(reference_bands, target_bands):
    tables = []
    scale = arb(32).log()
    for q in CHARGES:
        ref = [lo.union(hi).log()/2-scale for lo,hi in reference_bands[q]]
        target = [lo.union(hi).log()/2-scale for lo,hi in target_bands[q]]
        assert len(ref) == len(target) == 9
        tables.append(ref+12*target)
    return tables


def parameter_offsets(tables, specs, parts, steps):
    """Enclose the part of each gauge projection outside the spectral products."""
    dot, pi = flow["dot"], flow["pi"]
    endpoints = [(12+arb(j)/parts)*arb(10).log() for j in range(parts+1)]
    prefix = gauge["prefix"]
    with patch.dict(prefix.__globals__, {"rows":ROWS}):
        prefixes = [prefix(a,b,specs) for a,b in zip(endpoints,endpoints[1:])]
    assert all(len(row) == len(ROWS) for row in prefixes)
    boxes = []
    for i,j in product(range(parts),repeat=2):
        w = (-arb(9)/20+arb(i)/20/parts).union(-arb(9)/20+arb(i+1)/20/parts)
        length = endpoints[j].union(endpoints[j+1])
        shifts = flow["mass_shifts"](w)
        high = square["charged"]["high"]
        for table, shift in zip(tables,shifts,strict=True):
            assert len(table) == 117 and high+shift > 0
            assert all(-8 < d+shift < 0 for d in table)
        samples = []
        flow["evolve"]((tables[0],high),w,length,False,steps,
                       heavy_span=8,species_light=tables,split_down=True,
                       observe_heavy=lambda counts,g: samples.append((counts,g)))
        assert len(samples) == steps
        offsets = []
        for h,(row,(sm,vecs,weights)) in enumerate(zip(ROWS,specs,strict=True)):
            integrated = arb(0)
            for counts,g in samples:
                diff = [a-b for a,b in zip(g,gauge["probe"],strict=True)]
                separate = sum(n*dot(v,diff) for n,v in zip(counts,vecs,strict=True))
                combined = dot([sum(n*c for n,c in zip(counts,col,strict=True))
                                for col in zip(*vecs)],diff)
                integrated += dot(sm,g)+separate.intersection(combined)
            wm = w.mid()
            derivative = (weights[1]*5/(1+5*w)-weights[2]*5/(1-5*w)
                          +weights[3]*(-1/(1-w)-4/(1+4*w)))
            shift = dot(weights,flow["mass_shifts"](wm))+derivative*(w-wm)
            base = dot(row,flow["source"])-dot(row,flow["sm"]["BETA"])*length/(2*pi)
            base += 117*(shift-arb(32).log()*sum(weights))
            offsets.append(base+prefixes[j][h]-integrated/(steps*pi**2))
        boxes.append(offsets)
    return boxes


def gauge_windows(offsets, reference):
    # For each of the parameter boxes, all roots have projected 12 S(x)
    # in the intersection of the strips for -C - S(y).
    return [tuple((-a-b)/12 for a,b in zip(box,reference,strict=True)) for box in offsets]


def possible(scores, windows):
    return any(all(a.overlaps(b) for a,b in zip(scores,row,strict=True)) for row in windows)


def cover(target, windows):
    n = target.size
    stack = [(0,0,n//2), (0,n//2,n//2)]
    magnetic = same["magnetic_cover"](n)
    # A summed-area table checks whether every finest cell is in the prior cover.
    sums = [[0]*(n+1) for _ in range(n//2+1)]
    for i in range(n//2):
        row_count = 0
        for j in range(n):
            row_count += (i,j) in magnetic
            sums[i+1][j+1] = row_count+sums[i][j+1]
    tally = Counter()
    undecided = []
    while stack:
        i,j,width = stack.pop()
        if sums[i+width][j+width]-sums[i][j+width]-sums[i+width][j]+sums[i][j] == width**2:
            tally["prior_magnetic"] += width**2
            continue
        if not possible(target.cell(i,j,width),windows):
            tally["gauge"] += width**2
            continue
        if width > 1:
            half = width//2
            stack.extend((i+a*half,j+b*half,half) for a,b in CORNERS)
        else:
            undecided.append((i,j))
    assert sum(tally.values())+len(undecided) == n*n//2
    return sorted(undecided), dict(tally)


def fifth_box(model, bands):
    """Verify a new closed part of the +3 region and exclude every reference angle."""
    original = run_path(str(ROOT / "ch39-fifth-root-index-torus.py"))
    closed = original["closed"]
    with ctx.workprec(128):
        edges,sites = closed["paths"]()
        roots = original["powers"](original["primitive13"](),13)
        g5,coeff = original["spin_coefficients"]()
        green = original["green_compression"](sites,roots,g5,coeff)
        base,error = original["inverse_certificate"](green)
        free,free_gap = closed["prior"]["inertia_gap"](base)
        assert free == [518,518] and free_gap > error
        q5 = acb((arb(5).sqrt()-1)/4, ((5+arb(5).sqrt())/8).sqrt())
        steps = closed["STEPS"]
        slopes = [max(abs(p)+abs(q) for (_,tag),(p,q) in edges.items() if tag == i)
                  for i in range(len(steps))]
        assert slopes == [3,3,2,2,5]
        offset = {x:4*i for i,x in enumerate(sites)}
        mat = original["defect"](base,edges,offset,coeff,original["powers"](q5,5),1,1)
        counts,gap = closed["prior"]["inertia_gap"](mat)
        assert counts == [521,515]
        # Offset and radius are exact radians. The entire box lies within 3e-5 of the base.
        shift,radius = arb(fmpq(1,50000)), arb(fmpq(1,100000))
        margin = gap-error-2*sum(slopes)*(shift+radius)
        assert margin > arb(".00009999")
        center = (2*arb.pi()/5+shift,2*arb.pi()/5)
        assert all(1 < a-radius and a+radius < arb(3)/2 for a in center)
        old = run_path(str(ROOT / "ch39-self-reference-gauge-index-reference-stability.py"))
        for label,width in old["INDEX_THREE"]:
            phase = old["phases_at"](model,label)
            angles = [phase[k].arg() for k in square["keys"]]
            for sign in (-1,1):
                assert any(abs((acb(0,a-sign*b)).exp().arg()) > radius+arb(width)
                           for a,b in zip(center,angles,strict=True))
        degrees = [0]*19
        for a,b,d,_ in model["edges"]:
            if d in square["keys"]:
                degrees[a] += 1
                degrees[b] += 1
        phases = {k:acb(0,a).exp() for k,a in zip(square["keys"],center,strict=True)}
        target = {q:[(e.lower(),e.upper()) for e in square["squared_levels"](
                          model,phases,radius,degrees,q)] for q in CHARGES}
        classification = old["decade"]["classify"](make_tables(bands,target),None)
        assert classification == (1,0)
        result = {"shift":"1/50000","half_width":"1/100000",
                  "inertia":counts,"margin_lower":margin.lower().str(12),
                  "whole_window_classification":classification}
    print("new net-three box",json.dumps(result),flush=True)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--size",type=int,choices=(256,512),default=512)
    parser.add_argument("--part",choices=("all","cover","box"),default="all")
    parser.add_argument("--cells",action="store_true",help="Print the complete representative cell list")
    args = parser.parse_args()
    model = same["load_model"]()
    assert tuple(gauge["charges"]) == CHARGES
    bands = tower["rank_bounds"](model)
    result = {"baseline":BASELINE}
    if args.part in ("cover","all"):
        specs = [gauge["projection"](row) for row in ROWS]
        weights = tuple(spec[2] for spec in specs)
        ref = SpectralProjection(model,bands,256,weights)
        ref_bound = free_support(ref)
        print("full reference projection strip endpoints",
              [(v.lower().str(12),v.upper().str(12)) for v in ref_bound],flush=True)
        offsets = parameter_offsets(make_tables(bands,bands),specs,8,256)
        windows = gauge_windows(offsets,ref_bound)
        target = SpectralProjection(model,bands,args.size,weights)
        cells, tally = cover(target,windows)
        result["cover"] = {
            "size":args.size,"full_undecided":2*len(cells),"representative_counts":tally,
            "area_upper":str(Fraction(2*len(cells),args.size**2)),
            "representative_cells_sha256":sha256(
                json.dumps(cells,separators=(",",":")).encode()).hexdigest(),
            "representative_cells_by_quadrant":sorted(Counter(
                (i//(args.size//4),j//(args.size//4)) for i,j in cells).items()),
        }
        print("closed cover",json.dumps(result["cover"]),flush=True)
        if args.cells:
            result["cover"]["representative_cells"] = cells
    if args.part in ("box","all"):
        result["new_box"] = fifth_box(model,bands)
    print(json.dumps(result,sort_keys=True),flush=True)


if __name__ == "__main__":
    main()
