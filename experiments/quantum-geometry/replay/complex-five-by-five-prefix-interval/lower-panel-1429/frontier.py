"""Generate exact continuation ledgers using the unmodified canonical comparisons."""
from collections import Counter
from pathlib import Path
import sys

scratch = Path(__file__).resolve().parent
sys.path.insert(0, str(scratch))
import canonical as c
from canonical import Q, BRANCHES

def geometry(lo, hi, u):
    count = (1-c.A-c.A/u, 1+c.A-c.A/u)
    roots = c.roots(lo, hi, u)
    cap = roots[BRANCHES[0]][3]
    assert cap == roots[BRANCHES[1]][3] == Q(33, 200)
    budget = c.budget(lo)
    v = c.root_floor(budget/6) + Q(1,c.SCALE)
    assert 6*v*v > budget and min(count) > 0
    k = 1/(9*(3+2*v))
    packing = 2*(2+k)*u*cap + (2+k*(1+2*u))*cap**2 - budget - c.MARGIN
    assert packing > 0
    return roots, cap, count, packing

def phase_receipt(label, rho):
    phase = c.sharp_phase if label == "R380" else c.base_phase
    deficit = c.sharp_deficit if label == "R380" else c.base_deficit
    d = deficit(rho)
    n, ceiling, tiles = phase(rho)
    assert (2*n+1)*rho > 1 and 0 < d < Q(1,5) and ceiling < 0 < tiles
    assert c.phase_with_ratio(rho, d, n) == (ceiling, tiles)
    return label,rho,d,n,ceiling,tiles

def split_with_paths(box, bits):
    return [(child,bits+suffix) for child,suffix in zip(c.bisect_box(box), "01")]

def reconstruct(root, bits):
    box = root
    for bit in bits:
        box = c.bisect_box(box)[int(bit)]
    return box

def audit(lo, hi, u, branch, box):
    modes = (("direct",False,False), ("R375",True,False), ("R380",True,True))
    outcomes, comparisons = {}, {}
    for name, strengthened, sharpened in modes:
        rows = []
        outcomes[name] = c.band(lo,hi,u,strengthened=strengthened,sharpened=sharpened,
                                accepted={})[branch][1](*box)
        if strengthened:
            c.band(lo,hi,u,strengthened=True,sharpened=sharpened,audit=rows)[branch][1](*box)
        if rows:
            data = []
            for row in rows:
                left, rate, k, g = (row[field] for field in ("left","rate","k_aug","price"))
                assert 0 < g < c.OMEGA*row["edge"] and row["T"] > 2+3*row["edge"]
                ends = tuple(left+rate*z+2*k*(row["c_floor"]+row["w_floor"])
                             +k*g*(-4*c.A+lo+2*row["D"]-z)+row["full"]/3
                             for z in (box[0],row["top"]))
                assert min(ends) == row["new"]
                data.append((row["new"], ends, row))
            result, ends, row = max(data,key=lambda item:item[0])
            comparisons[name] = dict(candidates=len(rows), maximum_menu_reserve=result,
                                     endpoint_reserves=ends, best_row=row,
                                     phase=phase_receipt(name,row["rho"]))
    zl,zh,fl,fh = box
    signed = (1-c.A-hi-2*u+zl,1-c.A-lo-2*u+zh)
    return dict(closed_y=(lo,hi),mark=u,branch=branch,closed_zf=box,
                signed_R_minus_u=signed, outcomes=outcomes,comparisons=comparisons)

def geometry_faces(roots, boxes, cap, seam):
    result = {}
    for branch, (zl, zh, fl, fh) in roots.items():
        assert fl == 0 and fh == cap and zl <= seam[0] < seam[1] <= zh
        zero = [box for box in boxes[branch] if box[2] == 0]
        c.full_union([box[:2] for box in zero], zl, zh)
        moving = c.check_face(boxes[branch], *seam, cap)
        endpoints = []
        for z in seam:
            start, stop = (z, zh) if branch == "R >= u" else (zl, z)
            signs = (start-z,stop-z)
            assert (0 == signs[0] <= signs[1]) if branch == "R >= u" else (signs[0] <= signs[1] == 0)
            endpoints.append(dict(signed_R_minus_u=signs,
                                  full_branch=c.check_face(boxes[branch],start,stop,cap),
                                  equality=c.check_face(boxes[branch],z,z,cap)))
        result[branch] = dict(f_zero=len(zero), moving_seam=moving, endpoint_slices=endpoints)
    return result

def cover(lo, hi, u, max_depth, destination):
    roots, cap, count, packing = geometry(lo,hi,u)
    direct = c.band(lo,hi,u)
    accepted = {}
    sharp = c.band(lo,hi,u,strengthened=True,sharpened=True,accepted=accepted)
    assert roots == {br:row[0] for br,row in direct.items()} == {br:row[0] for br,row in sharp.items()}
    seam = tuple(2*u-(1-c.A-y) for y in (lo,hi))
    ledger, phases = [], {}
    boxes = {br:[] for br in BRANCHES}
    counts = {br:Counter() for br in BRANCHES}
    mixed_ends = {br:[] for br in BRANCHES}
    for branch in BRANCHES:
        stack = [(roots[branch],"")]
        while stack:
            box,bits = stack.pop()
            comparison = direct[branch][1](*box)
            label = "direct"
            if comparison is None:
                comparison = sharp[branch][1](*box)
                label = "R380"
            if comparison is None and len(bits) < max_depth:
                stack.extend(reversed(split_with_paths(box,bits)))
                continue
            if comparison is None:
                assert reconstruct(roots[branch],bits) == box
                control = audit(lo,hi,u,branch,box)
                assert all(out is None for out in control["outcomes"].values())
                assert all(row["maximum_menu_reserve"] < 0 for row in control["comparisons"].values())
                control.update(path_bits=bits,depth=len(bits),earlier_leaves=len(ledger),
                               root=roots[branch],count_reserves=count,packing_reserve=packing,
                               moving_seam_z=seam)
                destination.write_bytes(c.encode(dict(control=control)))
                print("open",lo,hi,u,branch,len(ledger),bits,flush=True)
                return
            tag,reserve,gap,rho = comparison
            assert (tag == "empty" and reserve is None) or reserve > 0
            assert gap is None or gap > 0
            if rho is not None:
                erased = min(u,1-c.A-hi-u+box[0]-box[3])
                assert 0 < rho <= erased < rho+Q(1,c.GRID) and (rho*c.GRID).denominator == 1
                if (label,rho) not in phases:
                    phases[label,rho] = phase_receipt(label,rho)
            extra = None
            if tag == "mixed_exchange":
                extra = c.mixed_terms(accepted.pop((branch,box)),box,reserve,lo,rho)
                mixed_ends[branch].append(extra["reserves"])
            ledger.append((branch,box,bits,label,comparison,extra))
            counts[branch][tag] += 1
            boxes[branch].append(box)
            if len(ledger)%512 == 0:
                print("leaves",lo,hi,u,branch,len(ledger),flush=True)
        print("branch closed",lo,hi,u,branch,len(boxes[branch]),flush=True)
    assert not accepted
    # Independently reconstruct the chronological complete partition.
    stack = [(roots[br],"",br) for br in reversed(BRANCHES)]
    for br,box,bits,*_ in ledger:
        while len(stack[-1][1]) < len(bits):
            parent,path,parent_branch = stack.pop()
            stack.extend((child,child_path,parent_branch)
                         for child,child_path in reversed(split_with_paths(parent,path)))
        assert stack.pop() == (box,bits,br)
    assert not stack
    faces = geometry_faces(roots,boxes,cap,seam)
    phase_rows = list(phases.values())
    summary = dict(closed_y=(lo,hi),mark=u,roots=roots,cutoff=cap,count_reserves=count,packing_reserve=packing,
                   moving_seam_z=seam,faces=faces,terminal_counts=counts,terminal_leaves=len(ledger),
                   maximum_depth=max(len(row[2]) for row in ledger),
                   minimum_reserve=min(row[4][1] for row in ledger if row[4][1] is not None),
                   minimum_signed_squared_gap=min(row[4][2] for row in ledger if row[4][2] is not None),
                   mixed_endpoint_minima={br:tuple(map(min,zip(*rows))) for br,rows in mixed_ends.items()},
                   phase_rows=len(phases),phase_tiles=sum(row[-1] for row in phase_rows),
                   ledger_sha256=c.digest(ledger),phase_sha256=c.digest(phase_rows))
    destination.write_bytes(c.encode(dict(summary=summary,ledger=ledger,phases=phase_rows)))
    print("closed",lo,hi,u,len(ledger),summary["maximum_depth"],flush=True)
