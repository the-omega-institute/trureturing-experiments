"""Replay terminal outcomes and independently check closed coverage."""
from collections import Counter
from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from frontier import c, Q, BRANCHES, geometry, phase_receipt

def min_present(values):
    return min(value for value in values if value is not None)

def replay_closed(receipt):
    summary = receipt["summary"]
    assert all(len(summary["faces"][branch]["endpoint_slices"]) == 2 for branch in BRANCHES)
    lo,hi = map(Q,summary["closed_y"])
    u = Q(summary["mark"])
    roots,cap,count,packing = geometry(lo,hi,u)
    expected = dict(roots=roots,cutoff=cap,count_reserves=count,packing_reserve=packing)
    assert json.loads(c.encode(expected)) == {key:summary[key] for key in expected}
    accept = {}
    compare = {
        "direct":c.band(lo,hi,u),
        "R380":c.band(lo,hi,u,strengthened=True,sharpened=True,accepted=accept),
    }
    assert all(roots == {br:row[0] for br,row in plan.items()} for plan in compare.values())
    saved = receipt["ledger"]
    phase_rows, counts, boxes, mixed = {}, {br:Counter() for br in BRANCHES}, {}, {}
    cursor = 0
    for branch,root in roots.items():
        boxes[branch], mixed[branch] = [], []
        def visit(box, bits):
            nonlocal cursor
            br,coords,path,label,out,extra = saved[cursor]
            assert br == branch and path.startswith(bits)
            if path != bits:
                left,right = c.bisect_box(box)
                visit(left,bits+"0")
                visit(right,bits+"1")
                return
            assert tuple(map(Q,coords)) == box
            actual = compare[label][branch][1](*box)
            assert actual is not None and json.loads(c.encode(actual)) == out
            tag,reserve,gap,rho = actual
            assert (tag == "empty" and reserve is None) or reserve > 0
            assert gap is None or gap > 0
            if rho is not None:
                assert rho == c.grid_floor(min(u,1-c.A-hi-u+box[0]-box[3])) > 0
                if (label,rho) not in phase_rows:
                    phase_rows[label,rho] = phase_receipt(label,rho)
            if tag == "mixed_exchange":
                actual_extra = c.mixed_terms(accept.pop((branch,box)),box,reserve,lo,rho)
                assert json.loads(c.encode(actual_extra)) == extra
                mixed[branch].append(actual_extra["reserves"])
            else:
                assert extra is None
            counts[branch][tag] += 1
            boxes[branch].append(box)
            cursor += 1
        visit(root,"")
    assert cursor == len(saved) == summary["terminal_leaves"] and not accept
    assert counts == summary["terminal_counts"]
    assert c.digest(saved) == summary["ledger_sha256"]
    assert max(len(row[2]) for row in saved) == summary["maximum_depth"]
    assert min_present(Q(row[4][1]) if row[4][1] is not None else None for row in saved) == Q(summary["minimum_reserve"])
    assert min_present(Q(row[4][2]) if row[4][2] is not None else None for row in saved) == Q(summary["minimum_signed_squared_gap"])
    assert json.loads(c.encode({br:tuple(map(min,zip(*ends))) for br,ends in mixed.items()})) == summary["mixed_endpoint_minima"]
    phases = list(phase_rows.values())
    assert json.loads(c.encode(phases)) == receipt["phases"]
    assert c.digest(phases) == summary["phase_sha256"]
    assert len(phases) == summary["phase_rows"] and sum(row[-1] for row in phases) == summary["phase_tiles"]
    seam = tuple(2*u-(1-c.A-y) for y in (lo,hi))
    assert tuple(map(Q,summary["moving_seam_z"])) == seam
    for branch, (zl,zh,fl,fh) in roots.items():
        assert fl == 0 and fh == cap and zl <= seam[0] < seam[1] <= zh
        face = summary["faces"][branch]
        zero_boxes = [rect[:2] for rect in boxes[branch] if rect[2] == 0]
        assert len(zero_boxes) == face["f_zero"]
        c.full_union(zero_boxes,zl,zh)
        assert list(c.check_face(boxes[branch],*seam,cap)) == face["moving_seam"]
        for z,entry in zip(seam,face["endpoint_slices"]):
            a,b = (z,zh) if branch == "R >= u" else (zl,z)
            assert (a-z,b-z) == tuple(map(Q,entry["signed_R_minus_u"]))
            assert list(c.check_face(boxes[branch],a,b,cap)) == entry["full_branch"]
            assert list(c.check_face(boxes[branch],z,z,cap)) == entry["equality"]
