"""Independent rational checks of the projected roots and their closed faces."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod

A, U, DEBIT = Q(71, 500), Q(65441, 200000), Q(1, 100000)
SMALL, LARGE = 'R <= u', 'R >= u'


def budget(y):
    return 25*((4*A)**2-y*y)/24


def baseline(squares, k):
    return (sum(squares)-2)**2+2-sum(x*x for x in squares)+k*sum(
        prod(term) for term in combinations(squares, 4))


def root_bounds(lo, hi):
    B = budget(lo)
    scale = 10**12
    n = isqrt((B*scale**2/6)//1)
    v = Q(n+1, scale)
    assert Q(n, scale)**2 <= B/6 < v*v < Q(1,16)
    k = 1/(9*(3+2*v))
    P, J, G = (2+k)*U, 2+k*(1+2*U), 5*k*U
    cutoff = next(Q(i,1000) for i in range(100,201) if
                  2*P*Q(i,1000)+J*Q(i,1000)**2 > B+DEBIT)
    rmax = B/P
    r = 1-A-hi-U
    assert 0 < cutoff < min(U,r,Q(1,3)) and 2*cutoff < rmax < 1

    def cap(rate, extra):
        vertex = Q(12,25)*(rate+extra)
        points = [lo, hi] + ([vertex] if lo < vertex < hi else [])
        minimum = min(rate*(1-A-y-U)+extra*(1-A-y)-budget(y) for y in points)
        return (DEBIT-minimum)/rate

    small_cap = min(U-r,rmax-r,cap(P+G*(1+(1-A-hi)/(2*U)),Q(0)))
    large_cap = min(rmax-r,cap(P+G,G/2))
    left = lambda R: baseline((1,1+R-2*cutoff,cutoff,cutoff,U),k)
    right = lambda R: baseline((1,1,R-cutoff,cutoff,U),k)
    pivot = 2*cutoff
    slope_l = (left(pivot)-left(3*cutoff-1))/(1-cutoff)
    slope_r = (right(rmax)-right(pivot))/(rmax-pivot)
    assert slope_l == 2*(U+2*cutoff-1)+k*(cutoff**2*(1+U)+2*U*cutoff) < 0
    assert slope_r == P+J*cutoff > 0
    assert left(pivot) == right(pivot) == 2*P*cutoff+J*cutoff**2
    def deficit_cap_reserve(d):
        vertex = min(hi,max(lo,Q(12,25)*(P-2*d)))
        R0 = 1-A-vertex-U
        return P*R0+2*d*(1-R0-d)-budget(vertex)-DEBIT

    deficit_cap = next(d for i in range(50,101) for d in (Q(i,1000),)
                       if rmax+2*d < 1 and P > 2*d and deficit_cap_reserve(d) > 0)
    assert 1-deficit_cap > U
    packing = dict(reserve=left(pivot)-B-DEBIT, fixed_f_R_slopes=(slope_l,slope_r), pivot=pivot,
                   top_pair_deficit_cap=deficit_cap,
                   top_pair_guard_reserve=deficit_cap_reserve(deficit_cap))
    assert packing['reserve'] > 0
    return {SMALL:(Q(0),small_cap,Q(0),cutoff),LARGE:(seam(lo),large_cap,Q(0),cutoff)},packing


def seam(y):
    return y+2*U+A-1


def split(box):
    spans = (2*(box[1]-box[0]),box[3]-box[2])
    axis = 0 if spans[0] >= spans[1] else 2
    mid = (box[axis]+box[axis+1])/2
    return (box[:axis+1]+(mid,)+box[axis+2:], box[:axis]+(mid,)+box[axis+1:])


def verify_tree(root, ledger):
    nodes = {path: tuple(map(Q,row[0])) for path,row in ledger.items()}
    assert nodes and all(set(path) <= {'0','1'} and len(path) <= 28 for path in nodes)
    prefixes = {path[:i] for path in nodes for i in range(len(path))}
    seen = set()
    stack = [('',root)]
    while stack:
        path, box = stack.pop()
        if path in nodes:
            assert nodes[path] == box and path not in prefixes, (path,box)
            seen.add(path)
        else:
            assert path in prefixes, (path,box)
            stack.extend((path+bit,child) for bit,child in zip('01',split(box),strict=True))
    assert seen == nodes.keys()
    return list(nodes.values())


def union(intervals, lo, hi):
    edge = lo
    intervals = sorted(intervals)
    assert intervals and intervals[0][0] == lo
    for a,b in intervals:
        assert lo <= a <= b <= hi and a <= edge, (a,b,edge)
        edge = max(edge,b)
    assert edge == hi


def strip(boxes, left, right, cutoff):
    assert left <= right
    cuts = sorted({left,right} | {z for a,b,_,_ in boxes for z in (a,b) if left <= z <= right})
    for z in cuts+[(a+b)/2 for a,b in zip(cuts,cuts[1:])]:
        union([(c,d) for a,b,c,d in boxes if a <= z <= b],Q(0),cutoff)
    return len(cuts)


def signed_face(boxes, root, branch, y, seam_sign=1):
    a,b,_,cutoff = root
    zstar = seam_sign*seam(y)
    lo,hi = (a,zstar) if branch == SMALL else (zstar,b)
    assert a <= lo <= hi <= b
    R = lambda z: 1-A-y-U+z
    assert R(zstar) == U
    interval = (R(lo)-U,R(hi)-U)
    if branch == SMALL:
        assert interval[0] < 0 == interval[1]
    else:
        assert interval[0] == 0 < interval[1]
    face = dict(z=(lo,hi),R_minus_u=interval,sweep=strip(boxes,lo,hi,cutoff),
                equality=strip(boxes,zstar,zstar,cutoff))
    if branch == LARGE:
        f_end = min(cutoff,b-zstar)
        intervals = [(max(Q(0),z0-zstar,f0),min(f_end,z1-zstar,f1)) for z0,z1,f0,f1 in boxes]
        intervals = [(p,q) for p,q in intervals if p <= q]
        union(intervals,Q(0),f_end)
        f = f_end/2
        eps = f/2
        z = zstar+f
        assert zstar < z-eps < z < z+eps < b
        assert R(z-eps)-f == U-eps and R(z)-f == U and R(z+eps)-f == U+eps
        face.update(erasure_line_f=(0,f_end),erasure_line_intervals=len(intervals),
                    uncapped_R_minus_f_at_transverse_probes=(U-eps,U,U+eps),
                    erased_floor_at_transverse_probes=(U-eps,U,U))
    else:
        f = cutoff/2
        assert min(U,R(zstar)-f) == R(zstar)-f == U-f
        face.update(erased_floor_at_equal_R_and_positive_f=U-f)
    return face


def audit(panel, controls=False):
    summary = panel['summary']
    lo,hi = map(Q,summary['closed_y'])
    assert 0 < lo < hi < 4*A and Q(summary['mark']) == U
    assert Q(summary['trial']) == Q(1429,100) and Q(summary['margin']) == DEBIT
    assert tuple(map(Q,summary['moving_seam_z'])) == (seam(lo),seam(hi))
    assert tuple(map(Q,summary['count_reserves'])) == (1-A-A/U,1+A-A/U)
    assert 1-A-A/U > 0
    roots,packing = root_bounds(lo,hi)
    assert Q(summary['packing_reserve']) == packing['reserve']
    assert set(panel['ledger']) == set(summary['roots']) == set(roots)
    branches, deleted = {}, {}
    all_rows = []
    for branch,root in roots.items():
        assert root == tuple(map(Q,summary['roots'][branch]))
        assert root[3] == Q(summary['f_cutoff'])
        ledger = panel['ledger'][branch]
        boxes = verify_tree(root,ledger)
        counts = Counter(row[1] for row in ledger.values())
        assert counts == summary['counts'][branch]
        all_rows.extend(ledger.values())
        a,b,_,cutoff = root
        zero = [box[:2] for box in boxes if box[2] == 0]
        union(zero,a,b)
        branches[branch] = dict(root=root, counts=counts, f_zero_cells=len(zero),
                                full_projection_sweep=strip(boxes,a,b,cutoff),
                                moving_seam_sweep=strip(boxes,seam(lo),seam(hi),cutoff),
                                ends=[signed_face(boxes,root,branch,y) for y in (lo,hi)])
        if controls:
            address = next(path for path,row in ledger.items() if Q(row[0][2]) == 0)
            absent = tuple(map(Q,ledger[address][0]))
            expect_reject(lambda: union([box[:2] for box in boxes if box[2] == 0 and box != absent],a,b))
            expect_reject(lambda: signed_face(boxes,root,branch,hi,seam_sign=-1))
            deleted[branch] = address
    if controls:
        assert roots[SMALL] != roots[LARGE]
        expect_reject(lambda: verify_tree(roots[SMALL],panel['ledger'][LARGE]))
        expect_reject(lambda: verify_tree(roots[LARGE],panel['ledger'][SMALL]))
    reserves = [Q(row[2]) for row in all_rows if row[2] is not None]
    gaps = [Q(row[3]) for row in all_rows if row[3] is not None]
    assert len(all_rows) == summary['leaves']
    assert min(reserves) > 0 and min(reserves)*10**12//1 == summary['min_reserve_e12']
    assert min(gaps) > 0 and min(gaps)*10**12//1 == summary['min_squared_gap_e12']
    return dict(y=(lo,hi),seam=(seam(lo),seam(hi)),branches=branches,high_f=packing,
                deleted_f_zero_addresses_rejected=deleted,
                swapped_ledgers_rejected=controls, flipped_seam_sign_rejected=controls)


def expect_reject(check):
    try:
        check()
    except AssertionError:
        return
    raise AssertionError('mutated geometry accepted')


def signed_endpoint(y, entries):
    """Place the exact fixed-y roots inside each incident signed cover."""
    exact, high_f = root_bounds(y, y)
    faces = {}
    for branch, root in exact.items():
        left, right, _, cutoff = root
        assert (right == seam(y) if branch == SMALL else left == seam(y))
        sweeps = []
        for panel, geometry in entries:
            (index,) = (i for i, edge in enumerate(geometry['y']) if edge == y)
            panel_branch = geometry['branches'][branch]
            face_left, face_right = panel_branch['ends'][index]['z']
            # f above the smaller cutoff is already excluded by the
            # corresponding panel's high-f packing.
            shared_cutoff = min(cutoff, panel_branch['root'][3])
            assert face_left <= left <= right <= face_right
            boxes = [tuple(map(Q, row[0])) for row in panel['ledger'][branch].values()]
            clipped = [(a, b, c, min(d, shared_cutoff))
                       for a, b, c, d in boxes if c <= shared_cutoff]
            sweeps.append(strip(clipped, left, right, shared_cutoff))
        faces[branch] = dict(z=(left, right), f=(0, cutoff), sweep_cuts=sweeps,
                             R_minus_u=(left-seam(y), right-seam(y)))
    f, eps = Q(1, 100), Q(1, 200)
    zstar = seam(y)
    assert zstar-eps >= exact[SMALL][0] and zstar+f+eps <= exact[LARGE][1]
    probes = []
    for z in (zstar-eps, zstar, zstar+f-eps, zstar+f, zstar+f+eps):
        R = 1-A-y-U+z
        residual = (Q(1), Q(1), R-f, f)
        assert sum(residual) == 2+R and 0 <= f <= R-f <= 1
        assert (R >= U) == (z >= zstar)
        probes.append(dict(z=z, R=R, f=f, packed_residual=residual,
                           maximum=max(U,R), erasure=min(U,R-f)))
    assert [p['erasure'] for p in probes] == [U-f-eps,U-f,U-eps,U,U]
    assert probes[0]['maximum'] == U > probes[0]['R']
    assert probes[-1]['maximum'] == probes[-1]['R'] > U
    return dict(y=y, seam=zstar, exact_signed_faces=faces, packed_probes=probes, high_f=high_f)
