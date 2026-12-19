"""Replay the exact R154 fixed-mask PPT cover at 1/10290."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import cache, lru_cache
from hashlib import sha256
from io import StringIO
from itertools import pairwise
from json import dumps

ALPHA = Q(13, 5)
ZERO = Q(0)
ONE = Q(1)

def children(box, path):
    low, high, vlo, vhi = box
    if len(path) % 2:
        mid = (vlo+vhi)/2
        return (low, high, vlo, mid), (low, high, mid, vhi)
    mid = (low+high)/2
    return (low, mid, vlo, vhi), (mid, high, vlo, vhi)

def box_for(root, path):
    for i, bit in enumerate(path):
        root = children(root, path[:i])[int(bit)]
    return root

def dot(row, point):
    return row[0]*point[0]+row[1]*point[1]

def clip(polygon, row):
    if not polygon:
        return ()
    points = []
    previous = polygon[-1]
    prev_slack = row[2]-dot(row,previous)
    for current in polygon:
        slack = row[2]-dot(row,current)
        if (prev_slack < 0 < slack) or (slack < 0 < prev_slack):
            fraction = prev_slack/(prev_slack-slack)
            points.append(tuple(a+fraction*(b-a) for a,b in zip(previous,current)))
        if slack >= 0:
            points.append(current)
        previous,prev_slack = current,slack
    return tuple(dict.fromkeys(points))

@lru_cache(maxsize=32)
def base_polygon(constraints):
    upper_j,upper_gamma = constraints[2][2],constraints[3][2]
    points = tuple(dict.fromkeys(((ZERO,ZERO),(upper_j,ZERO),
                    (upper_j,upper_gamma),(ZERO,upper_gamma))))
    for row in constraints[4:]:
        points = clip(points,row)
    return points

@lru_cache(maxsize=64)
def face_polygon(constraints,face_rows):
    points = base_polygon(constraints)
    for row in face_rows:
        points = clip(points,row)
    return points

def quadratic_lower(constraints, constant, cj, cg, aj, weight, gap, slope, gamma_slope):
    """Exact minimum of the common parity and two weak marginals.

    On each maximum face the objective is convex quadratic. Minimize on
    every edge and include the interior stationary point when isolated.
    """
    faces = ((ZERO,ZERO,ZERO), (gap[0],slope[0],ZERO),
             (gap[1],slope[1],gamma_slope))
    best = None
    for intercept,x,y in faces:
        face_rows = tuple((u-x,v-y,intercept-c) for c,u,v in faces
                          if (c,u,v) != (intercept,x,y))
        region = (*constraints,*face_rows)
        points = face_polygon(constraints,face_rows)
        if not points:
            continue
        candidates = set(points)
        for ((j,gamma),(j_end,gamma_end)) in pairwise((*points,points[0])):
            dj,dg = j_end-j,gamma_end-gamma
            dx = x*dj+y*dg
            a = aj*dj*dj+weight*dx*dx
            b = cj*dj+cg*dg+2*aj*j*dj+2*weight*(intercept+x*j+y*gamma)*dx
            if a > 0 and 0 < -b < 2*a:
                t = -b/(2*a)
                candidates.add((j+t*dj,gamma+t*dg))
        if y:
            # gamma stationarity gives the active square's linear value.
            t = -cg/(2*weight*y)
            j = -(cj+2*weight*x*t)/(2*aj)
            stationary = (j,(t-intercept-x*j)/y)
            if all(dot(row,stationary) <= row[2] for row in region):
                candidates.add(stationary)
        def evaluate(point):
            j,gamma = point
            return constant+cj*j+cg*gamma+aj*j*j+weight*(intercept+x*j+y*gamma)**2

        minimizer = min(candidates,key=evaluate)
        j,gamma = minimizer
        square_at_point = intercept+x*j+y*gamma
        gradj = cj+2*aj*j+2*weight*x*square_at_point
        gradg = cg+2*weight*y*square_at_point
        # Independent first-order check on this closed polygon.
        assert all(dot(row,minimizer) <= row[2] for row in region)
        assert all(gradj*(j1-j)+gradg*(g1-gamma) >= 0 for j1,g1 in points)
        part = evaluate(minimizer)
        best = part if best is None else min(best,part)
    assert best is not None
    return best

def hooks(api, geometry, cell, stats):
    _,d,h,g,k0,*_ = geometry
    inherited,_,_ = api['_product_overlap_response_hooks'](d,h,g,k0,Counter(),Counter())
    w_hi = cell[3]*api['upper_root'](2*(cell[1]-h)/g)
    state = None

    def parameters(z,u,p,k,el,eh,y,q):
        nonlocal state
        state = None
        old = inherited['joint_parameters'](z,u,p,k,el,eh,y,q)
        if old is None or not 0 < w_hi < k:
            return old
        # Localized signed-wing coefficient, with K >= k and w <= w_hi.
        gain = k*(k-w_hi)/(w_hi*(k+w_hi))
        if gain <= 1:
            return old
        H = 2-p-2*k*k-y/z
        if H < 0:
            stats['local_trace'] += 1
            return None
        Gamma = min(eh,H/(gain-1),(H+2*u)/gain)
        A = ALPHA*api['lower_root'](1-u)
        if Gamma >= p or A <= k:
            return old
        J = min(old[-1],H,(H+2*u)/2)
        assert J >= 0 and Gamma >= 0
        s = A/k-1
        B = 2*A*k-k*k+s*H/2
        D = gain*(p-Gamma)/2-k*k-s*J/2
        constraints = ((-ONE,ZERO,ZERO),(ZERO,-ONE,ZERO),(ONE,ZERO,J),
                       (ZERO,ONE,Gamma),(ONE,ONE,eh),(ONE,gain-1,H),
                       (2*ONE,gain,H+2*u))
        state = (constraints, A*A*el+k*k*p, B, D, s, ALPHA*z*(eh+el/2),
                 Q(3,2)*z*(gain-ALPHA))
        return old

    def response(z,params,q,gap,weak,strong,parity,norm,metrics,incoming):
        control = inherited['physical_response'](
            z,params,q,gap,weak,strong,parity,norm,metrics,incoming)
        if state is None:
            return control
        constraints, C, B, D, s, shift, gamma_slope = state

        @cache
        def reserve(charge):
            return quadratic_lower(constraints, z*z*C, -z*z*B+charge*Q(10,3)*q*z,
                                   z*z*D, z*z*(s/2+charge*Q(5,6)), charge*Q(2,3),
                                   (gap,gap+shift),(Q(49,10)*z,z),gamma_slope)

        caps = []
        for bob_weak in (True,False):
            metric_caps = []
            for base,extra,energy in metrics:
                cw,cs = (base+extra,base) if bob_weak else (base,base+extra)
                metric_caps.append(energy*(norm-cw*weak-cs*strong-reserve(cw)))
            caps.append(min(metric_caps))
        out = min(control,max(caps))
        stats['strict_response_improvements'] += int(out < control)
        return out

    return {'joint_parameters':parameters,'physical_response':response}

def area(box):
    return (box[1]-box[0])*(box[3]-box[2])

def validate_paths(excluded, opened):
    paths = sorted(excluded+opened)
    assert len(paths) == len(set(paths)) and all(set(path) <= {'0','1'} for path in paths)
    assert all(not q.startswith(p) for p,q in pairwise(paths))
    assert sum((Q(1,2**len(path)) for path in paths),ZERO) == 1

WIDTH = Q(1, 10290)
BASE_DEPTH = 19
REPLACED = (Q(239, 2), Q(479, 4))
DIVISION = Q(957, 8)


def baseline(api, strip):
    """Reconstruct the inherited split tree on the strip at the tested width."""
    geometry = api['_common_trace_geometry'](WIDTH, *strip, projection=True)
    z, d, h, g, k, *_ = geometry
    root = (h, d, ZERO, ONE)
    inherited, _, _ = api['_product_overlap_response_hooks'](d, h, g, k, Counter(), Counter())
    splits = {}
    proof, margin = api['_common_trace_cover'](
        WIDTH, *strip, BASE_DEPTH, mode='physical',
        on_split=lambda box, depth: splits.setdefault(box, depth), **inherited)
    opened_boxes = {tuple(map(Q, box)) for box in proof['unresolved_cells']}
    pending = [('', root)]
    closed, opened = [], []
    while pending:
        path, box = pending.pop()
        if box in splits:
            assert splits.pop(box) == len(path)
            pending.extend((path + str(bit), child)
                           for bit, child in enumerate(children(box, path)))
        elif box in opened_boxes:
            opened.append(path)
        else:
            closed.append(path)
    assert not splits
    assert len(closed) == proof['leaves'] and len(opened) == proof['unresolved']
    assert proof['checked_area'] and (margin is None or margin > 0)
    assert sum(area(box_for(root, p)) for p in opened) == Q(proof['unresolved_area'])
    check_partition(root, closed, opened)
    return dict(strip=strip, geometry=dict(z=z, d=d, h=h, g=g), depth=proof['depth'],
                excluded_paths=sorted(closed), unresolved_paths=sorted(opened),
                minimum_margin=margin), geometry


def check_partition(root, closed, opened):
    validate_paths(closed, opened)
    assert sum(area(box_for(root, p)) for p in closed + opened) == area(root)


def refine(api, row, geometry, extra_depth, *, report_progress=False):
    """Apply the local physical reserve to inherited open cells and their children."""
    strip = row['strip']
    _, d, h, *_ = geometry
    root = (h, d, ZERO, ONE)
    stats = Counter()
    new, opened = [], []
    # Preserve the supplier's high-child-first progress order on the substrips.
    parents = row['unresolved_paths']
    if report_progress:
        parents = reversed(parents)
    for parent in parents:
        pending = [(parent, box_for(root, parent))]
        while pending:
            path, box = pending.pop()
            proof, margin = api['_common_trace_cover'](
                WIDTH, *strip, 0, mode='physical', cell=box,
                **hooks(api, geometry, box, stats))
            assert proof['checked_area'] and proof['leaves'] + proof['unresolved'] == 1
            if not proof['unresolved']:
                assert margin is None or margin > 0
                new.append(dict(path=path, margin=margin))
            elif len(path) == len(parent) + extra_depth:
                opened.append(path)
            else:
                pending.extend((path + str(bit), child)
                               for bit, child in enumerate(children(box, path)))
        if report_progress:
            yield dict(progress=parent)
    closed = row['excluded_paths'] + [item['path'] for item in new]
    check_partition(root, closed, opened)
    if report_progress:
        margins = [row['minimum_margin'], *(item['margin'] for item in new)]
        yield dict(width=WIDTH, strip=strip, geometry=row['geometry'],
                   excluded_paths=sorted(closed), unresolved_paths=sorted(opened),
                   minimum_margin=min(m for m in margins if m is not None),
                   baseline_excluded=len(row['excluded_paths']),
                   baseline_open=len(row['unresolved_paths']), newly_closed=new,
                   stats=dict(stats))
    else:
        yield dict(strip=strip, excluded=len(closed), newly_closed=new,
                   unresolved_paths=opened, stats=dict(stats))


def emit(rows, expected, *, pretty=False):
    fmt = dict(default=str, sort_keys=True)
    if pretty:
        fmt['indent'] = 2
    data = ''.join(dumps(row, **fmt) + '\n' for row in rows)
    assert sha256(data.encode()).hexdigest() == expected
    print(data, end='', flush=True)


def check_cover(api):
    """Verify the model and emit the five byte-pinned R154 proof streams in order."""
    with redirect_stdout(StringIO()):
        mask = api['check_traded_masked_threshold']()
        assert len(set(api['traded_ports']()) - mask) == 352
        assert api['check_traded_weighted_energy'](mask, WIDTH) == Q(633, 5)
        assert api['check_traded_weighted_energy'](mask, WIDTH, mixed_tie=1) == 371
    assert WIDTH - Q(1, 10300) == Q(1, 10598700)
    endpoints = (ZERO, Q(108), *(Q(i, 4) for i in range(436, 493)))
    strips = list(pairwise(endpoints))
    inherited = [baseline(api, strip) for strip in strips]
    base_rows = [row for row, _ in inherited]
    emit([*base_rows, dict(width=WIDTH, depth_limit=BASE_DEPTH, strips=len(strips),
                         excluded=sum(len(row['excluded_paths']) for row in base_rows),
                         unresolved=sum(len(row['unresolved_paths']) for row in base_rows))],
         'e33b2ad0e1ea5bd8cf7dfae245bda2f4210f3f6faa521437676005854a1ecbcf')
    refined = [next(refine(api, row, geometry, 6)) for row, geometry in inherited]
    emit([*refined, dict(width=WIDTH, strips=len(strips),
                        excluded=sum(row['excluded'] for row in refined),
                        new=sum(len(row['newly_closed']) for row in refined),
                        unresolved=sum(len(row['unresolved_paths']) for row in refined))],
         '5be382ab2d47a1953a97c4b2d8e561df4d5dfb83c664dfaf6cb5aea1bd4f112b')

    child_summaries = []
    children_pins = (
        'a603de78dcc8592673e22788534e4708b1f4a8a1d984226c7296f0e6ea44aeb9',
        'f8812970085afab3e78f2c48f77f39a46c9b5fc25eaaf8f99a62db5020a7f38e',
    )
    child_strips = list(pairwise((REPLACED[0], DIVISION, REPLACED[1])))
    for strip, pin in zip(child_strips, children_pins, strict=True):
        row, geometry = baseline(api, strip)
        stream = list(refine(api, row, geometry, 4, report_progress=True))
        emit(stream, pin)
        result = stream[-1]
        assert not result['unresolved_paths']
        child_summaries.append(dict(strip=strip, excluded=len(result['excluded_paths']),
                                    depth=max(map(len, result['excluded_paths'])),
                                    baseline_open=result['baseline_open'],
                                    minimum_moment_margin=result['minimum_margin'],
                                    residual=[]))

    covered = list(zip(base_rows, refined, strict=True))
    residual, = (fine for _, fine in covered if fine['unresolved_paths'])
    assert residual['strip'] == REPLACED and len(residual['unresolved_paths']) == 53
    retained = [(base, fine) for base, fine in covered if base['strip'] != REPLACED]
    final_strips = sorted([base['strip'] for base, _ in retained] + child_strips)
    assert final_strips[0][0] == 0 and final_strips[-1][1] == 123
    assert all(low < high for low, high in final_strips)
    assert all(high == low for (_, high), (low, _) in pairwise(final_strips))
    depth = max(
        *(len(item['path']) for _, fine in retained for item in fine['newly_closed']),
        *(base['depth'] for base, _ in retained),
        *(child['depth'] for child in child_summaries))
    margins = (
        [base['minimum_margin'] for base, _ in retained]
        + [item['margin'] for _, fine in retained for item in fine['newly_closed']]
        + [child['minimum_moment_margin'] for child in child_summaries])
    positive_margins = [margin for margin in margins if margin is not None]
    assert min(positive_margins) > 0
    grid = min(positive_margins) * 10**12 // 1
    excluded = sum(fine['excluded'] for _, fine in retained) + sum(
        child['excluded'] for child in child_summaries)
    assert (len(final_strips), excluded, depth, grid) == (59, 2015, 23, 11107)
    final = dict(width=WIDTH, strips=len(final_strips), registered_parent_strips=len(strips),
                 largest_depth=depth, excluded=excluded, unresolved=0, residual=[],
                 minimum_moment_margin=f'[{grid},{grid+1})/10^12',
                 strip_substitution=dict(parent=REPLACED, children=child_summaries))
    emit([final], '68bb204b6d5a1f33bdd3160d297d41d9505c321e09c35353e96761c1c4a474b7',
         pretty=True)
