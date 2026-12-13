"""Directed rational verification of the asymmetric double-zero bridge."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from json import dumps
from math import prod
from pathlib import Path
from runpy import run_path

gram_panel = run_path(str(Path(__file__).with_name("actual-coefficient-gram-panel.py")))
directional = gram_panel["directional"]
roots = directional["roots"]
charge_bounds = directional["charge_bounds"]
priced_loss = directional["priced_loss"]
tail_mass_lower = directional["tail_mass_lower"]
restrict = directional["restrict"]
gram_error = gram_panel["gram_error"]

TAU0 = directional["TAU"]
M0 = TAU0 / 5
Y = directional["Y_MIN"], gram_panel["Y_MAX"]
Z = gram_panel["Z_MIN"], gram_panel["Z_MAX"]
TRACE = directional["T_RANGE"]
CENTRAL_BUDGET = directional["BUDGET"]
GRAM_CAP = gram_panel["Q_CAP"]
MARGIN = directional["MARGIN"]
assert TRACE == (M0 - Y[1] + Z[0], M0 - Y[0] + Z[1])
ALL_TRACE_HEAD = F(1, 16384)
ALL_TRACE_B = F(1, 200)
ALL_TRACE_C = F(1, 2000)
CENTRAL_C = F(0), F(1, 250)

# R452 endpoint guards. The all-trace bounds use x5 <= x4.
R452_SYMMETRIC = F(1, 3969)
R452_ASYMMETRIC_B = F(1, 529)
R452_PANELS = {
    "adjacent": (F(".9999"), (F(".03"), F(".137")), (F(".0035"), F(".011"))),
    "higher": (F(".99999"), (F(".05"), F(".137")), (F(".001"), F(".004"))),
}


def root_upper(value):
    # Preserve the exact zero endpoint of the approved bridge enclosure.
    return roots(value)[1] if value else F(0)


def positive(value):
    return max(F(0), value)


def rounded_floor(value):
    return F((value*10**6).__floor__(), 10**6)


def global_parameters():
    eta = ALL_TRACE_HEAD
    delta = F(1, 128)
    assert delta**2 == eta
    beta = ALL_TRACE_B+ALL_TRACE_C
    tail = root_upper(ALL_TRACE_B) + root_upper(ALL_TRACE_C)
    cap_y = 4*(3-M0)
    c0 = M0-2-beta
    left = c0-cap_y
    k = 1+F(3, 5)*delta
    rho = k**2-1
    q = (1+eta/rho)/(k*(k+1-eta)/2)
    assert 0 < eta < left < c0 < 1 and 12+beta < TAU0
    assert q > 0
    return delta, beta, tail, cap_y, c0, left, rho, q


def global_gap(lo, hi):
    delta, beta, tail, cap_y, c0, left, rho, q = global_parameters()
    eta = ALL_TRACE_HEAD
    assert left <= lo <= hi <= 1
    r = 2*delta+tail
    f_bracket = TAU0-20+2*roots(F(5))[0]+4*roots(lo)[0]-hi
    f_lower = min(lo*f_bracket, hi*f_bracket)
    trace_deficit = positive(c0-hi)
    gram_squared = F(5, 8)*(cap_y**2-trace_deficit**2)
    gram = root_upper(gram_squared)
    head_mass = 6*eta
    a = 4*eta/(2-eta)
    j_upper = hi * (a * root_upper(hi) + 4 * delta * root_upper(1 - lo))
    d_upper = max(8*((1-v+rho)*q-(1-v)) for v in (lo, hi))
    weight_error = 10*eta+(20+beta-TAU0)*beta
    right_cross = 4*r*gram + 2*positive(eta-(1-hi))*head_mass/(rho+eta)
    if 1-hi > eta:
        completed = 4*tail*gram+4*(rho+eta)*gram_squared/(1-hi-eta)
        right_cross = min(right_cross, completed)
    return (f_lower+F(5, 8)*trace_deficit**2-10*(3-M0)**2
            -j_upper-d_upper-weight_error-2*r**2-right_cross)


def global_cover():
    left = global_parameters()[5]
    intervals = [(left, F(1), 0)]
    records = []
    while intervals:
        lo, hi, depth = intervals.pop()
        gap = global_gap(lo, hi)
        if gap >= F(1, 250):
            records.append((lo, hi, depth, gap))
            continue
        assert depth < 20, (lo, hi, gap)
        mid = (lo+hi)/2
        intervals.extend(((mid, hi, depth+1), (lo, mid, depth+1)))
    assert records[0][0] == left and records[-1][1] == 1
    assert all(a[1] == b[0] for a,b in zip(records, records[1:]))
    worst = min(records, key=lambda cell: cell[-1])
    return dict(
        head_deficit_max=ALL_TRACE_HEAD, x4_max=ALL_TRACE_B, x5_max=ALL_TRACE_C,
        x3_interval=(left, 1), leaves=len(records), max_depth=max(r[2] for r in records),
        margin_floor=rounded_floor(worst[-1]), minimizing_leaf=worst,
        leaf_sha256=sha256(dumps(records, default=str).encode()).hexdigest(),
    )


def caps(delta, tails):
    """Use the sum of the head deficits in the summed rectangle bound."""
    head = roots(1-delta)[0]
    return tuple(4-2*positive(2*head*roots(t)[0]-root_upper(2*delta*(1-t)))
                 for t in tails)


def central_gap(cell, delta, k, *, gram_completion=True):
    ordered = restrict(cell)
    if ordered is None:
        return None
    (tl, th), (bl, bh), (cl, ch) = ordered
    u_upper = bh+ch
    al = tl-2-u_upper
    ah = th-2+delta-bl-cl
    assert 0 <= cl <= ch <= bh < al <= ah < 1-delta and al > u_upper
    assert 0 <= delta <= 1 and th-2+delta < 1
    lows = al, bl, cl
    charge, costs = charge_bounds(1 - delta, delta, lows, k)
    tail_caps = caps(delta, lows)
    m_lower = tail_mass_lower(delta, u_upper, tail_caps[0])
    h = (2-delta)*delta
    gram_squared = (root_upper(GRAM_CAP) + root_upper(h))**2
    base = (2 * (al * (bl + cl) + bl * cl) + 8 * (3 - th)
            - gram_error(delta, 15, tl, GRAM_CAP) - CENTRAL_BUDGET)

    def theta_credit(theta):
        original = theta*u_upper*(1-al)/(al-theta)
        denominator = (al-u_upper)**2-al*theta
        if gram_completion and denominator > 0:
            original = min(original, theta*u_upper*gram_squared/denominator)
        return theta*m_lower-original

    thetas = tuple(F(i, 100) for i in range(10, 61, 2) if F(i, 100) < al)
    theta_values = [(theta_credit(t), t) for t in thetas]
    best = None
    candidates_r = tuple(dict.fromkeys((bl, 0, F(".05"), F(".075"), F(".1"))))
    for r in candidates_r:
        credit, theta = max([(theta_credit(r), r)]
                            +[(v,t) for v,t in theta_values if t >= r])
        tail = (r*(TAU0-3-2*delta-u_upper-m_lower)
                -2*(positive(r-bl)+positive(r-cl))+credit)
        weights = 1+delta-bl-cl+r, 3-tl+bh+r, 3-tl+ch+r
        upper, price = priced_loss(weights, costs, tail_caps, charge)
        record = base+tail-upper, r, theta, price
        best = record if best is None else max(record, best)
        if best[0] >= MARGIN:
            break
    return best


def central_cover(label, delta, b_interval, k):
    root = (TRACE, b_interval, CENTRAL_C)
    stack = [(root, 0)]
    records = []
    skipped = F(0)
    splits = 0
    corners = {point for point in product(*root) if point[2] <= point[1]}
    hit_corners = set()
    while stack:
        cell, depth = stack.pop()
        bound = central_gap(cell, delta, k)
        volume = prod(hi-lo for lo,hi in cell)
        if bound is None:
            skipped += volume
            continue
        if bound[0] >= MARGIN:
            records.append((cell, depth, bound))
            hit_corners.update(point for point in corners
                               if all(lo<=v<=hi for (lo,hi),v in zip(cell,point)))
            continue
        assert depth < 25, (label, cell, bound)
        # Preserve the approved bridge's fifth-coordinate refinement order.
        weights = (3, 1, 8)
        axis = max(range(3), key=lambda i: (cell[i][1] - cell[i][0]) * weights[i])
        lo, hi = cell[axis]
        mid = (lo+hi)/2
        splits += 1
        for interval in ((mid, hi), (lo, mid)):
            stack.append((cell[:axis]+(interval,)+cell[axis+1:],depth+1))
    covered = sum(prod(hi-lo for lo,hi in cell) for cell, _, _ in records)
    assert covered+skipped == prod(hi-lo for lo,hi in root)
    assert corners == hit_corners
    worst = min(records, key=lambda record: record[-1])
    return dict(
        name=label, trace_fourth_fifth_root=root, head_sum_deficit_max=delta, k=k,
        margin_floor=rounded_floor(worst[-1][0]), minimizing_leaf=worst,
        leaves=len(records), skipped_leaves=splits+1-len(records),
        splits=splits, max_depth=max(r[1] for r in records), corner_hits=len(corners),
        tested_hull_volume=covered, skipped_volume=skipped,
        leaf_sha256=sha256(dumps(records, default=str).encode()).hexdigest(),
    )


PANELS = (
    ('broader_head', F(".0002"), (F(0), F(".055")), F("1.007")),
    ('farther_fourth', F(".0001"), (F(".05"), F(".067")), F("1.005")),
)


def named_profiles():
    y,z = F(".3"),F(".06")
    trace = M0-y+z
    profiles = [
        ('all_trace_outside_central', tuple(map(F, ('.99999','.99995','.5','.005','.0005')))),
        ('central_rank_four', tuple(map(F, ('.99999','.99995','.55206','.066','0')))),
        ('central_split_head', tuple(map(F, ('.99999','.99982','.56919','.048','.001')))),
    ]
    result = {}
    for name, x in profiles:
        h1,h2,a,b,c = x
        assert 1 > h1 > h2 > a > b > c >= 0
        eta = 1-h2
        delta = 2-h1-h2
        assert not (eta <= R452_SYMMETRIC and b <= R452_SYMMETRIC)
        assert not (eta <= ALL_TRACE_HEAD and b <= R452_ASYMMETRIC_B)
        row = dict(x=x, trace=sum(x), sum_head_deficit=delta, deficit_x2=eta)
        if name == 'all_trace_outside_central':
            assert eta < ALL_TRACE_HEAD and b == ALL_TRACE_B and c == ALL_TRACE_C
            assert sum(x) < TRACE[0]
            row['directed_gap'] = global_gap(a, a)
            row['margin_floor'] = rounded_floor(row['directed_gap'])
        else:
            assert sum(x) == trace and Y[0] < y < Y[1] and Z[0] < z < Z[1]
            for head, fourth in directional["BOXES"]:
                assert h2 < F(head) or b > F(fourth)
            for head, fifth_lo, fifth_hi, _ in directional["STRIPS"]:
                assert (h2 < F(head) or b > directional["FOURTH"]
                        or not F(fifth_lo) <= c <= F(fifth_hi))
            for head, (b0, b1), (c0, c1) in R452_PANELS.values():
                assert h2 < head or not b0 <= b <= b1 or not c0 <= c <= c1
            panel = PANELS[1] if name == 'central_rank_four' else PANELS[0]
            _, max_delta, (bl,bh), k = panel
            assert delta < max_delta and bl < b < bh and c < CENTRAL_C[1]
            if name == 'central_split_head':
                assert h2 < F(".9999")
            bound = central_gap(((trace,trace),(b,b),(c,c)), max_delta, k)
            row.update(y=y,z=z,directed_gap=bound[0],margin_floor=rounded_floor(bound[0]),
                       r=bound[1],theta=bound[2],price=bound[3])
        assert row['margin_floor'] > 0
        result[name] = row
    return result


def rank_four_stress_test():
    trace, b, c = TRACE[0], F(".066"), F(0)
    y,z = Y[1], Z[0]
    h1,h2 = F(".99999"),F(".99995")
    a = trace-h1-h2-b
    coordinates = ((trace,trace),(b,b),(c,c))
    args = coordinates, F(".0001"), F("1.005")
    old = central_gap(*args, gram_completion=False)
    new = central_gap(*args)
    assert trace == M0-y+z and 2-h1-h2 < args[1]
    assert 1 > h1 > h2 > a > b > c == 0
    assert h1*h2*a*b < F(".04") < F(".1")
    assert old[0] < 0 < new[0]
    return dict(x=(h1,h2,a,b,c),y=y,z=z,trace=trace,k=args[2],
                new_gap_r_theta_price=new, new_margin_floor=rounded_floor(new[0]),
                old_directed_search_gap_r_theta_price=old)


def seams():
    # A head box here is a closed (x1,x2) rectangle in strict head order.
    # The total-defect thresholds hold at the lower head corner.
    rows = (
        ('R452_asymmetric_to_new_all_trace', (F(".99998"), F(".99999")),
         (F(".99995"), F(".99996")), (F(".001"), F(".0015")),
         (F(".0002"), F(".0004")), F(".0002")),
        ('new_all_trace_to_broader_head', (F(".99998"), F(".99999")),
         (F(".99995"), F(".99996")), (F(".003"), F(".004")),
         (F(".0002"), F(".0004")), F(".0002")),
        ('broader_head_to_farther_fourth', (F(".99998"), F(".99999")),
         (F(".99994"), F(".99995")), (F(".05"), F(".055")),
         (F(".001"), F(".002")), F(".0001")),
        ('farther_fourth_to_R452_adjacent', (F(".99998"), F(".99999")),
         (F(".99994"), F(".99995")), (F(".05"), F(".067")),
         (F(".0035"), F(".004")), F(".0001")),
        ('farther_fourth_to_R452_higher', (F(".999997"), F(".999998")),
         (F(".999993"), F(".999995")), (F(".05"), F(".067")),
         (F(".001"), F(".004")), F(".0001")),
    )
    x3_min = global_parameters()[5]
    for name, h1, h2, b, c, delta in rows:
        # All guards and the trace substitution are affine. Checking
        # all vertices establishes the full closed overlap box.
        for x1, x2, x4, x5, y, z in product(h1, h2, b, c, Y, Z):
            x3 = M0 - y + z - x1 - x2 - x4 - x5
            assert 1 > x1 > x2 > x3 > x4 > x5 > 0
            assert x3_min <= x3 <= 1
        assert 2-h1[0]-h2[0] <= delta
        assert all(lo < hi for lo, hi in (h1, h2, b, c, Y, Z))
        if name in ('new_all_trace_to_broader_head','R452_asymmetric_to_new_all_trace'):
            assert 1-h2[0] < ALL_TRACE_HEAD and b[1] <= ALL_TRACE_B and c[1] <= ALL_TRACE_C
        if name.startswith('R452_asymmetric'):
            assert b[1] < R452_ASYMMETRIC_B
        if name in ('new_all_trace_to_broader_head','broader_head_to_farther_fourth'):
            _, panel_delta, (b0, b1), _ = PANELS[0]
            assert delta <= panel_delta and b0 <= b[0] < b[1] <= b1 and c[1] <= CENTRAL_C[1]
        if name in ('broader_head_to_farther_fourth','farther_fourth_to_R452_adjacent',
                    'farther_fourth_to_R452_higher'):
            _, panel_delta, (b0, b1), _ = PANELS[1]
            assert delta <= panel_delta and b0 <= b[0] < b[1] <= b1 and c[1] <= CENTRAL_C[1]
        if name.startswith("farther_fourth_to_R452_"):
            head, (b0, b1), (c0, c1) = R452_PANELS[name.rsplit("_", 1)[-1]]
            assert h2[0] > head and b0 <= b[0] < b[1] <= b1 and c0 <= c[0] < c[1] <= c1
    return {name:dict(x1=h1,x2=h2,x4=b,x5=c,y=Y,z=Z) for name,h1,h2,b,c,_ in rows}


if __name__ == '__main__':
    result = dict(all_trace=global_cover(), central=[central_cover(*p) for p in PANELS],
                  profiles=named_profiles(), overlap_boxes=seams(),
                  rank_four_stress_test=rank_four_stress_test(),
                  trace=TRACE, y=Y, z=Z, global_budget=10*(3-M0)**2,
                  central_budget=CENTRAL_BUDGET, central_gram_cap=GRAM_CAP)
    print(dumps(result, default=str, indent=2))
