"""Exact local exclusion at the upper spread seam of the 14.32 trial."""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

minimum, extreme = donor["minimum"], donor["extreme"]
closed_partition = donor["closed_partition"]

TRIAL = Q(358, 25)
A = 3 - TRIAL/5
MARGIN = Q(1, 100000)
STEP = Q(1, 1000)
OFFSET = Q(1, 4000)
CUT = Q(11, 50)
TRACE_CUT = Q(39, 100)
START, END = Q(397, 1000), Q(1621, 4000)
Y_STEP = Q(1, 4000)
MARK, COARSE_CAP = Q(6, 25), Q(3, 25)
SCALE = 10**12


def grid_floor(x):
    return (x//STEP)*STEP

def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)

@lru_cache(maxsize=None)
def phase(slope, rho):
    deficit = slope*rho + OFFSET
    assert 0 < deficit < Q(1, 5)
    for n in range(8, 33):
        if (2*n+1)*rho <= 1:
            continue
        answer = donor["phase_with_ratio"](rho, deficit, n)
        if answer is not None:
            assert answer[0] < 0
            return n, *answer
    raise AssertionError(("phase", rho))

def signed_test(beta, gamma, weight, slack, K, upper, zl, zh):
    intercept = beta-slack/weight
    slope = gamma+K/weight
    sign = min(intercept+slope*zl, intercept+slope*zh)
    gap = extreme(slope*slope+Q(5,4), 2*intercept*slope-Q(5,2)*upper,
                  intercept*intercept, zl, zh)
    return sign, gap

def panel(lower, upper, u, coarse):
    assert 0 < lower < upper < 4*A and 0 < u < Q(1, 2)
    counts = 1-A-A/u, 1+A-A/u
    assert min(counts) > 0
    v = donor["root_floor"](budget(lower)/6)+Q(1, 10**12)
    donor["reciprocal"](v, budget(lower))
    k = 1/(9*(3+2*v))
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u
    K = P+G
    s = lambda y: 1-A-y
    r0 = lambda y: s(y)-u
    r, Rmax = r0(upper), budget(lower)/P
    assert 0 < coarse < min(u,r,Q(1,3)) and r <= Rmax < 1
    assert s(upper) > coarse
    assert 2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse) < 0
    coarse_excess = 2*P*coarse+J*coarse**2-budget(lower)
    assert coarse_excess > MARGIN
    top_pair_cap = Q(3, 100)
    assert Rmax+2*top_pair_cap < 1 and P > 2*top_pair_cap
    assert u+Rmax+top_pair_cap < 2
    top_pair_excess = minimum(
        lambda y: P*r0(y)+2*top_pair_cap*(1-r0(y)-top_pair_cap)-budget(y),
        lower, upper,
    )
    assert top_pair_excess > MARGIN
    young = Q(2, 3)
    max_r3 = Rmax+top_pair_cap
    cross_factor = max_r3/(u+max_r3)
    curvature = J-G/(2*max(u,Rmax))
    assert curvature > 0
    pair_credit = 2*(1-max_r3)-young-G*s(lower)/(2*r)
    spread_credit = Q(5,6)-G/(5*lower)
    assert min(pair_credit, spread_credit) > 0
    penalty = G*(Q(3,2)+s(lower)/(2*r))+G*G*cross_factor**2/young
    packing = lambda f: f*(J*r-penalty-curvature*f)
    slack = MARGIN-minimum(lambda y: K*r0(y)+G*s(y)/2-budget(y), lower, upper)
    tilt = max(Q(0),u-r)
    H = G*s(lower)/(2*u)
    broad_slack = slack+H*tilt
    high_packing = lambda f: packing(f)+min(K, pair_credit)*max(Q(0), 2*f-r0(lower))
    assert packing(coarse) > 0
    assert 0 <= broad_slack < high_packing(coarse)
    kink = min(coarse, r0(lower)/2)
    assert high_packing(kink) > broad_slack
    assert broad_slack/K < lower/5
    assert Q(4,5)**2 + TRACE_CUT**2 + (Q(4,5)+TRACE_CUT)**2/3 > Q(5,4)
    assert 0 < CUT <= Q(1,4)
    trace_reserve = 3-A-TRACE_CUT*upper-(2+3*CUT)
    assert trace_reserve > 0 and budget(lower) < Q(1,2)
    cut_reserve = min(
        minimum(lambda y: (2+k)*t*(1-A-t-TRACE_CUT*y)-budget(y), lower, upper)
        for t in (CUT, Q(1,2))
    )
    assert cut_reserve > 0

    # The packing bound is concave on each side of the checked kink.
    fine = min(kink, (J*r-penalty)/(2*curvature))
    assert packing(fine) >= packing(kink)
    floor = Q(0)
    for _ in range(14):
        mid = (floor+fine)/2
        if packing(mid) > broad_slack:
            fine = mid
        else:
            floor = mid
    assert packing(floor) <= broad_slack < packing(fine)
    assert 0 < fine <= coarse
    rho_max = grid_floor(u)
    assert rho_max <= u < rho_max+STEP
    c = Q(125,7)*k
    common = -2*A+lower/2+2*OFFSET

    points, gaps = set(), []
    f_cuts = sorted({Q(0), min(fine, Q(".010")), min(fine, Q(".020")), fine})
    f_ranges = list(zip(f_cuts, f_cuts[1:]))
    closed_partition(f_ranges, Q(0), fine)
    regimes = ((Q(0), tilt, broad_slack, K+H, Q(".505")),
               (tilt, broad_slack/K, slack, K, Q(".524")))
    for zl, endpoint, available, rate, first_slope in regimes:
        # Slopes use segregated f ranges. Every shared face is checked twice.
        for f_index, (fl, fh) in enumerate(f_ranges):
            deficit_slope = first_slope if f_index == 0 else Q(".505")
            remaining = available-packing(fl)
            zh = min(endpoint,remaining/rate)
            if zl > zh:
                continue
            erased_floor = min(u,r+zl-fh)
            rho_min = grid_floor(erased_floor)
            assert 0 < rho_min <= erased_floor < rho_min+STEP
            assert rho_min <= rho_max
            floors = [i*STEP for i in range(rho_min//STEP,rho_max//STEP+1)]
            assert floors[0] == rho_min and floors[-1] == rho_max
            assert all(b-a == STEP for a,b in zip(floors,floors[1:]))
            points.update((deficit_slope,rho) for rho in floors)
            weight = c*(1-deficit_slope*rho_max-OFFSET)
            assert 0 < deficit_slope*rho_max+OFFSET < Q(1,5)
            secant = J*r-penalty-curvature*(fl+fh)
            assert secant > 0
            branches = (
                (common+2*deficit_slope*rho_max, -Q(1,2), weight),
                (common+2*deficit_slope*(r-fl-STEP), 2*deficit_slope-Q(1,2),
                 min(weight, secant/(2*deficit_slope))),
            )
            for beta, gamma, w in branches:
                assert w > 0 and 0 <= zl <= zh < lower/5
                sign, gap = signed_test(beta, gamma, w, remaining, rate, upper, zl, zh)
                assert sign > 0 and gap > 0, ("signed comparison", lower, fl, zl, sign, gap)
                gaps.append((sign, gap))
    assert gaps
    row = dict(closed_y=list(map(str, (lower, upper))), reference_mark=str(u),
               exact_tilt=str(tilt), reciprocal_parameter=str(v),
               count_reserves=list(map(str, counts)), coarse_f_cap=str(coarse),
               fine_f_cap=str(fine), coarse_f_excess=str(coarse_excess),
               top_pair_credit=str(pair_credit), top_pair_excess=str(top_pair_excess), side_spread_credit=str(spread_credit),
               witness_trace_reserve=str(trace_reserve), witness_cut_reserve=str(cut_reserve),
               rho_range=list(map(str, (min(rho for _, rho in points), rho_max))),
               affine_sign=str(min(a for a, _ in gaps)), squared_gap=str(min(b for _, b in gaps)))
    return row, points, gaps


def joined_frontier(low, upper):
    left, low_end = map(Q, low["joined_closed_y"])
    upper_start, right = map(Q, upper["closed_y"])
    assert left == 0 and right == 4*A and upper_start == END
    assert low_end < START < END
    return {
        "prior_open_y": list(map(str, (low_end, END))),
        "closed_coverage": [list(map(str, (left, low_end))), list(map(str, (START, right)))],
        "remaining_open_y": list(map(str, (low_end, START))),
        "remaining_width": str(START-low_end),
        "upper_seam_advance": str(END-START),
    }


def schedule():
    count = (END-START)/Y_STEP
    assert count.denominator == 1
    for i in range(int(count)):
        lower = START+i*Y_STEP
        yield lower, lower+Y_STEP


def replay(low, upper, faces=None):
    assert A == Q(17, 125) and 4*A == Q(68, 125)
    # Four squares above 1/2 cost at least 1/2 by multi-affinity.
    cube = []
    for n in range(5):
        for fifth in (0, 1):
            squares = [Q(1)]*n + [Q(1, 2)]*(4-n) + [Q(fifth)]
            cube.append((sum(squares)-2)**2+2-sum(t*t for t in squares))
    assert min(cube) == Q(1, 2)
    faces = list(schedule() if faces is None else faces)
    closed_partition(faces, START, END)
    frontier = joined_frontier(low, upper)
    points, gaps, rows = set(), [], []
    for lower, upper in faces:
        row, used, checks = panel(lower, upper, MARK, COARSE_CAP)
        rows.append(row)
        points.update(used)
        gaps.extend(checks)
    phases = [phase(slope, rho) for slope, rho in sorted(points)]
    phase_ceiling = max(ceiling for _, ceiling, _ in phases)
    directed_phase_ceiling = -((-phase_ceiling*SCALE)//1)
    assert directed_phase_ceiling < 0
    assert min(Q(row["exact_tilt"]) for row in rows) > 0
    return {
        "trial": str(TRIAL),
        "A": str(A),
        "original_mark": "5427/20000",
        "physical_y": ["0", str(4*A)],
        "closed_y": list(map(str, (START, END))),
        "reference_mark": str(MARK),
        "strict_budget_excess_lower": str(MARGIN),
        "signed_panels": len(rows),
        "signed_quadratics": len(gaps),
        "minimum_affine_sign_e12": min(sign for sign, _ in gaps)*SCALE//1,
        "minimum_squared_gap_e12": min(gap for _, gap in gaps)*SCALE//1,
        "phase": {
            "distinct_slope_floor_pairs": len(points),
            "floor_ranges_by_slope": {
                str(slope): list(map(str, (
                    min(rho for d, rho in points if d == slope),
                    max(rho for d, rho in points if d == slope),
                )))
                for slope in sorted({d for d, _ in points})
            },
            "ceiling_e12": directed_phase_ceiling,
            "total_tiles": sum(tiles for _, _, tiles in phases),
            "maximum_ratio": max(n for n, _, _ in phases),
            "source_sha256": guarded_sha,
        },
        "frontier": frontier,
        "panels": rows,
    }
