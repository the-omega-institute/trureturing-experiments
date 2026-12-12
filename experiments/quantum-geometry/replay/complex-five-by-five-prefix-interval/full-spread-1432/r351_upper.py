"""Exact rational upper-tail certificate at trial 358/25."""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Replay requires assertions")

TRIAL = Q(358, 25)
A = 3-TRIAL/5
MARGIN = Q(1, 100000)
STEP = Q(1, 1000)
OFFSET = Q(1, 4000)
SLOPE = Q(13, 25)
CUT = Q(11, 50)
OTHER_TRACE = Q(39, 100)

def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)

def count_guards(u):
    assert 0 < u < Q(1, 2)
    reserves = 1-A-A/u, 1+A-A/u
    assert min(reserves) > 0
    return reserves

def floor_grid(x):
    return (x//STEP)*STEP

@lru_cache(maxsize=None)
def phase(rho):
    deficit = SLOPE*rho+OFFSET
    assert 0 < deficit < Q(1, 5)
    for ratio in range(8, 33):
        if (2*ratio+1)*rho <= 1:
            continue
        answer = donor["phase_with_ratio"](rho, deficit, ratio)
        if answer is not None:
            assert answer[0] < 0
            return ratio, *answer
    raise AssertionError(("phase not certified", rho))

def panel(lower, upper, u):
    minimum = donor["minimum"]
    counts = count_guards(u)
    v = donor["root_floor"](budget(lower)/6)+Q(1, 10**12)
    donor["reciprocal"](v, budget(lower))
    k = 1/(9*(3+2*v))
    P, J, G = (2+k)*u, 2+k*(1+2*u), 5*k*u
    K = P+G
    s = lambda y: 1-A-y
    r0 = lambda y: s(y)-u
    r = r0(upper)
    r_max = budget(lower)/P
    assert 0 < u <= r <= r_max < 1
    assert s(upper) > r0(lower)/2
    assert u+r_max+r0(lower)/2 < 2
    coarse = Q(13, 100)
    assert coarse < min(u, r, Q(1, 3))
    assert 2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*u*coarse) < 0
    coarse_excess = 2*P*coarse+J*coarse**2-budget(lower)
    assert coarse_excess > MARGIN
    assert 2+u+r_max+8*coarse < 8
    assert Q(5, 6)-G*r_max/(5*lower) > 0
    large_credit = G*(r-coarse)*(2+s(upper)-coarse)/2
    large = minimum(lambda y: P*r0(y)+J*r0(y)**2/4-budget(y), lower, upper)+large_credit
    assert large > MARGIN, ("large f", large)
    young = Q(1, 4)
    top_pair = 2*(1-r_max)/3-young-G*s(lower)/(2*r)
    spread = Q(5, 6)-G/(5*lower)
    assert min(top_pair, spread) > 0
    f_max = r0(lower)/2
    penalty = G*(Q(3, 2)+s(lower)/(2*r))+G*G/young
    packing = lambda f: f*(J*(r-f)-penalty)
    assert packing(f_max) > 0
    slack = MARGIN-minimum(lambda y: K*r0(y)+G*s(y)/2-budget(y), lower, upper)
    row = dict(closed_y=list(map(str, (lower, upper))), reference_mark=str(u),
               reciprocal_parameter=str(v), count_reserves=list(map(str, counts)),
               large_f_excess=str(large), coarse_f_excess=str(coarse_excess),
               top_pair_credit=str(top_pair),
               side_spread_credit=str(spread), slack_with_margin=str(slack))
    if slack < 0:
        return dict(row, method="first-order marked cost"), set(), []
    assert slack/K < lower/5
    assert Q(4,5)**2+OTHER_TRACE**2+(Q(4,5)+OTHER_TRACE)**2/3 > Q(5,4)
    assert 0 < CUT <= Q(1,4)
    trace_reserve = 3-A-OTHER_TRACE*upper-(2+3*CUT)
    assert trace_reserve > 0 and budget(lower) < Q(1,2)
    cut_reserve = min(
        minimum(lambda y: (2+k)*t*(1-A-t-OTHER_TRACE*y)-budget(y), lower, upper)
        for t in (CUT, Q(1, 2))
    )
    assert cut_reserve > 0
    assert packing(f_max) > slack, ("packing endpoint", packing(f_max), slack)
    # Outward root of the increasing branch of the packing charge lies
    # below its maximum. Concavity rejects the whole upper interval.
    fine = min(f_max, (J*r-penalty)/(2*J))
    assert packing(fine) > slack
    lo = Q(0)
    for _ in range(12):
        mid = (lo+fine)/2
        if packing(mid) > slack:
            fine = mid
        else:
            lo = mid
    assert packing(lo) <= slack < packing(fine)
    rho_min = floor_grid(min(u,r-fine))
    rho_max = floor_grid(u)
    assert 0 < rho_min <= min(u,r-fine) < rho_min+STEP
    assert rho_min <= rho_max <= u < rho_max+STEP
    c = Q(125,7)*k
    weight = c*(1-SLOPE*rho_max-OFFSET)
    assert 0 < SLOPE*rho_max+OFFSET < Q(1,5)
    common = -2*A+lower/2+2*OFFSET
    # A packing secant for [0, fine]. Use the exact first (capped) floor.
    # The second branch eliminates f with its secant cost.
    secant = J*(r-fine)-penalty
    assert secant > 0
    branches = [(common+2*SLOPE*rho_max, -Q(1,2), weight),
                (common+2*SLOPE*(r-STEP), 2*SLOPE-Q(1,2),
                 min(weight, secant/(2*SLOPE)))]
    gaps = [signed_test(beta, gamma, w, slack, K, upper)
            for beta, gamma, w in branches]
    points = {i*STEP for i in range(rho_min//STEP,rho_max//STEP+1)}
    assert min(points) == rho_min and max(points) == rho_max
    assert len(points) == (rho_max-rho_min)//STEP+1
    return dict(row, method="first-order marked cost and two signed witnesses",
                witness_trace_reserve=str(trace_reserve), witness_cut_reserve=str(cut_reserve),
                fine_f_cap=str(fine), rho_range=list(map(str,(rho_min,rho_max))),
                affine_sign=str(min(sign for sign,_ in gaps)),
                squared_gap=str(min(gap for _,gap in gaps))), points, gaps

SIGNED_START = Q(1621, 4000)
MARKED_START = Q(11, 25)
BARE_START = Q(471, 1000)
PHYSICAL_END = 4*A

def schedule():
    yield SIGNED_START, Q(".406"), Q(".229")
    for i in range(406, 440):
        lower, upper = i*STEP, (i+1)*STEP
        yield lower, upper, floor_grid((1-A-upper)/2)
    for line in (
        ".440 .442 .211",
        ".442 .450 .207",
        ".450 .460 .202",
        ".460 .471 .1965",
    ):
        yield tuple(map(Q, line.split()))


def bare_tail():
    u = Q(393, 2000)
    counts = count_guards(u)
    assert 1-A-u-PHYSICAL_END > 0
    assert all((n-2)*(n-3) >= 0 for n in range(5))
    derivative = Q(25, 12)*BARE_START-2*u
    assert derivative > 0
    minimum_excess = 2*u*(1-A-u-BARE_START)-budget(BARE_START)
    assert minimum_excess == Q(1013, 24000000) > MARGIN
    return dict(closed_y=list(map(str, (BARE_START, PHYSICAL_END))),
                reference_mark=str(u), count_reserves=list(map(str, counts)),
                minimum_excess=str(minimum_excess), derivative_minimum=str(derivative))


def verify_high_square_cube():
    # Multi-affinity reduces four squares in [1/2,1] and the fifth
    # in [0,1] to vertices.
    values = []
    for n in range(5):
        for fifth in (0, 1):
            squares = [Q(1)]*n+[Q(1, 2)]*(4-n)+[Q(fifth)]
            values.append((sum(squares)-2)**2+2-sum(t*t for t in squares))
    assert min(values) == Q(1, 2)


def replay(bands=None):
    assert A == Q(17, 125) and PHYSICAL_END == Q(68, 125)
    verify_high_square_cube()
    bands = list(schedule()) if bands is None else bands
    donor["closed_partition"]([row[:2] for row in bands], SIGNED_START, BARE_START)
    panels, points, gaps = [], set(), []
    signed_y, marked_y = [], []
    for lower, upper, u in bands:
        row, used, checks = panel(lower, upper, u)
        panels.append(row)
        points.update(used)
        gaps.extend(checks)
        (signed_y if used else marked_y).append((lower, upper))
    donor["closed_partition"](signed_y, SIGNED_START, MARKED_START)
    donor["closed_partition"](marked_y, MARKED_START, BARE_START)
    phases = [(rho, *phase(rho)) for rho in sorted(points)]
    tail = bare_tail()
    assert panels[-1]["closed_y"][1] == tail["closed_y"][0]
    return {
        "trial": str(TRIAL),
        "A": str(A),
        "original_mark": "5427/20000",
        "closed_y": list(map(str, (SIGNED_START, PHYSICAL_END))),
        "strict_budget_excess_lower": str(MARGIN),
        "closed_chain": [list(map(str, bounds)) for bounds in (
            (SIGNED_START, MARKED_START), (MARKED_START, BARE_START),
            (BARE_START, PHYSICAL_END),
        )],
        "panels": panels,
        "signed_panels": len(signed_y),
        "marked_panels": len(marked_y),
        "signed_quadratics": len(gaps),
        "minimum_affine_sign": str(min(sign for sign, _ in gaps)),
        "minimum_squared_gap": str(min(gap for _, gap in gaps)),
        "phase": {
            "distinct_floors": len(phases),
            "rho_range": list(map(str, (min(points), max(points)))),
            "ceiling": str(max(row[2] for row in phases)),
            "tiles": sum(row[3] for row in phases),
            "maximum_ratio": max(row[1] for row in phases),
        },
        "tail": tail,
    }
