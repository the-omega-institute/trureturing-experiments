"""Verify the closed 14.332 spread exclusion using the 4749/20000 reference."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

TRIAL = Q(3583, 250)
A = 3 - TRIAL / 5
YMAX = 4 * A
K0 = 2 + Q(20, 621)
GAMMA = Q(25, 24)
GRID = 10**14
E12 = 10**12
TAIL_SHA = "7acc9797d349881804f5f33a180d86117172b748769b8ee267560e10b03983aa"


def fractions(words):
    return tuple(map(Q, words.split()))


@dataclass(frozen=True)
class Mark:
    t: Q
    v: Q

    @property
    def k(self):
        return 1 / (9 * (3 + 2 * self.v))

    @property
    def c(self):
        return self.k * Q(125, 7)

    @property
    def p(self):
        return (2 + self.k) * self.t

    @property
    def j(self):
        return 2 + self.k * (1 + 2 * self.t)

    def residual(self, y):
        return 1 - A - self.t - y

    def slack(self, y):
        return budget(y) - self.p * self.residual(y)


MARK = Mark(Q(4749, 20000), Q(139, 1000))
Y_EDGES = fractions(".4189 .418902 .418907 .418917 .41894 .419 .41912 .41934 .4197 .42025 .4209 .4218 .423 .4248 .43 .435")


def budget(y):
    return GAMMA * (YMAX - y) * (YMAX + y)


def defect(xs):
    return (sum(xs) - 2)**2 + 2 - sum(x*x for x in xs)


def reciprocal_minimum(v):
    cap = 2 + 3 / v
    floors = [Q(1), Q(2, 3), *(defect([Q(1)] * i + [(5-i)/(cap-i)] * (5-i))
                              for i in range(2, 5)), Q(6)]
    assert cap >= 13
    assert min(floors) == 6 * v*v
    return min(floors)


def guards(mark, y):
    t = mark.t
    assert 0 < y < YMAX and 0 < t < Q(1, 2)
    assert K0 == 2 + 1 / (9 * (3 + 2 * Q(9, 40)))
    assert mark.k == 24 * 6 / (3 + 2 * mark.v) * Q(1, 6)**4
    assert mark.c == 24 * 6 / (3 + 2 * mark.v) * Q(5, 6)**4 / 35
    for j in range(6):
        x = [1]*j + [0]*(5-j)
        assert defect(x) >= 2 * (0, 0, 0, 0, 1, 5)[j] - 4 * int(j == 5) >= 0
    for j in range(5):
        assert (j-2)*(j-3) >= 0
        assert (0, 0, 0, 1, 4)[j] >= j - 2
    return {
        "count_above_two": 1 - A - A/t,
        "count_below_four": 1 + A - A/t,
        "old_reciprocal": reciprocal_minimum(Q(9, 40)) - budget(0),
        "new_reciprocal": reciprocal_minimum(mark.v) - budget(y),
        "mark_trace": K0*t*(1-A-t-3*y/4) - budget(y),
        "mark_trace_derivative": 2*GAMMA*y - 3*K0*t/4,
        "trace_gram": Q(3,4)**2 + Q(23,50)**2 + (Q(3,4)+Q(23,50))**2/3 - Q(5,4),
        "perpendicular_trace": 3-A-Q(23,50)*YMAX-Q(13,5),
        "perpendicular_residual": 1-A-Q(1,2)-YMAX/2,
        "perpendicular_at_1/5": K0*Q(1,5)*(1-A-Q(1,5)-y/2)-budget(y),
        "perpendicular_at_1/2": K0*Q(1,2)*(1-A-Q(1,2)-y/2)-budget(y),
        "perpendicular_derivative": 2*GAMMA*y-K0/4,
        "four_high": min(map(defect, product(*([(Q(1,2), 1)]*4+[(0, 1)]))))-budget(y),
        "residual_positive": mark.residual(YMAX),
        "residual_below_one": 1-budget(y)/mark.p,
        "slack_decreases": 2*GAMMA*y-mark.p,
    }


def root_interval(number):
    assert number >= 0
    scaled = number * GRID**2
    index = isqrt(scaled.numerator // scaled.denominator)
    lo, hi = Q(index, GRID), Q(index+1, GRID)
    assert lo*lo <= number < hi*hi
    return lo, hi


def quadratic(a, b, c, lo, hi, maximize):
    assert lo <= hi
    points = [lo, hi]
    if (maximize and a < 0) or (not maximize and a > 0):
        vertex = -b / (2*a)
        if lo < vertex < hi:
            points.append(vertex)
    return (max if maximize else min)((a*t+b)*t+c for t in points)


def hmean(n, rho, x):
    return 1 - (2*n+1)*rho + n*x*(4-rho+(Q(n,4)+Q(1,4*(n-2)))*x)


def bisect_first_true(high, predicate):
    assert high > 0 and not predicate(0) and predicate(high)
    low = 0
    while high-low > 1:
        mid = (low+high)//2
        if predicate(mid):
            high = mid
        else:
            low = mid
    return high


def harmonic_bound(n, rho, g, d):
    # On a tile with X in [xl,xh], m in [0,M] and t in [lo,hi],
    # compute an outward bound on the harmonic term for fixed m.
    count = 0
    worst = None
    kappa = Q(n*(n-2), 4)
    sqrt_n = root_interval(Q(2*n))[0]
    x_bands = 64
    for i in range(x_bands):
        xl = g + (d-g)*i/x_bands
        xh = g + (d-g)*(i+1)/x_bands
        unconstrained = hmean(n, rho, xh)
        if unconstrained < 0:
            count += 1
            worst = unconstrained if worst is None else max(worst, unconstrained)
            continue
        radius = root_interval(unconstrained/kappa)[1]
        left = max(0, xl/(n-2)-radius)
        right = min(xh, xh/(n-2)+radius)
        if right < left:
            continue
        p_floor = root_interval(1-xh)[0]
        assert p_floor > 0 and sqrt_n > 0
        beta_numerator = (n+1)*root_interval(2*xh)[1]/(2-xh)
        constant = 1+n*xh+Q(n*n,4)*xh*xh-(1+n)*rho
        tiles = [(left, right, 0)]
        while tiles:
            lo, hi, depth = tiles.pop()
            distance = max(0, lo-xh/(n-2), xl/(n-2)-hi)
            M = unconstrained-kappa*distance*distance
            maximum = M
            if M >= 0:
                denominator = 1+n*xl/2-M/(2*n*p_floor)
                if denominator <= 0:
                    return None
                alpha = M/(sqrt_n*denominator)
                beta = beta_numerator/denominator
                maximum = quadratic(n*beta*beta-Q(n*n,4), 2*n*alpha*beta,
                                    constant+n*alpha*alpha-M,
                                    lo, hi, True)
                zero_beta = beta_numerator/(1+n*xl/2)
                zero = quadratic(n*zero_beta**2-Q(n*n,4), Q(0), constant, lo, hi, True)
                if zero >= 0:
                    return None
                maximum = max(maximum, zero)
            if maximum >= 0:
                if depth >= 9:
                    return None
                mid = (lo+hi)/2
                tiles.extend(((lo, mid, depth+1), (mid, hi, depth+1)))
            else:
                count += 1
                worst = maximum if worst is None else max(worst, maximum)
    assert count > 0 and worst < 0
    return worst, count


@lru_cache(maxsize=None)
def deficit_floor(mark, rho):
    assert 0 < rho <= mark.t
    d = Q(101,200)*rho - (Q(39,50000) if rho >= Q(117,500) else Q(41,50000))
    window, grid = 5, 10**9
    center = floor(Q(14,3)/rho-Q(5,2))
    phases = sorted(range(center-window, center+window+1), key=lambda n: abs(n-center))
    lower = []
    for n in phases:
        assert n > 2
        index = bisect_first_true(grid, lambda i: hmean(n, rho, Q(i,grid)) >= 0) - 1
        endpoint = Q(index, grid)
        assert hmean(n, rho, endpoint) < 0
        lower.append(endpoint)
    g = max(lower)
    assert 0 < g < d <= Q(1,5)
    for n in phases:
        cert = harmonic_bound(n, rho, g, d)
        if cert is not None:
            maximum, tiles = cert
            return d, maximum, tiles, n
    raise AssertionError(("harmonic comparison", mark, rho, g, d))


def strip(mark, yl, yh, zl, zh):
    assert yl <= yh and 0 <= zl < zh <= mark.slack(yl)/mark.p < yl
    R = mark.residual(yh)+zl
    avail = mark.slack(yl)-mark.p*zl
    assert 0 < R < 1 and avail >= 0
    grid = 10**8
    last_below_peak = ceil(grid*R/2)-1
    # The packed product is increasing on the entire searched grid.
    index = bisect_first_true(last_below_peak,
                              lambda i: mark.j*Q(i,grid)*(R-Q(i,grid)) > avail)
    f = Q(index, grid)
    assert 2*f < R and mark.j*f*(R-f) > avail
    rho_grid = 10**5
    rho = Q(floor(rho_grid*min(mark.t, R-f)), rho_grid)
    d, phase, tiles, n = deficit_floor(mark, rho)

    w = mark.c*(1-d)
    offset = w*(-2*A+yl/2+2*d)-mark.slack(yl)
    slope = mark.p-w/2
    assert slope > 0
    if offset+slope*zl <= 0:
        return None
    squared = quadratic(slope*slope+Q(5,4)*w*w,
                        2*offset*slope-Q(5,2)*w*w*yh, offset*offset, zl, zh, False)
    if squared <= Q(1, 10**10):
        return None
    assert offset+slope*zh < Q(1,2) and Q(5,4)*w*w*zh*(2*yh-zh) < Q(1,4)
    return squared, phase, tiles, rho, d, n


def cover(mark, edges):
    start, end = edges[0], edges[-1]
    all_guards = {str(y): guards(mark, y) for y in (start, end)}
    assert all(min(xs.values()) > 0 for xs in all_guards.values())
    all_rows, band_rows = [], []
    face_values = {start: [], end: []}
    for yl, yh in zip(edges, edges[1:]):
        cap = mark.slack(yl)/mark.p
        assert yl < yh and 0 < cap < yl
        todo = [(Q(0), cap, 0)]
        pos, count = Q(0), 0
        while todo:
            zl, zh, depth = todo.pop()
            assert pos == zl
            row = strip(mark, yl, yh, zl, zh)
            if row is None:
                assert 0 <= depth < 14, (yl, yh, zl, zh, depth)
                mid = (zl+zh)/2
                todo.extend(((mid, zh, depth+1), (zl, mid, depth+1)))
            else:
                all_rows.append((*row, yl, yh, zl, zh))
                for face in (yl, yh):
                    if face in face_values:
                        face_values[face].append(row[0])
                pos, count = zh, count+1
        assert pos == cap
        band_rows.append((str(yl), str(yh), count))
    gap, phase, tiles, rho, d, n, yl, yh, zl, zh = min(all_rows)
    pair_floor = floor(E12*gap)
    phase_ceiling = ceil(E12*max(row[1] for row in all_rows))
    assert pair_floor > 0 and phase_ceiling < 0
    return {
        "closed_y": list(map(str, (start, end))), "mark": str(mark.t), "reciprocal": str(mark.v),
        "k": str(mark.k), "c": str(mark.c), "bands": band_rows, "strips": len(all_rows),
        "phase_tiles": sum(row[2] for row in all_rows), "phase_ceiling_e12": phase_ceiling,
        "paired_gap_floor_e12": pair_floor,
        "face_gap_floors_e12": {str(y): floor(E12*min(values)) for y, values in face_values.items()},
        "worst_pair_tile": list(map(str, (yl, yh, zl, zh, rho, d, n))),
        "guards": {y: {k: str(v) for k,v in xs.items()} for y,xs in all_guards.items()},
    }


def tail_check(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == TAIL_SHA
    tail = json.loads(raw)
    assert Q(tail["trial"]) == TRIAL
    assert tuple(map(Q, tail["reference_y"])) == (Y_EDGES[-1], Q(447,1000))
    assert tuple(map(Q, tail["outer_y"])) == (Q(447,1000), YMAX)
    assert Q(tail["original_mark"]) == Q(5427,20000)
    assert Q(tail["f_cut"]) == Q(173,1250)
    assert Q(tail["main_y_intervals"][0][0]) == 0
    assert Q(tail["main_y_intervals"][-1][-1]) == Y_EDGES[-1]
    assert all(left[-1] == right[0] for left,right in zip(tail["main_y_intervals"],
                                                         tail["main_y_intervals"][1:]))
    return {
        "fixture_sha256": TAIL_SHA, "shared_face": str(Y_EDGES[-1]), "outer_y": str(YMAX),
        "reference_mark": tail["reference_mark"], "original_mark": tail["original_mark"],
        "original_f_cut": tail["f_cut"],
        "face_gap": str(min(Q(tail["gaps"][f"reference_strip_{i}_latitude_gap"]) for i in (1,2))),
    }


def replay():
    here = Path(__file__).resolve().parent
    reference = cover(MARK, Y_EDGES)
    tail = tail_check(here / "high-spread-and-f-tail.exact.json")
    assert Q(reference["closed_y"][1]) == Q(tail["shared_face"])
    return dict(trial=str(TRIAL), closed_y=[reference["closed_y"][0], tail["outer_y"]],
                physical_q="0 <= q <= 1-f", physical_L="all physical L",
                reference=reference, tail=tail)


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, sort_keys=True))
