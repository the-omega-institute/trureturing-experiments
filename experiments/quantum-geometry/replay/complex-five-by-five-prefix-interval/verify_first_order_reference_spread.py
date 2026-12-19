"""Exact same-pencil reference exclusions using signed credit and both harmonics."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions.")

TRIAL = Q(3583, 250)
A = 3 - TRIAL / 5
YMAX = 4 * A
GAMMA = Q(25, 24)
JOIN = Q(4189, 10000)
SCALE = 10**12


def root_down(value):
    assert value >= 0
    return Q(isqrt(value.numerator*SCALE**2//value.denominator), SCALE)


def root_up(value):
    lower = root_down(value)
    return lower if lower**2 == value else lower+Q(1, SCALE)


def budget(y):
    return GAMMA*(YMAX**2-y*y)


def phase_mean(rho, n, x):
    return 1-(2*n+1)*rho+n*(4-rho)*x+(Q(n*n, 4)+Q(n, 4*(n-2)))*x*x


def phase_check(rho, D, n, bands=64):
    """Check the linear-fractional harmonic bound with its determinant penalty."""
    lower = Q(0)
    upper = D
    for _ in range(20):
        mid = (lower+upper)/2
        if phase_mean(rho, n, mid) < 0:
            lower = mid
        else:
            upper = mid
    best, count = None, 0
    curvature = Q(n*(n-2), 4)
    penalty = (n+1)/rho-1
    harmonic_root = root_down(Q(2*n))
    for i in range(bands):
        xl = lower+(D-lower)*i/bands
        xh = lower+(D-lower)*(i+1)/bands
        cap = phase_mean(rho, n, xh)
        if cap < 0:
            best = cap if best is None else max(best, cap)
            count += 1
            continue
        radius = root_up(cap/curvature)
        tl = max(Q(0), xl/(n-2)-radius)
        th = min(xh, xh/(n-2)+radius)
        if tl > th:
            continue
        base = 1+n*xh+Q(n*n, 4)*xh*xh-(1+n)*rho
        c = 1+n*xl/2
        p = root_down(1-xh)
        beta_sum = root_down(2-xh+2*p)
        stack = [(tl, th, 0)]
        while stack:
            lo, hi, depth = stack.pop()
            distance = max(Q(0), lo-xh/(n-2), xl/(n-2)-hi)
            M = cap-curvature*distance**2
            if M < 0:
                worst = M
            else:
                b = (n+1)*root_up(xh+root_up(xh*xh-lo*lo))/beta_sum
                emax = M/(2*n*p)
                worst = Q(0)
                if emax < rho and c > emax:
                    qmax = (M/harmonic_root+b*hi)/(c-emax)
                    denominator = c*c-n*qmax*qmax/penalty
                    if denominator > 0:
                        coefficient = n/denominator
                        bend = Q(n*n, 4)-coefficient*b*b

                        # The bound is convex in the mean for each fixed imbalance.
                        def bound(m):
                            alpha = m/harmonic_root
                            t = max(lo, min(hi, coefficient*alpha*b/bend)) if bend > 0 else hi
                            return base-Q(n*n, 4)*t*t+coefficient*(alpha+b*t)**2-m

                        worst = max(bound(Q(0)), bound(M))
            if worst < 0:
                best = worst if best is None else max(best, worst)
                count += 1
            elif depth < 6:
                mid = (lo+hi)/2
                stack.extend([(lo, mid, depth+1), (mid, hi, depth+1)])
            else:
                return None
    assert best is not None and count > 0
    return best, count


@lru_cache(maxsize=None)
def phase_floor(rho):
    D = Q('.505')*rho+Q('.00025')
    assert 0 < D < Q(1, 5)
    center = int(Q(14, 3)/rho-3+Q(1, 2))
    choices = sorted(range(max(3, center-12), center+5), key=lambda n: (abs(n-center+8), n))
    for n in choices:
        result = phase_check(rho, D, n)
        if result is not None:
            return D, n, *result
    return None


def guards(y, u, v):
    old_v = Q(9, 40)
    assert 0 < v <= old_v < Q(1, 3)
    assert 0 < u < Q(1, 2) and 0 < y < JOIN < YMAX
    reciprocal = []
    for w, low in ((old_v, Q(0)), (v, y)):
        cap = 2+3/w
        floors = []
        for units in range(6):
            r = 5-units
            q = Q(2-units, r-1) if units < 2 else Q(r)/(cap-units)
            floors.append(units*(units-1)-4*units+6+2*r*(units-2)*q+r*(r-1)*q*q)
        assert min(floors) == 6*w*w
        reciprocal.append(min(floors)-budget(low))
    vertices = product(*([(Q(1, 2), Q(1))]*4+[(Q(0), Q(1))]))
    four_floor = min((sum(xs)-2)**2+2-sum(x*x for x in xs) for xs in vertices)
    assert four_floor == Q(1, 2)
    old = 2+1/(9*(3+2*old_v))
    k = 1/(9*(3+2*v))
    P = (2+k)*u
    values = {
        'count_above_two': 1-A-A/u,
        'count_below_four': 1+A-A/u,
        'old_reciprocal': reciprocal[0],
        'reciprocal': reciprocal[1],
        'marked_residual': 1-A-u-JOIN,
        'mark_trace': old*u*(1-A-u-3*y/4)-budget(y),
        'mark_trace_derivative': 2*GAMMA*y-3*old*u/4,
        'perpendicular_gram': Q(3, 4)**2+Q(23, 50)**2+(Q(3, 4)+Q(23, 50))**2/3-Q(5, 4),
        'perpendicular_trace': 3-A-Q(23, 50)*JOIN-Q(13, 5),
        'perpendicular_residual': 1-A-Q(1, 2)-JOIN/2,
        'perpendicular_derivative': 2*GAMMA*y-old/4,
        'four_high': four_floor-budget(y),
        'minus_slack_derivative': 2*GAMMA*y-P,
        'residual_below_one': 1-budget(y)/P,
    }
    for t in (Q(1, 5), Q(1, 2)):
        values[f'perpendicular_at_{t}'] = old*t*(1-A-t-y/2)-budget(y)
    assert min(values.values()) > 0, values
    return values

def quadratic_min(a, b, c, lo, hi):
    assert a > 0 and lo <= hi
    x = max(lo, min(hi, -b/(2*a)))
    return (a*x+b)*x+c


def floor_e12(x):
    return x*SCALE//1


def cover(lower, upper, mark, reciprocal, f_cap):
    assert 0 < lower < upper <= JOIN
    u = mark
    k = 1/(9*(3+2*reciprocal))
    c = Q(125, 7)*k
    p, j, m = (2+k)*u, 2+k*(1+2*u), 5*k*u/2
    R0 = lambda y: 1-A-u-y
    h = lambda y: 3-A-y
    K = lambda y: p+m*h(y)
    S = lambda y: budget(y)-K(y)*R0(y)
    rmax = budget(lower)/p

    coarse = Q(13, 100)
    assert 0 < f_cap <= coarse < min(u, Q(1, 3), R0(upper))
    g = guards(lower, u, reciprocal)
    # For f >= coarse, the extreme undeleted list changes at R = 2*coarse.
    # The baseline cost on both sides has its minimum at that transition.
    g.update({
        "coarse_f_left_slope_negative": -(2*(u+2*coarse-1)+k*(coarse**2*(1+u)+2*coarse*u)),
        "coarse_f_right_slope_positive": p+j*coarse,
        "coarse_f_excess": 2*p*coarse+j*coarse**2-budget(lower),
        "two_f_cap_below_residual": R0(upper)-2*f_cap,
        "first_order_principal_denominator": 8-(2+u+rmax+8*coarse),
        "delta_retained": Q(5, 6)-m*Q(2, 5)*rmax/lower,
        "packing_derivative": (j-m)*(R0(upper)-2*f_cap)-m*h(lower),
        "minus_improved_slack_derivative": 2*GAMMA*lower-m*R0(lower)-K(lower),
        "improved_slack_positive": S(upper),
    })
    # Lower bound with f >= f_cap using baseline packing at f_cap and
    # first-order credit at coarse. The expression increases with R.
    residual_offset, trace_offset = 1-A-u, 3-A
    g["fine_f_excess"] = quadratic_min(
        GAMMA+m,
        -p-j*f_cap-m*(residual_offset+trace_offset-2*coarse),
        p*residual_offset+j*f_cap*(residual_offset-f_cap)
        +m*(residual_offset-coarse)*(trace_offset-coarse)-budget(Q(0)),
        lower, upper,
    )
    assert min(g.values()) > 0, (lower, upper, mark, {key: str(value) for key, value in g.items() if value <= 0})

    def strip(yl, yh, zl, zh):
        sl, kl = S(yl), K(yh)
        R = R0(yh)+zl
        available = sl-kl*zl
        assert 0 < R < 1 and available >= 0 and 0 <= zl < zh <= sl/kl < yl
        coeff = (j-m)*R-m*h(yl)
        disc = coeff*coeff-4*(j-m)*available
        b = f_cap
        if disc > 0:
            guess = (coeff-root_down(disc))/(2*(j-m))+Q(1, SCALE)
            if guess < b:
                assert guess > 0 and guess*(coeff-(j-m)*guess) > available
                b = guess
        rho = Q(10**5*min(u, R-b)//1, 10**5)
        assert 0 < rho <= u
        D = Q(101, 200)*rho+Q(1, 4000)
        assert 0 < D < Q(1, 5)
        w = c*(1-D)
        const = w*(-2*A+yl/2+2*D)-sl
        slope = kl-w/2
        assert slope > 0
        if const+slope*zl <= 0:
            return None
        a = slope*slope+Q(5, 4)*w*w
        b_lin = 2*const*slope-Q(5, 2)*w*w*yh
        gap = quadratic_min(a, b_lin, const**2, zl, zh)
        if gap <= Q(1, 10**10):
            return None
        assert const+slope*zh < Q(1, 2)
        assert Q(5, 4)*w*w*zh*(2*yh-zh) < Q(1, 4)
        return yl, yh, zl, zh, rho, D, gap

    def band(yl, yh):
        cap = S(yl)/K(yh)
        stack, rows = [(Q(0), cap, 0)], []
        while stack:
            zl, zh, depth = stack.pop()
            row = strip(yl, yh, zl, zh)
            if row is not None:
                rows.append(row)
            elif depth < 7:
                zm = (zl+zh)/2
                stack.extend([(zm, zh, depth+1), (zl, zm, depth+1)])
            else:
                return None
        assert rows[0][2] == 0 and rows[-1][3] == cap
        assert all(left[3] == right[2] for left, right in zip(rows, rows[1:]))
        return rows

    stack, bands, rows = [(lower, upper, 0)], [], []
    while stack:
        yl, yh, depth = stack.pop()
        strips = band(yl, yh)
        if strips is not None:
            bands.append((yl, yh, len(strips)))
            rows.extend(strips)
        else:
            assert depth < 8, (lower, upper, u, yl, yh)
            ym = (yl+yh)/2
            stack.extend([(ym, yh, depth+1), (yl, ym, depth+1)])
    assert bands[0][0] == lower and bands[-1][1] == upper
    assert all(left[1] == right[0] for left, right in zip(bands, bands[1:]))

    # Run the pinned both-harmonic proof only after the scalar cover succeeds.
    phase_proofs = {}
    for rho in sorted({row[4] for row in rows}):
        proof = phase_floor(rho)
        assert proof is not None, (rho, mark)
        D, n, ceiling, tiles = proof
        assert D == Q(101, 200)*rho+Q(1, 4000) and ceiling < 0
        phase_proofs[rho] = (D, n, ceiling, tiles)

    min_row = min(rows, key=lambda row: row[-1])
    phase_ceiling = 1+floor_e12(max(phase[2] for phase in phase_proofs.values()))
    margin = floor_e12(min_row[-1])
    assert phase_ceiling < 0 < margin
    encoded = json.dumps([list(map(str, (*row, *phase_proofs[row[4]][1:]))) for row in rows])
    return {
        "closed_y": list(map(str, (lower, upper))),
        "reference_mark": str(mark),
        "reciprocal_parameter": str(reciprocal),
        "fine_f_cap": str(f_cap),
        "guards": {key: str(value) for key, value in g.items()},
        "closed_y_bands": [list(map(str, band)) for band in bands],
        "z_strips": len(rows),
        "phase_proofs": len(phase_proofs),
        "phase_tiles": sum(proof[3] for proof in phase_proofs.values()),
        "phase_ratios": sorted({proof[1] for proof in phase_proofs.values()}),
        "phase_ceiling_e12": phase_ceiling,
        "paired_floor_e12": margin,
        "weakest_strip": list(map(str, min_row[:-1])),
        "strips_sha256": sha256(encoded.encode()).hexdigest(),
    }


def replay():
    tail = Path(__file__).with_name("reference-spread.exact.json").read_bytes()
    tail_sha = sha256(tail).hexdigest()
    assert tail_sha == "5b3957e58f58043e02758bf0ce4eb098b264a589ccae2bb8a5514487652fa8c1"
    inherited = json.loads(tail)
    assert Q(inherited["trial"]) == TRIAL and Q(inherited["closed_y"][0]) == JOIN
    assert Q(inherited["closed_y"][1]) == YMAX
    parameters = (
        (".365", ".375", ".265", ".163", ".095"),
        (".375", ".389", ".255", ".159", ".085"),
        (".389", ".400", ".235", ".153", ".080"),
        (".400", ".4189", ".240", ".148", ".080"),
    )
    covers = [cover(*map(Q, row)) for row in parameters]
    assert all(left["closed_y"][1] == right["closed_y"][0] for left, right in zip(covers, covers[1:]))
    assert Q(covers[-1]["closed_y"][1]) == JOIN
    return dict(trial=str(TRIAL), original_mark="5427/20000",
                closed_y=[covers[0]["closed_y"][0], inherited["closed_y"][1]],
                physical_q="0 <= q <= 1-f", physical_L="all physical L",
                shared_face=str(JOIN), tail_sha256=tail_sha, covers=covers)


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
