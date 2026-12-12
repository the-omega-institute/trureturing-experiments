"""Verify the full-spread exclusion with a stronger low-spread bound."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

A, TRIAL, SCALE = Q("0.134"), Q("14.33"), 10**12


def root_floor(x):
    return Q(isqrt(x.numerator*SCALE**2 // x.denominator), SCALE)


def root_ceiling(x):
    r = root_floor(x)
    return r if r*r == x else r+Q(1, SCALE)


def extreme(a, b, c, left, right, maximum=False):
    values = [a*left*left+b*left+c, a*right*right+b*right+c]
    if a != 0 and left < -b/(2*a) < right:
        values.append(c-b*b/(4*a))
    return (max if maximum else min)(values)


def minimum(fun, left, right):
    low, high = fun(left), fun(right)
    mid = fun((left+right)/2)
    # Translate and scale the quadratic to the unit interval.
    a = 2*(low+high-2*mid)
    return extreme(a, high-low-a, low, Q(0), Q(1))


def split(lo, hi):
    mid = (lo+hi)/2
    return (lo, mid), (mid, hi)


def closed_partition(faces, lo, hi):
    assert faces and faces[0][0] == lo and faces[-1][1] == hi
    assert all(left < right for left, right in faces)
    assert all(a[1] == b[0] for a, b in zip(faces, faces[1:]))


def reciprocal_value(v, units):
    remaining = 5-units
    minimum_square = Q(remaining)/(2+3/v-units)
    if remaining > 1 and units < 2:
        minimum_square = max(minimum_square, Q(2-units, remaining-1))
    r = remaining
    x = minimum_square
    return units*(units-1)-4*units+6 + 2*r*(units-2)*x + r*(r-1)*x*x


def phase_with_ratio(rho, D, n):
    """Bound the determinant via both harmonics on closed (X,t) rectangles."""
    curvature = Q(n*(n-2), 4)
    penalty = (n+1)/rho-1
    harmonic_scale = root_floor(Q(2*n))

    def envelope(x):
        return 1-(2*n+1)*rho + n*(4-rho)*x + (Q(n*n, 4)+Q(n, 4*(n-2)))*x*x

    assert n > 2 and 0 < rho < 1 and envelope(Q(0)) < 0
    left, right = Q(0), D
    for _ in range(14):
        mid = (left+right)/2
        if envelope(mid) < 0:
            left = mid
        else:
            right = mid
    ceiling, tiles = envelope(left), 1
    assert ceiling < 0
    x_faces = [(Q(0), left)] if left > 0 else []
    for i in range(48):
        xl, xh = (left+(D-left)*j/48 for j in (i, i+1))
        x_faces.append((xl, xh))
        cap = envelope(xh)
        if cap < 0:
            ceiling, tiles = max(ceiling, cap), tiles+1
            continue
        # m >= 0 forces t into this outward interval.
        radius = root_ceiling(cap/curvature)
        tl = max(Q(0), xl/(n-2)-radius)
        th = min(xh, xh/(n-2)+radius)
        if tl > th:
            continue
        base = 1+n*xh+Q(n*n, 4)*xh*xh-(1+n)*rho
        C = 1+n*xl/2
        pmin = root_floor(1-xh)
        beta_min = root_floor(2-xh+2*pmin)
        intervals = [(tl, th, 0)]
        t_faces = []
        while intervals:
            lo, hi, depth = intervals.pop()
            distance = max(Q(0), lo-xh/(n-2), xl/(n-2)-hi)
            mcap = cap-curvature*distance**2
            worst = mcap
            if mcap >= 0:
                emax = mcap/(2*n*pmin)
                if emax < min(C, rho):
                    slope = (n+1)*root_ceiling(xh+root_ceiling(xh*xh-lo*lo))/beta_min
                    qmax = (mcap/harmonic_scale+slope*hi)/(C-emax)
                    divisor = C*C-n*qmax*qmax/penalty
                    if divisor > 0:
                        weight = n/divisor
                        # Convexity in m permits the two endpoint checks.
                        worst = max(
                            extreme(weight*slope*slope-Q(n*n, 4),
                                    2*weight*slope*alpha,
                                    base+weight*alpha*alpha-m, lo, hi, maximum=True)
                            for m in (Q(0), mcap) for alpha in (m/harmonic_scale,)
                        )
            if worst < 0:
                ceiling, tiles = max(ceiling, worst), tiles+1
                t_faces.append((lo, hi))
            elif depth == 8:
                return None
            else:
                intervals.extend((a, b, depth+1) for a, b in split(lo, hi))
        if tl == th:
            assert t_faces == [(tl, th)]
        else:
            closed_partition(sorted(t_faces), tl, th)
    closed_partition(x_faces, Q(0), D)
    return ceiling, tiles


@lru_cache(maxsize=None)
def phase(rho):
    D = Q(101, 200)*rho+Q(1, 4000)
    assert 0 < D < Q(1, 5)
    for n in range(8, 27):
        if (2*n+1)*rho <= 1:
            continue
        result = phase_with_ratio(rho, D, n)
        if result is not None:
            return n, *result
    raise ValueError(("phase", str(rho)))


def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)


COARSE = Q(".17")
FINE = Q(".085")
DELTA_TOP = Q(".04")
EARLY_GAIN = Q(9, 10)
GAIN = Q(4, 3)
MARGIN = Q(1, 10000)
WITNESS_P, WITNESS_Q = Q(4, 5), Q(39, 100)
OLD_V = Q(9, 40)
OLD_K = 1/(9*(3+2*OLD_V))
BARE_END = Q(".110")
BANDS = [tuple(map(Q, row.split())) for row in (
    ".110 .135 .370",
    ".135 .155 .366",
    ".155 .175 .358",
    ".175 .195 .350",
    ".195 .202 .345",
    ".202 .212 .339",
    ".212 .222 .334",
    ".222 .232 .328",
    ".232 .242 .324",
    ".242 .252 .319",
    ".252 .262 .315",
    ".262 .272 .312",
    ".272 .282 .307",
    ".282 .292 .303",
    ".292 .302 .298",
    ".302 .312 .294",
    ".312 .322 .290",
    ".322 .332 .283",
    ".332 .342 .278",
    ".342 .350 .273",
)]


def floor_e12(value):
    return int(value*SCALE//1)


def crossing(u):
    assert 0 < u < Q(1, 2)
    assert 3-A-A/u > 2 and 3+A*(1/u-1) < 4


def reciprocal(v, upper_budget):
    assert 0 < v <= OLD_V
    # For each unit count, reciprocal_value checks the larger of the reciprocal
    # floor and the reduced quadratic's stationary point, when applicable.
    assert min(reciprocal_value(v, count) for count in range(6)) == 6*v*v
    assert 6*v*v > upper_budget


def cover(lower, upper, u):
    gain = Q(6, 5) if lower < Q(".135") else GAIN
    fine = FINE
    if lower >= Q(".252"):
        fine = Q(".090")
    early_gain = Q(1) if lower >= Q(".312") else EARLY_GAIN
    crossing(u)
    v = root_floor(budget(lower)/6)+Q(1, SCALE)
    reciprocal(v, budget(lower))
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    P, J, M0 = (2+k)*u, 2+k*(1+2*u), 5*k*u/2

    def R0(y):
        return 1-A-u-y

    def h(y, alpha):
        return 3-A-y-2*alpha/(1+alpha)

    def coefficient(alpha):
        return M0*(1+alpha)

    M, Mearly = coefficient(gain), coefficient(early_gain)

    def K(y):
        return P+M*h(y, gain)

    def S(y):
        return budget(y)-K(y)*R0(y)

    rmax = budget(lower)/P
    assert 0 < fine < COARSE < min(u, R0(upper), Q(1, 3))
    assert 2*fine < R0(upper) and 0 < rmax < 1
    base_slope = 2*(u+2*COARSE-1)+k*(COARSE**2*(1+u)+2*u*COARSE)
    coarse_excess = 2*P*COARSE+J*COARSE**2-budget(lower)
    assert base_slope < 0 and coarse_excess > 0

    assert rmax+2*DELTA_TOP < 1 and P > 2*DELTA_TOP
    top_reserve = minimum(
        lambda y: P*R0(y)+2*DELTA_TOP*(1-R0(y)-DELTA_TOP)-budget(y),
        lower, upper,
    )
    assert top_reserve > 0
    max_small = max(u, rmax+DELTA_TOP)
    assert max_small <= 1/(1+gain)
    for f_cap, alpha in ((COARSE, early_gain), (fine, gain)):
        assert (2+u+rmax+8*f_cap)*(2+2*alpha) < 16
    delta_reserve = Q(5, 6)-2*M*rmax/(5*lower)
    assert delta_reserve > 0

    assert h(upper, early_gain) > COARSE
    assert J > M and 2*P > Mearly*(R0(lower)+h(lower, early_gain))

    def at_f(y, f):
        return (P*R0(y)+J*f*(R0(y)-f)
                +Mearly*(R0(y)-f)*(h(y, early_gain)-f)-budget(y))

    fine_reserve = min(minimum(lambda y: at_f(y, fine), lower, upper),
                       minimum(lambda y: at_f(y, R0(y)/2), lower, upper))
    assert fine_reserve > 0, (lower, upper, float(fine_reserve))

    assert K(upper) > 0
    assert (J-M)*(R0(upper)-2*fine)-M*h(lower, gain) > 0
    max_slack = -minimum(lambda y: -S(y), lower, upper)
    result = {
        "closed_y": [str(lower), str(upper)],
        "reference_mark": str(u),
        "reciprocal_parameter": str(v),
        "fine_f_cap": str(fine),
        "coarse_gram_gain": str(early_gain),
        "fine_gram_gain": str(gain),
        "coarse_f_excess_e12": floor_e12(coarse_excess),
        "fine_f_excess_e12": floor_e12(fine_reserve),
        "top_pair_excess_e12": floor_e12(top_reserve),
        "side_spread_reserve_e12": floor_e12(delta_reserve),
    }
    if max_slack < -MARGIN:
        return dict(result, branch="marked only", margin_e12=floor_e12(-max_slack))

    global_z_cap = max_slack/K(upper)
    assert 0 < global_z_cap < (1-WITNESS_P)*lower, (lower, upper, "z cap")
    assert WITNESS_P**2+WITNESS_Q**2+(WITNESS_P+WITNESS_Q)**2/3 > Q(5,4)
    low_square = Q(1, 4) if upper <= Q(1, 4) else Q(6, 25)
    trace_floor = 3-A-WITNESS_Q*upper
    assert trace_floor > 2+3*low_square
    for t in (low_square, Q(1, 2)):
        assert minimum(lambda y: (2+OLD_K)*t*(1-A-t-WITNESS_Q*y)-budget(y),
                       lower, upper) > 0
    # Multi-affinity at the 4-high cube vertices gives the bound 1/2.
    assert budget(lower) < Q(1, 2)

    rhos, rows = set(), []
    y_tiles = []
    panel_size = Q(1, 1000)
    n_y = (upper-lower)/panel_size
    assert n_y.denominator == 1
    for i in range(int(n_y)):
        yl = lower+i*panel_size
        yh = yl+panel_size
        y_tiles.append((yl, yh))
        slack = -minimum(lambda y: -S(y), yl, yh)
        if slack < -MARGIN:
            rows.append((yl, yh, 0, 0, 0, 0, 0))
            continue
        # A positive cap also handles the closed zero-slack face.
        cap = max(Q(0), slack)/K(yh)
        z_queue = [(Q(0), cap, 0)]
        z_faces = []
        while z_queue:
            zl, zh, depth = z_queue.pop()
            R = R0(yh)+zl
            available = slack-K(yh)*zl
            if available < -MARGIN:
                rows.append((yl, yh, zl, zh, 0, fine, 0))
                z_faces.append((zl, zh))
                continue
            linear = (J-M)*R-M*h(yl, gain)

            def packing(f):
                return f*(linear-(J-M)*f)

            assert linear > 2*(J-M)*fine
            top = fine
            if packing(top) > available >= 0:
                bottom = Q(0)
                for _ in range(12):
                    mid = (bottom+top)/2
                    if packing(mid) <= available:
                        bottom = mid
                    else:
                        top = mid
                assert packing(bottom) <= available < packing(top)

            f_queue, strip_rows = [(Q(0), top, 0)], []
            while f_queue:
                fl, fh, f_depth = f_queue.pop()
                credit = packing(fl)
                rho = Q(1000*min(u, R-fh)//1, 1000)
                assert rho > 0
                D = Q(101, 200)*rho+Q(1, 4000)
                weight = c*(1-D)
                constant = weight*(-2*A+yl/2+2*D)-slack+credit-MARGIN
                slope = K(yh)-weight/2
                radical = Q(5, 4)*weight*weight
                if credit-available > MARGIN:
                    strip_rows.append((fl, fh, Q(0)))
                elif min(constant+slope*zl, constant+slope*zh) > 0 and extreme(
                    slope*slope+radical, 2*constant*slope-2*radical*yh,
                    constant*constant, zl, zh,
                ) > 0:
                    strip_rows.append((fl, fh, rho))
                elif f_depth < 6:
                    f_queue.extend((a, b, f_depth+1) for a, b in reversed(split(fl, fh)))
                else:
                    break
            else:
                closed_partition([row[:2] for row in strip_rows], Q(0), top)
                rows.extend((yl, yh, zl, zh, *row) for row in strip_rows)
                rhos.update(row[2] for row in strip_rows if row[2])
                z_faces.append((zl, zh))
                continue

            assert depth < 14, (lower, upper, u, "cover", yl, yh, zl, zh)
            z_queue.extend((a, b, depth+1) for a, b in reversed(split(zl, zh)))

        if cap:
            closed_partition(z_faces, Q(0), cap)
        else:
            assert z_faces == [(0, 0)]
    closed_partition(y_tiles, lower, upper)
    assert rhos
    phases = [(rho, *phase(rho)) for rho in sorted(rhos)]
    return dict(
        result, branch="signed witnesses", margin_e12=floor_e12(MARGIN),
        y_tiles=len(y_tiles), z_strips=len({row[:4] for row in rows}),
        cells=len(rows), phase_floors=len(phases),
        phase_tiles=sum(row[3] for row in phases),
        phase_ceiling_e12=floor_e12(max(row[2] for row in phases))+1,
        cells_sha256=sha256(json.dumps([list(map(str, row)) for row in rows]).encode()).hexdigest(),
        slack_trace_reserve_e12=floor_e12((1-WITNESS_P)*lower-global_z_cap),
        perpendicular_trace_reserve_e12=floor_e12(trace_floor-2-3*low_square),
    )


def scalar_control(last_cover):
    lower, upper = map(Q, last_cover["closed_y"])
    y, z, u = Q(".345"), Q(".030"), Q(last_cover["reference_mark"])
    assert lower <= y <= upper
    v = Q(last_cover["reciprocal_parameter"])
    k = 1/(9*(3+2*v))
    h = 3-A-y
    R = 1-A-u-y+z
    P, M = (2+k)*u, 5*k*u/2
    rho = Q(1000*min(u, R)//1, 1000)
    D = Q(101, 200)*rho+Q(1, 4000)
    assert phase(rho)[1] < 0
    assert (P+M*((1+GAIN)*h-2*GAIN))*R < budget(y)
    root_arg = Q(5, 4)*z*(2*y-z)
    radical_lo = root_floor(root_arg)
    radical_hi = root_ceiling(root_arg)
    pair_affine = -2*A+(y-z)/2+2*D
    pair_weight = Q(125, 7)*k*(1-D)
    old_marked = P*R+M*R*h-budget(y)
    old_excess_upper = old_marked+pair_weight*max(Q(0), pair_affine-radical_lo)
    new_excess_lower = (old_marked+M*GAIN*R*(h-2)
                        +pair_weight*max(Q(0), pair_affine-radical_hi))
    assert old_excess_upper < -Q(7, 10000)
    assert new_excess_lower > Q(36, 10000)
    return {
        "y_z_f": [str(y), str(z), "0"],
        "reference_mark": str(u),
        "rho": str(rho),
        "old_signed_excess_upper": "-7/10000",
        "new_signed_excess_lower": "9/2500",
    }


def verify_low_spread():
    assert TRIAL == Q(1433, 100) == 5*(3-A)
    assert 4*A == Q(67, 125) and 3-A-Q(7, 20) > 2
    assert EARLY_GAIN <= 1 <= Q(6, 5) <= GAIN
    crossing(Q(2, 5))
    reciprocal(OLD_V, budget(Q(0)))
    bare_reserve = minimum(lambda y: (2+OLD_K)*Q(2, 5)*(1-A-Q(2, 5)-y)-budget(y),
                           Q(0), BARE_END)
    assert bare_reserve > MARGIN
    closed_partition([row[:2] for row in BANDS], BARE_END, Q(7, 20))
    rows = [cover(*row) for row in BANDS]
    witnesses = [row for row in rows if row["branch"] == "signed witnesses"]
    assert max(row["phase_ceiling_e12"] for row in witnesses) < 0
    return {
        "trial": str(TRIAL),
        "original_mark": str(Q(5427, 20000)),
        "closed_y": ["0", "7/20"],
        "inherited_upper": {"trial": "3583/250", "closed_y": ["7/20", "334/625"]},
        "scalar_control": scalar_control(rows[-1]),
        "bare_mark": {"closed_y": ["0", str(BARE_END)], "reference_mark": "2/5",
                      "margin_e12": floor_e12(bare_reserve)},
        "strict_budget_excess_lower_bound": str(MARGIN),
        "phase_ceiling_e12": max(row["phase_ceiling_e12"] for row in witnesses),
        "covers": rows,
    }


def replay():
    assert A == 3 - TRIAL / 5
    lower = verify_low_spread()
    high_path = Path(__file__).with_name("packed-reference-spread.exact.json")
    high_bytes = high_path.read_bytes()
    high_pin = sha256(high_bytes).hexdigest()
    assert high_pin == "1a41f8af37cb6218056603321950d49640fcb75ae6a4bc4c2704cbbeb77f434c"
    upper = json.loads(high_bytes)
    high_trial = Q(upper["trial"])
    high_a = 3 - high_trial / 5
    assert high_trial == Q(3583, 250) and Q(lower["trial"]) <= high_trial
    assert high_a == Q(167, 1250) <= A
    assert lower["original_mark"] == upper["original_mark"] == "5427/20000"
    lo, seam = map(Q, lower["closed_y"])
    hi_seam, hi = map(Q, upper["joined_closed_y"])
    assert lo == 0 and seam == hi_seam == Q(7, 20) and hi == 4*high_a
    return dict(trial=str(high_trial), original_mark=lower["original_mark"],
                closed_y=[str(lo), str(hi)], shared_face=str(seam),
                high_spread_fixture_sha256=high_pin, low_spread=lower)


if __name__ == "__main__":
    print(json.dumps(replay(), sort_keys=True, indent=2))
