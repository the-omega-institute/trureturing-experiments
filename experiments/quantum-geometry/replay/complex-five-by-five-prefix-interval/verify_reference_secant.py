"""Exact secant bounds for the reference crossing and two witnesses."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

SOURCE = Path(__file__).with_name("verify_full_spread.py")
SOURCE_SHA = "131811a02dd8b14839973dd8b1d7a6d1d7856f2a9380add61a3482737f611967"
source = SOURCE.read_bytes()
assert sha256(source).hexdigest() == SOURCE_SHA
tools = {"__name__": "full_spread_arithmetic"}
exec(compile(source, str(SOURCE), "exec"), tools)
quadratic_min = tools["minimum"]
quadratic_extreme = tools["extreme"]
floor_root = tools["root_floor"]
phase_with_ratio = tools["phase_with_ratio"]
reciprocal_value = tools["reciprocal_value"]
closed_partition = tools["closed_partition"]

A = Q(67, 500)
TRIAL = 5*(3-A)
MARGIN = Q(1, 500)
COARSE = Q(13, 100)
EARLY_GAIN = Q(6, 5)
GAIN = Q(4, 3)
TOP_PAIR_GAP = Q(1, 25)
WITNESS_TRACE = Q(39, 100)
PHASE_OFFSET = Q(1, 4000)
PHASE_STEP = Q(1, 1000)
Y_STEP = Q(1, 2000)
SCALE = 10**12

# Endpoints, crossing, fine cap, deficit slope. A zero slope uses the
# enhanced marked cost alone.
BANDS = [tuple(map(Q, row.split())) for row in (
    ".350 .360 .268 .090 .520",
    ".360 .370 .264 .090 .515",
    ".370 .380 .259 .085 .510",
    ".380 .390 .253 .080 .505",
    ".390 .400 .247 .078 .505",
    ".400 .410 .241 .075 .505",
    ".410 .420 .235 .070 .505",
    ".420 .430 .229 .070 .505",
    ".430 .440 .220 .070 0",
    ".440 .450 .218 .070 0",
    ".450 .460 .215 .070 0",
)]


def floor_scaled(x):
    return int(x*SCALE//1)


def budget(y):
    return Q(25, 24)*((4*A)**2-y*y)


def count_reserves(mark):
    assert 0 < mark < Q(1, 2)
    reserves = 1-A-A/mark, 1+A-A/mark
    assert min(reserves) > 0
    return list(map(str, reserves))


def floor_rho(x):
    return x//PHASE_STEP * PHASE_STEP


def affine_radical_test(beta, gamma, weight, slack, k_min, y_max):
    # For z > slack/k_min the marked z charge already passes the test.
    z_max = slack/k_min
    intercept = beta-slack/weight
    slope = gamma+k_min/weight
    sign = min(intercept, intercept+slope*z_max)
    assert sign > 0, (y_max, "affine sign", float(sign))
    radical_sq = Q(5, 4)
    gap = quadratic_extreme(
        slope*slope+radical_sq,
        2*intercept*slope-2*radical_sq*y_max,
        intercept*intercept, Q(0), z_max,
    )
    assert gap > 0, (y_max, "quadratic gap", float(gap))
    return sign, gap


def cover(lower, upper, u, fine, deficit_slope):
    counts = count_reserves(u)
    v = floor_root(budget(lower)/6)+Q(1, SCALE)
    assert 0 < v <= Q(9, 40)
    assert min(reciprocal_value(v, count) for count in range(6)) == 6*v*v > budget(lower)
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    P, J = (2+k)*u, 2+k*(1+2*u)
    M0 = 5*k*u/2
    M_early, M = (1+EARLY_GAIN)*M0, (1+GAIN)*M0

    def R0(y):
        return 1-A-u-y

    def h_early(y):
        return 3-A-y-2*EARLY_GAIN/(1+EARLY_GAIN)

    def h(y):
        return 3-A-y-2*GAIN/(1+GAIN)

    def K(y):
        return P+M*h(y)

    def S(y):
        return budget(y)-K(y)*R0(y)

    def slack_maximum(lo, hi):
        return -quadratic_min(lambda y: -S(y), lo, hi)

    r_max = budget(lower)/P
    assert 0 < fine < COARSE < min(u, R0(upper), Q(1, 3))
    assert 2*fine < R0(upper) and 0 < r_max < 1
    left_majorizer_slope = 2*(u+2*COARSE-1)+k*(COARSE**2*(1+u)+2*u*COARSE)
    coarse_reserve = 2*P*COARSE+J*COARSE**2-budget(lower)
    assert left_majorizer_slope < 0 and coarse_reserve > MARGIN
    d = TOP_PAIR_GAP
    assert r_max+2*d < 1 and P > 2*d
    top_pair_reserve = quadratic_min(
        lambda y: P*R0(y)+2*d*(1-R0(y)-d)-budget(y), lower, upper,
    )
    assert top_pair_reserve > MARGIN
    assert max(u, r_max+d) <= 1/(1+GAIN)
    for f_cap, gain in ((COARSE, EARLY_GAIN), (fine, GAIN)):
        assert (2+u+r_max+8*f_cap)*(2+2*gain) < 16
    delta_reserve = Q(5, 6)-2*M*r_max/(5*lower)
    assert delta_reserve > 0
    assert h_early(upper) > COARSE and h(upper) > fine
    assert J > M and 2*P > M_early*(R0(lower)+h_early(lower))

    def fine_cost(y, f):
        return (P*R0(y)+J*f*(R0(y)-f)
                +M_early*(R0(y)-f)*(h_early(y)-f)-budget(y))

    fine_reserve = min(
        quadratic_min(lambda y: fine_cost(y, fine), lower, upper),
        quadratic_min(lambda y: fine_cost(y, R0(y)/2), lower, upper),
    )
    assert fine_reserve > MARGIN
    assert K(upper) > 0 and (J-M)*(R0(upper)-2*fine)-M*h(lower) > 0
    result = dict(
        closed_y=list(map(str, (lower, upper))), reference_mark=str(u),
        reciprocal_parameter=str(v), count_reserves=counts, fine_f_cap=str(fine),
        coarse_reserve_e12=floor_scaled(coarse_reserve),
        fine_reserve_e12=floor_scaled(fine_reserve),
        top_pair_reserve_e12=floor_scaled(top_pair_reserve),
        side_spread_reserve_e12=floor_scaled(delta_reserve),
    )

    max_slack = slack_maximum(lower, upper)
    if not deficit_slope:
        assert -max_slack > MARGIN
        return dict(result, method="enhanced marked cost", exact_excess=str(-max_slack)), set()

    # Check the perpendicular spectral gap and trace required for both witnesses.
    assert 0 < max_slack/K(upper) < lower/5
    assert Q(4, 5)**2+WITNESS_TRACE**2+(Q(4, 5)+WITNESS_TRACE)**2/3 > Q(5, 4)
    cut = Q((1000*(1-A-WITNESS_TRACE*upper)/3)//1-1, 1000)
    assert 0 < cut <= Q(1, 4) and 3-A-WITNESS_TRACE*upper > 2+3*cut
    old_k = 1/(9*(3+2*Q(9, 40)))
    assert 6*Q(9, 40)**2 > budget(lower) and k >= old_k
    for t in (cut, Q(1, 2)):
        assert quadratic_min(
            lambda y: (2+old_k)*t*(1-A-t-WITNESS_TRACE*y)-budget(y), lower, upper,
        ) > 0
    assert budget(lower) < Q(1, 2)

    phase_max = floor_rho(u)
    panels = (upper-lower)/Y_STEP
    assert panels.denominator == 1
    faces, signed_checks, phase_points = [], [], set()
    for i in range(int(panels)):
        yl = lower+i*Y_STEP
        yh = yl+Y_STEP
        faces.append((yl, yh))
        slack = slack_maximum(yl, yh)+MARGIN
        if slack < 0:
            continue
        r0 = R0(yh)
        h_max = h(yl)
        k_min = K(yh)
        assert slack/k_min < yl

        # The marked terms alone exclude f above an outward cap. Use the
        # increasing packing quadratic and keep the upper bisection endpoint.
        def packing(f):
            return f*((J-M)*(r0-f)-M*h_max)

        f_cap = fine
        if packing(f_cap) > slack:
            bottom = Q(0)
            for _ in range(14):
                mid = (bottom+f_cap)/2
                if packing(mid) > slack:
                    f_cap = mid
                else:
                    bottom = mid
            assert packing(bottom) <= slack < packing(f_cap)
        # In the first band a single cap at 1/25 permits the stronger
        # deficit estimate on the low-f part of the range.
        split_f = Q(1, 25)
        f_intervals = [(Q(0), f_cap, deficit_slope)]
        if deficit_slope > Q(103, 200) and f_cap > split_f:
            f_intervals = [(Q(0), split_f, deficit_slope),
                           (split_f, f_cap, Q(101, 200))]
        for f_low, f_high, slope in f_intervals:
            remaining = slack-packing(f_low)
            if remaining < 0:
                continue
            lam = (J-M)*(r0-f_low-f_high)-M*h_max
            assert lam > 0
            erased_floor = min(u, r0-f_high)
            phase_min = floor_rho(erased_floor)
            assert 0 < phase_min <= erased_floor < phase_min+PHASE_STEP
            panel_floors = [
                j*PHASE_STEP
                for j in range(phase_min//PHASE_STEP, phase_max//PHASE_STEP+1)
            ]
            assert panel_floors[0] == phase_min and panel_floors[-1] == phase_max
            assert all(right-left == PHASE_STEP for left, right in zip(panel_floors, panel_floors[1:]))
            phase_points.update((slope, rho) for rho in panel_floors)
            w = c*(1-slope*u-PHASE_OFFSET)
            assert 0 < slope*phase_max+PHASE_OFFSET < Q(1, 5) and w > 0
            common = -2*A+yl/2+2*(PHASE_OFFSET-slope*PHASE_STEP)
            # The two floors inside min(u,r0+z-f) each give an affine
            # branch. Eliminate g=f-f_low from the second branch.
            branches = (
                (common+2*slope*u, -Q(1, 2), w),
                (common+2*slope*(r0-f_low), 2*slope-Q(1, 2),
                 min(w, lam/(2*slope))),
            )
            signed_checks.extend(
                affine_radical_test(beta, gamma, weight, remaining, k_min, yh)
                for beta, gamma, weight in branches
            )
    closed_partition(faces, lower, upper)
    assert phase_points and signed_checks
    return dict(
        result, method="enhanced marked cost and two witnesses",
        perpendicular_cut=str(cut), deficit_slope=str(deficit_slope),
        y_panels=int(panels), quadratic_checks=len(signed_checks),
        phase_floors=len(phase_points),
        phase_floor_ranges={
            str(slope): [str(min(rho for d, rho in phase_points if d == slope)),
                         str(max(rho for d, rho in phase_points if d == slope))]
            for slope in sorted({d for d, _ in phase_points})
        },
        affine_sign_e12=floor_scaled(min(sign for sign, _ in signed_checks)),
        squared_gap_e12=floor_scaled(min(gap for _, gap in signed_checks)),
    ), phase_points


def phase_certificate(points):
    results = []
    for slope, rho in sorted(points):
        D = slope*rho+PHASE_OFFSET
        assert 0 < D < Q(1, 5)
        for n in range(8, 33):
            if (2*n+1)*rho <= 1:
                continue
            result = phase_with_ratio(rho, D, n)
            if result is not None:
                ceiling, tiles = result
                assert ceiling < 0
                results.append((ceiling, tiles, n))
                break
        else:
            raise AssertionError(("phase", str(slope), str(rho)))
    return {
        "distinct_floors": len(results),
        "tiles": sum(row[1] for row in results),
        "ceiling_e12": max(floor_scaled(row[0])+1 for row in results),
        "maximum_integer_ratio": max(row[2] for row in results),
    }


def tail(lower, upper, u):
    counts = count_reserves(u)
    assert 1-A-u-upper > 0
    assert all((n-2)*(n-3) >= 0 for n in range(6))
    excess = quadratic_min(
        lambda y: 2*u*(1-A-u-y)-budget(y), lower, upper,
    )
    assert excess > MARGIN
    return dict(closed_y=list(map(str, (lower, upper))), reference_mark=str(u),
                count_reserves=counts, method="marked defect", exact_excess=str(excess))


def scalar_control(first_band, phase_points):
    y, z, f = Q(7, 20), Q(337, 10000), Q(0)
    u, v = map(Q, (first_band["reference_mark"], first_band["reciprocal_parameter"]))
    slope = Q(first_band["deficit_slope"])
    R = 1-A-u-y+z
    rho = floor_rho(min(u, R-f))
    assert (slope, rho) in phase_points and z < y/5
    D = slope*rho+PHASE_OFFSET
    k = 1/(9*(3+2*v))
    c = Q(125, 7)*k
    h0 = 3-A-y
    m0 = 5*k*u/2
    old_marked = (2+k)*u*R+m0*R*h0-budget(y)
    gain = GAIN*m0*R*(h0-2)
    root_arg = Q(5, 4)*z*(2*y-z)
    lo, hi = floor_root(root_arg), tools["root_ceiling"](root_arg)
    affine = -2*A+(y-z)/2+2*D
    old_upper = old_marked+c*(1-D)*max(Q(0), affine-lo)
    new_lower = old_marked+gain+c*(1-D)*max(Q(0), affine-hi)
    assert old_upper < -Q(7, 5000) and new_lower > Q(29, 10000)
    assert old_marked+gain < MARGIN
    return dict(y_z_f=list(map(str, (y, z, f))), reference_mark=str(u), rho=str(rho),
                old_signed_excess_upper="-7/5000", enhanced_signed_excess_lower="29/10000")



def main():
    assert TRIAL == Q(1433, 100) and Q(167, 1250) < A
    rows, points = [], set()
    for params in BANDS:
        row, used = cover(*params)
        rows.append(row)
        points.update(used)
    rows.append(tail(Q(23, 50), 4*A, Q(43, 200)))
    closed_partition(
        [tuple(map(Q, row["closed_y"])) for row in rows], Q(7, 20), Q(67, 125),
    )
    phases = phase_certificate(points)
    assert phases["ceiling_e12"] < 0
    return dict(
        trial=str(TRIAL), original_mark=str(Q(5427, 20000)),
        a_scope=["167/1250", str(A)], a_lower_closed=False, a_upper_closed=True,
        closed_y=["7/20", str(4*A)], strict_budget_excess_lower=str(MARGIN),
        bands=rows, phase=phases, donor_sha256=SOURCE_SHA,
        scalar_control=scalar_control(rows[0], points),
        total_y_panels=sum(row.get("y_panels", 0) for row in rows),
        total_quadratic_checks=sum(row.get("quadratic_checks", 0) for row in rows),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
