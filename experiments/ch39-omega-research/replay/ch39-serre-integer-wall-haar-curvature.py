"""Enclose the integer-wall matter curvature and Haar angular minimum."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


DIAMETER = 13
MOMENTUM_RADIUS = 4
ANGLE_BOX = ("6.6081e-9", "6.6082e-9")
GAUGE_SOURCE = "ch39-two-fixed-mass-restoring-band-all-scale.py"
GAUGE_SHA256 = "01a8c59465a1f62edcebd2b2d60af88aed35a6b63481316e7417ae70db591110"
FIELDS = ((1, 6, 2, 10), (-4, 3, 1, 9), (2, 3, 0, 9),
          (-3, 2, 0, 15), (6, 1, 0, 9))


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def winding_shells():
    """Bin the exact ell^2 moments by (5q, sum mod 5, ell mod 2)."""
    shells = Counter()
    geometry = Counter()
    for first_zero in range(5):
        for before in product(range(1, DIAMETER + 1), repeat=first_zero):
            for after in product(range(DIAMETER + 1), repeat=4 - first_zero):
                winding = (*before, 0, *after)
                diameter = max(winding)
                if diameter == 0:
                    continue
                geometry[diameter] += 1
                total = sum(winding)
                length = 5 * sum(x*x for x in winding) - total**2
                ell = winding[2] - winding[3]
                shells[length, total % 5, ell % 2] += ell**2
    for diameter, count in geometry.items():
        require(count == 20*diameter**3 + 10*diameter, "diameter shell count")
    require(len(geometry) == DIAMETER, "all diameter shells")
    return shells, sum(geometry.values())


def diameter_tail(cutoff):
    return arb(40)/cutoff**2 + arb(10)/cutoff**4


def moments(pi):
    shells, count = winding_shells()
    finite_plain, finite_signed = arb(0), arb(0)
    direct_plain, direct_signed = arb(0), arb(0)
    fifth_cos = [(2*r*pi/5).cos() for r in range(5)]
    for (length, residue, parity), count_ell2 in sorted(shells.items()):
        q = arb(length)/5
        base = count_ell2/q**4
        direct = (-q).exp() * (q**3 + 3*q**2 + 6*q + 6)/6 * base
        signed = (-1)**parity * fifth_cos[residue]
        finite_plain += base
        finite_signed += base * signed
        direct_plain += direct
        direct_signed += direct * signed
    print(f"exact diameter J={DIAMETER}: {count} windings, "
          f"finite curvature (massless)={(3*(1254*finite_plain-960*finite_signed)/(2*arb(5).sqrt()*pi**6)).str(16)}")
    real_tail = 16 * (-arb((DIAMETER + 1)**2)/4).exp() * diameter_tail(DIAMETER)
    require(pi**2*(arb(47)/50)**2 > 6, "reciprocal Gaussian exponent")
    # At j >= 5, |n - theta|_infty >= 0.94*j and each term is
    # bounded by 3*exp(-v). Consecutive j^3 exp(-6*j^2) have
    # ratio <= (6/5)^3 exp(-66) < exp(-6).
    require(3*(arb(6)/5).log() < 60, "reciprocal tail ratio")
    momentum_tail = (pi**2*arb(5).sqrt()/6) * 240*5**3 * (-arb(150)).exp()/(1-(-arb(6)).exp())
    error = real_tail + momentum_tail
    require(error < arb("1e-20"), "total Ewald truncation")
    # f(T,e_i) gives the fifth-root flavor twist, up to a common sign.
    polarization = ((0, 0, 1, -1), (0, 0, 0, 1), (-1, 0, 0, 0), (1, -1, 0, 0))
    shift = tuple(sum(t*row[i] for t, row in zip((4, 3, 2, 1), polarization, strict=True))
                  for i in range(4))
    require(tuple(component % 5 for component in shift) == (4, 4, 4, 4), "polarization character")
    twist = tuple((-2*component + spin + 5) % 10 - 5
                  for component, spin in zip(shift, (0, 0, 5, 5), strict=True))
    require(twist == (2, 2, -3, -3), "combined flavor and spin twist")
    plain = direct_plain + reciprocal(pi, (0, 0, 0, 0)) + arb(0, error)
    signed = direct_signed + reciprocal(pi, twist) + arb(0, error)
    return plain, signed


def reciprocal(pi, twist_tenths):
    value = arb(0)
    for point in product(range(-MOMENTUM_RADIUS, MOMENTUM_RADIUS + 1), repeat=4):
        shifted = tuple(10*n-var for n, var in zip(point, twist_tenths, strict=True))
        if not any(shifted):
            value += 1
            continue
        length = sum(x*x for x in shifted) + sum(shifted)**2
        ell = shifted[2] - shifted[3]
        v = pi**2*length/100
        c = pi**2*ell**2/100
        value += v.expint(2) - c*v.expint(1)
    return pi**2 * arb(5).sqrt() * value/6


def curvature(pi, beta):
    plain, signed = moments(pi)
    mass_cut = 10**6
    harmonic = 1 + arb(mass_cut).log()
    zeta3_upper = arb(5)/4
    # Permutation symmetry gives average ell^2 = q/2 in each diameter layer.
    mass_loss = (beta*pi)**2/3 * (40*harmonic + 20*zeta3_upper) + diameter_tail(mass_cut)
    light = sum(dim*q**2*n0 for q, dim, n0, _ in FIELDS)
    heavy = sum(dim*q**2*n1 for q, dim, _, n1 in FIELDS)
    fermion = 8*sum(dim*q**2 for q, dim, _, _ in FIELDS)
    w4 = sum(dim*q**4*(8+n0+n1) for q, dim, n0, n1 in FIELDS)
    require((light, heavy, fermion, w4) == (60, 1194, 960, 40518), "field-table moments")
    k = 3/(2*arb(5).sqrt()*pi**6)
    zero = k*((light + heavy)*plain - fermion*signed - heavy*arb(0, mass_loss))
    require(arb("18.2125926048") < zero < arb("18.2125926051"), "flat curvature enclosure")
    drift_factor = 48*w4*(20*harmonic + 10*zeta3_upper)/(arb(5).sqrt()*pi**4)
    drift_tail = 2*k*(light+heavy+fermion)*diameter_tail(mass_cut)
    print(f"S={plain.str(16)}, signed S={signed.str(16)}, S-S_beta < {mass_loss.str(8)}")
    print(f"F_flat''(0)={zero.str(18)}")
    return zero, drift_factor, drift_tail


def entropy_derivatives(pi, beta, d):
    x = 2*beta*(pi*d).sin()
    first = 2*pi*beta*(pi*d).cos()
    s = x/beta**2
    ratio = s.bessel_i(1)/s.bessel_i(0)
    ratio_prime = 1 - ratio/s - ratio**2
    return first*ratio/d, (first/beta)**2*ratio_prime


def certify_angle(pi, beta):
    zero, drift_factor, drift_tail = curvature(pi, beta)
    inner, outer = arb("93.49e-9"), arb("4e-5")
    limit_error = arb("1e-6")
    inner_drift = drift_factor*inner**2 + drift_tail
    matter = zero + arb(0, limit_error + inner_drift)
    outside_matter = zero - limit_error - drift_factor*outer**2 - drift_tail
    require(inner_drift < arb("2.43e-8"), "uniform short-line curvature drift")
    require(matter < 2*pi**2, "zero angle is unstable")
    require(outside_matter > 18 and 18*inner > 2*pi*beta, "positive slope from inner to outer radius")
    require(arb("0.0081858")*outer > 2*pi*beta, "positive exterior energy")
    left, right = map(arb, ANGLE_BOX)
    require(0 < left < right < arb("6.817e-9") < inner, "separation from the middle crossing box")
    slope_left, _ = entropy_derivatives(pi, beta, left)
    slope_right, _ = entropy_derivatives(pi, beta, right)
    require(matter - slope_left < arb("-2e-5") and matter - slope_right > arb("1.8e-5"),
            "divided slopes at the angle endpoints")

    # Q(d) = x'(d) R(x(d)/tau) / d decreases. Beyond the anchor,
    # R' decreases and x''R is nonpositive, giving strict convexity.
    anchor = arb("5e-9")
    anchor_slope, anchor_convex_term = entropy_derivatives(pi, beta, anchor)
    require(0 < anchor < left and matter - anchor_slope < 0, "negative force up to the anchor")
    require(matter - anchor_convex_term > 0, "strict convexity from the anchor")
    _, left_convex_term = entropy_derivatives(pi, beta, left)
    require(matter - left_convex_term > arb("2.73"), "strict convexity in the angle box")
    print(f"C2 tolerance={limit_error}, inner curvature drift < {inner_drift.str(12)}")
    print(f"each nearby Serre connection: H''(0) < 0, "
          f"{ANGLE_BOX[0]} < |d_min| < {ANGLE_BOX[1]}, H'' > 2.73 in each minimum box")
    print(f"endpoint H'/d enclosures: {(matter-slope_left).str(12)}, {(matter-slope_right).str(12)}")


def certify_gauge():
    source_path = Path(__file__).with_name(GAUGE_SOURCE)
    require(sha256(source_path.read_bytes()).hexdigest() == GAUGE_SHA256, "fixed gauge source")
    source = run_path(str(source_path))
    flow = source["make_flow"]()
    ball = source["ball"]
    require(flow.kk == 2*10**16 and flow.mu0 == 1000, "fixed gauge scales")
    fields = tuple((q, weak*color, copies, mass) for q, weak, color, copies, mass in flow.fields)
    require(fields == tuple((q, dim, n1, 10**9) for q, dim, _, n1 in FIELDS) +
            tuple((q, dim, n0, 0) for q, dim, n0, _ in FIELDS if n0), "common field table")
    low, high = map(Fraction, ANGLE_BOX)
    require(0 < low < high < source["RIGHT"], "full-tower shifted-gap radius for both signs")
    masses = tuple(
        ball(Fraction(m*m, flow.mu0**2) + 2*(q*(flow.kk//flow.mu0)*low)**2).union(
        ball(Fraction(m*m, flow.mu0**2) + 2*(q*(flow.kk//flow.mu0)*high)**2))
        for q, _, _, _, m in flow.fields
    )
    state = flow.initial
    t = arb(0)
    step = arb(1)/128
    cut = ball("26.648")
    require(23 < arb(10**10).log() < cut < flow.end, "physical time window")
    forcing = arb(0, flow.eps.abs_upper())
    lower_gauge = arb(100)
    cut_state = None
    while t < flow.end:
        target = cut if cut_state is None else flow.end
        end = t+step if t+step < target else target
        h = end-t
        require(0 < h and h < arb("0.008"), "forward Taylor step")
        tube = tuple(value + arb(0, flow.pad) for value in state)
        require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical time tube")
        lower_gauge = min(lower_gauge, *(a.lower() for a in tube[:3]))
        speed, _, third = flow.derivatives(t.union(end), tube, masses, 2)
        require(all(h*(abs(v)+flow.eps) < flow.pad for v in speed), "first-exit time tube")
        if not t < 23:
            require(all(v + forcing < 0 for v in speed[3:5]), "both projected slopes negative")
        first, second = flow.derivatives(t, state, masses, 1)
        error = arb(0, (flow.eps*h*(h/4).exp()).abs_upper())
        state = tuple(a + h*(v + h*(acc/2 + h*jerk/6)) + error
                      for a, v, acc, jerk in zip(state, first, second, third, strict=True))
        t = end
        if end is cut:
            cut_state = state
        if end is flow.end:
            break
    require(cut_state is not None, "certified cut state")
    d12, d23 = cut_state[3:5]
    require(-d12 > arb("0.0017") and d23 > arb("0.0017"), "full-window gap on each side of the cut")
    require(lower_gauge > 10, "strict inverse-coupling floor")
    print(f"full-window gauge cut t=26.648: D12={d12.str(15)}, D23={d23.str(15)}")
    require(lower_gauge > arb("11.09"), "reported inverse-coupling floor")
    print("full-window inverse couplings > 11.09, spread > 0.0017")


def main():
    ctx.prec, ctx.threads = 160, 1
    certify_angle(arb.pi(), arb(1)/20_000_000)
    certify_gauge()


if __name__ == "__main__":
    main()
