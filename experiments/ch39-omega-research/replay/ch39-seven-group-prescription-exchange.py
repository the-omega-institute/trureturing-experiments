#!/usr/bin/env python3
"""Certify exchange of the two-loop gauge prescriptions for four zeta ordinals."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
PRIOR = "ch39-two-fixed-mass-actual-zeros.py"
THRESHOLD = "0.001"
PURE_TIME = "26.9053541"
TOP_TIME = "26.90320645"
# Ordinal, nearest-integer clock lift, exact dyadic outer height interval,
# decimal centre of the independently observed native angle.
PURE_ZEROS = (
    (991831665, 3269801, ("369001755.9375", "369001755.953125"), "9.18359228731e-8"),
    (1939980794, 6164177, ("695636259.5", "695636259.515625"), "-9.19088329781e-8"),
)


def load(name):
    return run_path(str(HERE / name))


def pure_angles(prior):
    pi = arb.pi()
    lo, mid, hi = ((1-arb(s)/1734).acos() for s in (244, 724, 804))
    first, second = (mid-lo)/(2*pi), (hi-mid)/(2*pi)
    for n, k, outer, centre in PURE_ZEROS:
        left, right = map(arb, outer)
        require(left.is_exact() and right.is_exact(), "exact dyadic height endpoints")
        counts = left.zeta_nzeros(), right.zeta_nzeros()
        require(all(count.is_exact() for count in counts) and counts == (n-1, n), f"outer ordinal counts for {n}")
        left_sign = prior["hardy_sign"](left)
        require(left_sign == -prior["hardy_sign"](right), f"outer Hardy signs for {n}")
        # Use the decimal estimate only to propose dyadic endpoints. Verify both
        # signs and containment independently before using the refined interval.
        expected = arb(centre, arb("1e-18"))
        denominator = 2**68
        proposed = (k-expected)/second * denominator
        grid_left = proposed.lower().floor().unique_fmpz()
        grid_right = proposed.upper().ceil().unique_fmpz()
        lower, upper = arb(int(grid_left))/denominator, arb(int(grid_right))/denominator
        require(left < lower < upper < right, f"refined height lies inside ordinal box for {n}")
        require(prior["hardy_sign"](lower) == left_sign == -prior["hardy_sign"](upper),
                f"refined Hardy signs for {n}")
        height = lower.union(upper)
        angle = k-second*height
        phase = first*height
        u = phase-phase.floor()
        require(all(abs(u-wall) > arb("0.001") for wall in (arb(0), arb(1)/2, arb(1))),
                f"stable first clock for {n}")
        require(abs(angle-arb(centre)) < arb("1.001e-18"), f"native angle for {n}")
        print(f"ordinal {n}, k={k}, u={u.str(15)}, d={angle.str(16)}", flush=True)
        yield n, angle


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pairs(state):
    d12, d23 = state[3:5]
    return d12, d23, d12+d23


def lower_spread(d12, d23):
    return max(abs(diff).lower() for diff in (d12, d23, d12+d23))


def upper_spread(state):
    return max(abs(diff).upper() for diff in pairs(state))


def certify_early(flow, top, case, centre_time, exchanged):
    ball, dot = top["ball"], top["dot"]
    t, step = arb(0), arb(1)/256
    centre = Fraction(centre_time)
    left, right = centre-Fraction(".006"), centre+Fraction(".006")
    end = Fraction(28) if exchanged else centre
    points = (left, centre, right, end) if exchanged else (end,)
    gauge = flow.initial_gauge
    state = (*gauge, *(dot(row, gauge) for row in ((1,-1,0), (0,1,-1))), flow.initial_top)
    endpoint = {}
    floor = arb(100)
    exact_t = Fraction(0)
    for target in points:
        while exact_t < target:
            duration = min(Fraction(1, 256), target-exact_t)
            h = step if duration == Fraction(1, 256) else ball(duration)
            _, _, speed = flow.tube(t, h, state)
            if exchanged:
                # Every solution between the two endpoints lies in this
                # enclosure. Include full-tower forcing in each difference.
                elapsed = arb(0).union(h)
                a = state[3] + elapsed*(speed[3]+arb(0, flow.tail))
                b = state[4] + elapsed*(speed[4]+arb(0, flow.tail))
                floor = min(floor, lower_spread(a, b))
                require(floor > arb(THRESHOLD), f"{case}: spread on step starting at {exact_t}")
                if left <= exact_t and exact_t+duration <= right:
                    require(max(speed[3:5], key=lambda v: v.upper()).upper()+flow.tail < 0,
                            f"{case}: derivative signs near local minimum")
            state = flow.advance(t, h, state)
            exact_t += duration
            t = ball(exact_t)
        endpoint[target] = state
    if exchanged:
        require(pairs(endpoint[left])[2] > 0 > pairs(endpoint[right])[2],
                f"{case}: D13 endpoint signs")
        print(f"{case}: all [0,28] spread > {floor.str(10)}, "
              f"fixed t={centre_time} spread > {lower_spread(*endpoint[centre][3:5]).str(10)}; "
              f"local unique minimizer has A1=A3 inside [{float(left):.8f},{float(right):.8f}]",
              flush=True)
    return state


def certify_high(states, top, sectors, fields, trace_five, window, kk_ratio):
    ball, dot, project, p = (top[key] for key in ("ball", "dot", "project", "P"))
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    end = arb(kk_ratio).log()
    count = 512
    step = (end-28)/count
    _, momentum = window["lattice_shells"]()
    require(window["CUBE"] == 8 and sum(momentum.values()) == 17**4, "theta cube")

    def theta_upper(a):
        return sum(n*(-a*q).exp() for q, n in momentum.items())+window["gaussian_cube_tail"](a)

    theta_max = ball("4.44")
    require(theta_upper(arb(1)) < theta_max, "theta upper at KK")
    bounds = []
    for remaining in reversed(range(count)):
        a = (2*remaining*step).exp()
        theta = theta_upper(a)
        fermion = 4*theta
        if a >= 5:
            gap_bound = trace_five*(-ball("0.11999")*(a-5)).exp()
            if gap_bound < fermion:
                fermion = gap_bound
        bounds.append((arb(1), theta, theta, fermion))

    groups = (sectors[:1], sectors[1:6], sectors[6:8], sectors[8:])
    exposure = tuple(step*sum(column) for column in zip(*bounds, strict=True))
    require(exposure[1] < ball("3.20") and exposure[-1] < ball("7.20"), "late heat exposures")
    floor = 13
    for i in range(3):
        drop = sum(weight*sum(ball(max(0, b[i]))/two_pi
                    + sum(ball(max(0, x)) for x in matrix[i])/(floor*norm)
                    for b, matrix in group) for weight, group in zip(exposure, groups, strict=True))
        require(all(state[i]-drop > floor for _, state, _ in states), f"A{i+1} > 13 until KK")

    beta = tuple(sum(dot(p, b) for b, _ in group) for group in groups)
    require(beta == (44, -2, -3, 0), "zero-angle grouped one-loop projections")
    matrices = [tuple(map(sum, zip(*(project(p, matrix) for _, matrix in group), strict=True)))
                for group in groups]
    adverse = tuple(sum(ball(max(0, -x)) for x in row)/(floor*norm) for row in matrices)
    tail = arb(0)
    a28 = (arb(kk_ratio)*(-arb(28)).exp())**2
    charges = tuple(row[0] for row in fields)
    factors = (2,)*7+(8,)*5
    for q, factor, (b, matrix) in zip((*charges, *charges[:5]), factors, sectors[1:], strict=True):
        delta = factor*a28*theta_max*q*q*ball("9.35e-8")**2
        tail += delta*(abs(ball(dot(p, b)))/two_pi
                       +sum(abs(ball(x)) for x in project(p, matrix))/(floor*norm))
    require(tail < ball("1e-8"), "late Wilson displacement forcing")

    budget = ball(5)*arb(THRESHOLD)
    for case, state, has_top in states:
        if has_top:
            require(state[-1]+ball(Fraction(9,2))/norm*(end-28) < 0, f"{case}: top stays below one")
        # |5 D12 + 2 D23| <= 5*Delta by the six vertices of the
        # pair-difference unit hexagon. Each derivative bound is valid on a
        # closed cell, including both potential extrema of its affine bound.
        current = (5*state[3]+2*state[4]).upper()
        ceiling = current
        for weights in bounds:
            rate = -44/two_pi+tail
            rate += sum(weight*(ball(max(0,-b))/two_pi+term)
                        for weight, b, term in zip(weights, beta, adverse, strict=True))
            current = (current + step*rate).upper()
            ceiling = max(ceiling, current)
        require(ceiling < -budget, f"{case}: high-scale projection excludes threshold")
        print(f"{case}: 28 to KK, A_i>13, p upper={ceiling.str(10)}, "
              f"spread lower={(-ceiling/5).str(10)}", flush=True)
    print(f"KK endpoint t={end.str(15)}, scalar and Dirac exposure upper "
          f"{exposure[1].str(10)} and {exposure[-1].str(10)}", flush=True)


def main():
    ctx.prec, ctx.threads = 128, 1
    require(sha256((HERE/PRIOR).read_bytes()).hexdigest() == "674c5728b57fd65c313c098069693a6f127e72a6e6bf361a91399182f95868e6", "pinned ordinal source")
    prior = load(PRIOR)
    for name, digest in prior["DIGESTS"].items():
        prior["check_source"](name, digest)
    body = load(prior["BODY"])
    top = body["top"]
    checked = body["checked_source"]
    names = top["prior"]["SOURCES"]
    source = checked("ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py",
                     names["ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"])
    fields = prior["FIELDS"]
    require(fields == ((1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
                       (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
                       (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0)), "fixed two-mass scalar spectrum")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in fields),
               *(source["dirac_group"]((row[:3],)) for row in fields[:5]))
    c, d = top["top_coefficients"](source)
    window_name = "ch39-uniform-collision-gauge-window-on-interior.py"
    gap_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    crossing_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    window, gap, crossing = (checked(name, names[name])
                             for name in (window_name, gap_name, crossing_name))
    for name, digest in gap["SOURCE_HASHES"].items():
        gap["verify_source"](name, digest)
    root, direction, _, trace_five = gap["exposure_constants"]()
    shift = 6*direction*arb("9.35e-8")
    require((root-shift)**2 > arb("0.11999") and (1-shift)**2 > arb("0.99"), "shifted gaps")
    kk_ratio = prior["KK"]//prior["M0"]
    a28 = (arb(kk_ratio)*(-arb(28)).exp())**2
    scalar = crossing["flat_tail"](arb("0.99")*a28)
    fermion = trace_five*(-arb("0.11999")*(a28-5)).exp()
    # Reuse the published Taylor step, replacing its tiny end-of-run tail
    # budget with the validated, uniform budget through t=28.
    base = prior["make_flow_class"](top, sectors, c, d, arb(0), arb(0))
    ball, dot, project = top["ball"], top["dot"], top["project"]
    epsilon = ball("1e-8")
    two_pi, norm = 2*arb.pi(), 8*arb.pi()**2
    for row in prior["ROWS"]:
        omitted = sum(weight*(abs(ball(dot(row, b)))/two_pi
                      +sum(abs(ball(x)) for x in project(row, matrix))/(10*norm))
                      for weight, (b, matrix) in zip((scalar,)*7+(fermion,)*5, sectors[1:], strict=True))
        require(omitted < epsilon, f"low-scale full-tower forcing in row {row}")
    y_lo, y_centre, y_hi = top["Y_TOP"]
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and (y_lo, y_centre, y_hi) == ("0.8573", "0.8616", "0.8659"), "fixed measured inputs")
    full_top = top["box"](y_lo, y_hi)
    pure, with_top = tuple(pure_angles(prior)), tuple(prior["angles"]())
    states = []
    for cases, time, has_top in ((with_top, TOP_TIME, False), (pure, PURE_TIME, True)):
        for n, angle in cases:
            require(abs(angle) < arb("9.35e-8"), f"{n}: angle cap")
            case = f"{n} {'SM top, entire input band' if has_top else 'pure gauge'}"
            flow = base(angle, full_top if has_top else arb(y_centre))
            flow.tail = epsilon
            if not has_top:
                # Keep the benign auxiliary log-top state solely to reuse
                # the integrator. Eliminate its feedback from every gauge row.
                flow.c = (arb(0),)*5
            final = certify_early(flow, top, case, time, True)
            states.append((case, final, has_top))
    certify_high(states, top, sectors, fields, trace_five, window, kk_ratio)
    for cases, time, has_top in ((pure, PURE_TIME, False), (with_top, TOP_TIME, True)):
        for n, angle in cases:
            flow = base(angle, full_top if has_top else arb(y_centre))
            flow.tail = epsilon
            if not has_top:
                flow.c = (arb(0),)*5
            state = certify_early(flow, top, str(n), time, False)
            require(upper_spread(state) < arb(THRESHOLD) and min(state[:3]) > arb("27.6"),
                    f"positive native witness for {n}")
            print(f"{n} native: t={time}, spread upper={upper_spread(state).str(10)}, "
                  f"mu/GeV={(prior['M0']*arb(time).exp()).str(15)}", flush=True)


if __name__ == "__main__":
    main()
