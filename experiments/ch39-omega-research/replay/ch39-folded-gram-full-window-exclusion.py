#!/usr/bin/env python3
"""Replay short-line tolerance exclusions over the full physical scale window."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

import flint
from flint import arb, ctx


KK = 2 * 10**16
MU0 = 1000
STEP_DENOMINATOR = 64
FULL_STEPS = 1960
TOLERANCE = F(1, 1000)
COEFFICIENTS = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
COEFFICIENTS_HASH = "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883"
FAMILY = ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1))
TABLES = {
    "two-mass": (*((rep, n, 10**9, 10**9) for rep, n in
                   zip(FAMILY, (10, 9, 9, 15, 9), strict=True)),
                 (FAMILY[0], 2, 0, 0), (FAMILY[1], 1, 0, 0)),
    "eight-doublet": (*((rep, 9, 10**9, 10**9) for rep in FAMILY),
                      ((3, 2, 1), 8, F("13673.79465"), F("13673.79467"))),
}
ROWS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1))
BAND_CUTS = (
    ("1/10000", "1/1000", "1253/60000", "1/24", "1249/20000", "2497/30000",
     "2503/30000", "469/5000", "5/48", "859/7500", "1249/10000", "1251/10000",
     "254/1875", "7/48", "781/5000", "4997/30000"),
    ("5003/30000", "3751/20000", "5/24", "13747/60000", "2499/10000"),
    ("2501/10000", "16253/60000", "7/24", "6249/20000", "9997/30000"),
    ("10003/30000", "1719/5000", "17/48", "1367/3750", "3749/10000", "3751/10000",
     "2891/7500", "19/48", "2031/5000", "12497/30000", "12503/30000", "8751/20000",
     "11/24", "28747/60000", "497/1000"),
)
MOMENTUM_COUNTS = Counter(
    sum(v*v for v in p) + sum(p)**2 for p in product(range(-3, 4), repeat=4)
)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def folded_range(charge, left, right):
    """Exact range of the distance from q*d to the nearest integer."""
    left, right = sorted((charge*left, charge*right))

    def has_integer(lo, hi):
        return -((-lo.numerator) // lo.denominator) <= hi.numerator // hi.denominator

    endpoints = (abs(left-round(left)), abs(right-round(right)))
    lower = F(0) if has_integer(left, right) else min(endpoints)
    upper = F(1, 2) if has_integer(left-F(1, 2), right-F(1, 2)) else max(endpoints)
    return lower, upper


def l1_tail(x):
    return 8*x*(1+x*x)/(1-x)**4


def theta_upper(a):
    a = arb(a)
    # Q[n] >= |n|_1. For a > 20 the l1 tail is at most 16 exp(-a).
    x = (-a).exp()
    if a > 20:
        return 1 + 16*x
    # Sup-norm shell m has 64m^3+16m points and Q[n] >= m^2.
    tail = 80*4**3*x**16/(1-ball(F(5, 4)**3)*x**9)
    return sum(count*x**q for q, count in MOMENTUM_COUNTS.items()) + tail


def dirac_gap(xmax, half_role_root, direction_norm, theta_six):
    """Certified lower squared gap from the shifted half role and the joint Gram bound."""
    radius = F(1, 2)-xmax
    lo, hi = F(0), radius**2
    for _ in range(28):
        mid = (lo+hi)/2
        # Monotonicity in the hypothetical eigenvalue gives a contradiction if s <= mid.
        if ball(mid) < ball(radius**2)*(2-theta_six*(6*ball(mid)).exp()):
            lo = mid
        else:
            hi = mid
    shifted = half_role_root - direction_norm*ball(xmax)
    shifted_gap = (shifted**2).lower() if shifted > 0 else arb(0)
    return max(ball(lo).lower(), shifted_gap)


def flow_coefficients(source, fields, two_pi):
    dot, project = source["dot"], source["project"]
    adjoint = source["ADJOINT"]
    norm = 2*two_pi**2
    gauge_top = (F(17, 10), F(3, 2), 2)
    top_gauge = (F(17, 20), F(9, 4), 8)
    q_index, q_casimir = source["invariants"](*FAMILY[0])
    u_index, u_casimir = source["invariants"](*FAMILY[1])
    require(gauge_top == tuple(q+2*u for q, u in zip(q_index, u_index, strict=True)),
            "two-loop gauge top coefficients")
    require(top_gauge == tuple(3*(q+u) for q, u in zip(q_casimir, u_casimir, strict=True)),
            "one-loop top gauge coefficients")

    sectors = [(source["SM_BETA"], source["SM_MATRIX"])]
    for rep, count, _, _ in fields:
        index, casimir = source["invariants"](*rep)
        beta = tuple(F(count, 3)*ti for ti in index)
        matrix = tuple(tuple(
            count*ti*(4*cj + (F(2, 3)*adjoint[i] if i == j else 0))
            for j, cj in enumerate(casimir)
        ) for i, ti in enumerate(index))
        sectors.append((beta, matrix))
    sectors.extend(source["dirac_group"]((rep,)) for rep in FAMILY)

    rows = tuple((
        tuple((ball(dot(row, b))/two_pi, tuple(ball(x)/norm for x in project(row, matrix)))
              for b, matrix in sectors),
        ball(dot(row, gauge_top))/(2*two_pi*norm),
    ) for row in ROWS)
    return rows, tuple(2*two_pi*ball(x)/norm for x in top_gauge), ball(F(9, 2))/norm


def heat_slabs():
    """Outward enclosures of the full heat-parameter range in each time slab."""
    horizon = arb(KK//MU0).log()
    step = ball(F(1, STEP_DENOMINATOR))
    require(FULL_STEPS*step < horizon < (FULL_STEPS+1)*step, "physical time horizon")
    heat_at_start = arb((KK//MU0)**2)
    heat = [(heat_at_start*(-2*i*step).exp()) for i in range(FULL_STEPS+1)]
    heat.append(arb(1))
    for i, (start, end) in enumerate(pairwise(heat)):
        duration = step if i < FULL_STEPS else horizon-i*step
        require(0 < duration <= step, f"positive time slab {i}")
        a_lo, a_hi = end.lower(), start.upper()
        yield duration, a_lo, a_hi, theta_upper(a_lo).upper()


def minimum_spread(left, right, fields, coefficients, initial, slabs, spectral):
    half_role_root, direction_norm, theta_six = spectral
    rows, top_gauge, top_self = coefficients
    folded = {q: folded_range(q, left, right)
              for q in {rep[0] for rep, *_ in fields} | {rep[0] for rep in FAMILY}}
    gaps = tuple(dirac_gap(folded[q][1], half_role_root, direction_norm, theta_six)
                 for q, _, _ in FAMILY)
    scalar_bounds = []
    for (q, _, _), _, mass_lo, mass_hi in fields:
        xmin, xmax = folded[q]
        scalar_bounds.append((
            ball((mass_lo/F(KK))**2 + 2*xmin*xmin),
            ball((mass_hi/F(KK))**2 + 2*xmax*xmax),
            ball((1-xmax)**2),
        ))

    state = initial
    gauge_pad, top_pad = arb(1), ball("0.15")
    best = None
    for i, (h, a_lo, a_hi, theta_at_lo) in enumerate(slabs):
        weights = [arb(1)]
        for efflo, effhi, tail_rate in scalar_bounds:
            lower = (-a_hi*effhi).exp().lower()
            zero_mode = (-a_lo*efflo).exp()
            tail = l1_tail((-(a_lo*tail_rate)).exp())
            upper = min(theta_at_lo, (zero_mode+tail).upper())
            require(lower <= upper, f"ordered scalar heat bounds in slab {i}")
            weights.append(lower.union(upper))
        for gap in gaps:
            upper = 4*theta_at_lo
            if a_lo > 5:
                gap_upper = (ball("4.1")*(-(a_lo-5)*gap).exp()).upper()
                upper = min(upper, gap_upper)
            weights.append(arb(0).union(upper))

        gauge_tube = tuple(a+arb(0, gauge_pad) for a in state[:3])
        require(all(a > 7 for a in gauge_tube), f"positive gauge tube in slab {i}")
        inv = tuple(1/a for a in gauge_tube)
        top = (state[-1]+arb(0, top_pad)).exp()
        speed = [
            -sum(w*(b+sum(x*y for x, y in zip(mat, inv, strict=True)))
                 for w, (b, mat) in zip(weights, sectors, strict=True)) + c*top
            for sectors, c in rows
        ]
        speed.append(top_self*top-sum(x*y for x, y in zip(top_gauge, inv, strict=True)))
        require(all(h*abs(v) < gauge_pad for v in speed[:3]) and h*abs(speed[-1]) < top_pad,
                f"first-exit bound in slab {i}")

        elapsed = arb(0).union(h.upper())
        spread = max((s+elapsed*v).abs_lower()
                     for s, v in zip(state[3:6], speed[3:6], strict=True))
        require(spread > ball(TOLERANCE),
                f"spread unresolved in slab {i} (t starts at {F(i, STEP_DENOMINATOR)})")
        best = spread if best is None else min(best, spread)
        state = tuple(s+h*v for s, v in zip(state, speed, strict=True))
    return best


def merge(boxes):
    merged = []
    for left, right in boxes:
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
        else:
            merged.append((left, right))
    return tuple(merged)


def main():
    require(flint.__version__ == "0.9.0" and flint.__FLINT_VERSION__ == "3.6.0",
            "expected python-flint 0.9.0 with FLINT 3.6.0")
    ctx.prec, ctx.threads = 96, 1
    path = Path(__file__).with_name(COEFFICIENTS)
    require(sha256(path.read_bytes()).hexdigest() == COEFFICIENTS_HASH,
            f"source digest for {COEFFICIENTS}")
    source = run_path(str(path))
    require(folded_range(-4, F(1, 10), F(3, 20)) == (F(2, 5), F(1, 2))
            and folded_range(6, F(4, 25), F(17, 100)) == (F(0), F(1, 25)),
            "exact folds across half-integer and integer breaks")
    theta_six = ball("1.000124")
    half_gap = ball("0.12")
    require(theta_upper(6) < theta_six and 4*theta_upper(5) < ball("4.1"), "Kato trace bounds")
    require((3*half_gap).exp()*theta_upper(3)+4*half_gap < ball("1.985"), "half-role gap")
    spectral = half_gap.sqrt(), arb(2).sqrt(), theta_six

    two_pi = 2*arb.pi()
    gauge = tuple(2*two_pi/ball(g)**2 for g in ("0.467453", "0.63811", "1.0583"))
    initial = (*(source["dot"](row, gauge) for row in ROWS),
               2*ball("0.8573").lower().union(ball("0.8659").upper()).log())
    slabs = tuple(heat_slabs())
    require(len(slabs) == FULL_STEPS+1, "complete time coverage")
    print(f"96-bit Arb; {FULL_STEPS} slabs of width 1/64 and one final slab to log({KK//MU0})")

    for label, fields in TABLES.items():
        bands = tuple(tuple(map(F, cuts)) for cuts in BAND_CUTS)
        if label == "eight-doublet":
            bands = ((F("1/100000"), *bands[0]), *bands[1:])
        coefficients = flow_coefficients(source, fields, two_pi)
        certified = []
        floors = []
        for cuts in bands:
            require(all(0 <= left < right <= F(1, 2) for left, right in pairwise(cuts)),
                    "ordered rational angle cuts")
            for left, right in pairwise(cuts):
                try:
                    floor = minimum_spread(left, right, fields, coefficients, initial, slabs, spectral)
                except ArithmeticError as error:
                    raise ArithmeticError(f"{label}, |d| in [{left}, {right}]: {error}") from error
                certified.append((left, right))
                floors.append(floor)
        merged = merge(certified)
        require(merged == tuple((cuts[0], cuts[-1]) for cuts in bands), "merged closed cover")
        measure = 2*sum(right-left for left, right in merged)
        floor = min(floors)
        expected, reported_floor = ((F(4963, 5000), "0.1668") if label == "two-mass"
                                    else (F(49639, 50000), "0.3072"))
        require(measure == expected, f"{label}: exact reflected Haar measure")
        require(floor > ball(reported_floor), f"{label}: reported full-window spread lower bound")
        print(f"{label}: {len(certified)} boxes, full-window spread > {reported_floor}")
        for left, right in merged:
            print(f"  |d| in [{left}, {right}]")
        print(f"  excluded Haar measure = {measure}")


if __name__ == "__main__":
    main()
