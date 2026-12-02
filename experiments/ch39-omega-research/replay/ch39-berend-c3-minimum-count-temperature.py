#!/usr/bin/env python3
"""Certify the minimum reduced count cap for the C3 Wilson temperature."""

from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = "ch39-berend-c3-count-temperature.py"
SOURCE_SHA = "082bf88d7fef600d180f05bd26885f43b5091070227da59d0083f0d642b10cdb"
TOP = (F(".8573"), F(".8659"))
TOL = F(".001")
STEP = F(1, 64)
ROOT_WINDOW = (F("26.61"), F("26.67"))
EXPECTED_PASS = (F(29, 21), F(29, 15))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def outward(value, places):
    scale = 10**places
    lower = int((value.lower() * scale).floor().lower().unique_fmpz())
    upper = int((value.upper() * scale).ceil().upper().unique_fmpz())
    return F(lower, scale), F(upper, scale)


def ratios(cap):
    return sorted(F(p, q) for p in range(1, cap + 1)
                  for q in range(1, cap + 1) if gcd(p, q) == 1)


def spread(d12, d23):
    return max(abs(d12).abs_upper(), abs(d23).abs_upper(), abs(d12 + d23).abs_upper())


def integrate(flow, angles, top_inputs, find_root=False, fixed_time=None):
    """Enclose the projected flow and its differences over the full window."""
    scaled_kk = F(flow.kk, flow.mu0 * 10**9)
    masses = tuple(box(*(F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * t)**2 for t in angles))
                   for q, _, _, _, m in flow.fields)
    state = (*flow.initial[:-1], 2 * box(*top_inputs).log())
    physical_begin = (arb(10**13) / flow.mu0).log()
    require(23 < physical_begin < ball(ROOT_WINDOW[0]) < ball(ROOT_WINDOW[1]) < flow.end,
            "root and monotonicity windows")
    last = int((flow.end / ball(STEP)).floor().unique_fmpz())
    disturbance = arb(0, flow.eps.abs_upper())
    root_window = box(*ROOT_WINDOW)
    root_rates = None
    best_cut = sample = fixed_spread = None

    for n in range(last + 1):
        start = n * STEP
        t = ball(start)
        h = ball(STEP) if n < last else flow.end - t
        require(0 < h <= ball(STEP), "final step reaches the physical upper endpoint")
        time = t.union(t + h)
        wide = tuple(x + arb(0, flow.pad) for x in state)
        require(all(a > 10 for a in wide[:3]) and wide[-1] < 0, "physical time tube")
        speed, = flow.derivatives(time, wide, masses, 0)
        require(all(h * (abs(v) + flow.eps) < flow.pad for v in speed), "first-exit bound")
        local = tuple(x + arb(0).union(h) * (v + disturbance)
                      for x, v in zip(state, speed, strict=True))
        require(all(a > 10 for a in local[:3]) and local[-1] < 0, "refined physical tube")
        speed, _, third = flow.derivatives(time, local, masses, 2)
        first, second = flow.derivatives(t, state, masses, 1)

        def advance(duration):
            error = arb(0, (flow.eps * duration * (duration / 4).exp()).abs_upper())
            return tuple(x + duration * (v + duration * (a / 2 + duration * j / 6)) + error
                         for x, v, a, j in zip(state, first, second, third, strict=True))

        if start >= 23:
            d12, d23 = (v + disturbance for v in speed[3:5])
            require(d12 < 0 and d23 < 0, f"strictly decreasing differences at x={start}")
            if find_root and time.overlaps(root_window):
                rates = (d12 + d23, (d23 - d12) / 2)
                root_rates = rates if root_rates is None else tuple(
                    old.union(new) for old, new in zip(root_rates, rates, strict=True))

        if fixed_time is not None and start <= fixed_time < start + STEP:
            duration = ball(fixed_time - start)
            require(0 <= duration < h, "fixed trial time inside the certified step")
            fixed_spread = spread(*advance(duration)[3:5])

        end_state = advance(h)
        if t > physical_begin:
            # Midpoints only propose a rational cut. Bounds at that cut and
            # the derivative signs supply every exclusion and root certificate.
            before = float((state[3] + state[4]).mid())
            after = float((end_state[3] + end_state[4]).mid())
            if after < 0 <= before:
                elapsed = F(int(float(h.mid()) * before / (before - after) * 10**6), 10**6)
                duration = ball(elapsed)
                require(0 <= duration < h, "trial cut inside the certified step")
                d12, d23 = advance(duration)[3:5]
                cut = start + elapsed
                for positive, negative, label in ((d12, -d23, "D12"), (d23, -d12, "D23")):
                    if positive > ball(TOL) and negative > ball(TOL):
                        best_cut = cut, label, min(positive.lower(), negative.lower())
                if find_root:
                    sample = cut, d12 + d23, (d23 - d12) / 2
        state = end_state

    if not find_root:
        return best_cut
    require(sample is not None and root_rates is not None, "root sample and time tube")
    cut, p, r = sample
    dp, dr = root_rates
    lo, hi = ROOT_WINDOW
    require(lo < cut < hi and dp < -1, "sample inside root window and P slope below -1")
    require(p - ball(cut - lo) * dp > 0 and p + ball(hi - cut) * dp < 0,
            "strict root signs on the entire parameter box")
    offset = -p / dp
    root = ball(cut) + offset
    gap = r + offset * dr
    return root, gap, fixed_spread


def certify_pass(flow, temperature, angles):
    # Closed cells cover the top band, including all shared endpoints.
    count = 8
    width = (TOP[1] - TOP[0]) / count
    edges = tuple(TOP[0] + k * width for k in range(count + 1))
    require(edges[-1] == TOP[1], "complete top band")
    root_interval = gap_interval = None
    fixed_time = F("26.624107") if temperature == F(29, 15) else None
    common_spread = arb(0)
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        root, gap, fixed_spread = integrate(flow, angles, (left, right),
                                            find_root=True, fixed_time=fixed_time)
        require(abs(gap) < ball(TOL), f"T={temperature}: tolerance on top cell [{left}, {right}]")
        root_interval = root if root_interval is None else root_interval.union(root)
        gap_interval = gap if gap_interval is None else gap_interval.union(gap)
        if fixed_time is not None:
            require(fixed_spread is not None and fixed_spread < ball(TOL),
                    "29/15 common scale on the entire top cell")
            common_spread = max(common_spread, fixed_spread)
    energy = flow.mu0 * root_interval.exp()
    print(f"PASS T={temperature} angle_nano={angles} x_opt={outward(root_interval, 9)} "
          f"mu_opt_GeV={outward(energy, 0)} signed_gap={outward(gap_interval, 9)}", flush=True)
    if fixed_time is not None:
        _, ceiling = outward(common_spread, 9)
        require(ceiling < TOL, "strict outward common-scale ceiling")
        print(f"COMMON T={temperature} x={fixed_time} mu_GeV={outward(flow.mu0 * ball(fixed_time).exp(), 0)} "
              f"spread<={ceiling}", flush=True)

    return root_interval


def main():
    ctx.prec, ctx.threads = 160, 1
    path = Path(__file__).resolve().with_name(SOURCE)
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_SHA, "published count source digest")
    prior = run_path(str(path))
    shell, low_flow = prior["sources"]()
    require(prior["TOP"] == TOP and prior["TOL"] == TOL, "original top band and tolerance")
    bracket = prior["angle_model"](shell)
    flow = prior["make_flow"](low_flow)
    cold, hot = prior["COLD"], prior["HOT"]

    old = ratios(28)
    choices = ratios(29)
    require((len(old), len(choices)) == (483, 539), "reduced rational enumeration")
    require(all(max(t.numerator, t.denominator) == 29 for t in set(choices) - set(old)),
            "cap-29 additions")
    interior = [t for t in choices if cold < t < hot]
    for cap, values, expected in ((28, old, (297, 78, 108)), (29, choices, (331, 88, 120))):
        counts = (sum(t <= cold for t in values), sum(cold < t < hot for t in values),
                  sum(t >= hot for t in values))
        require(counts == expected, f"cold, interior, hot counts for cap {cap}")
        print(f"cap={cap} distinct={len(values)} cold={counts[0]} interior={counts[1]} hot={counts[2]}",
              flush=True)

    passed = []
    optimum_times = []
    failure_floors = {}
    for temperature in interior:
        angles = bracket(temperature)
        cut = integrate(flow, angles, TOP)
        if cut is None:
            optimum_times.append(certify_pass(flow, temperature, angles))
            passed.append(temperature)
            continue
        time, positive, floor = cut
        lower, _ = outward(floor, 9)
        require(floor > ball(lower) > ball(TOL), f"outward failure floor at T={temperature}")
        failure_floors[temperature] = lower
        print(f"FAIL T={temperature} angle_nano={angles} top={TOP} "
              f"x_cut={time} positive={positive} spread>{lower}", flush=True)
    require(tuple(passed) == EXPECTED_PASS and set(passed).isdisjoint(old), "exact passing set")
    require(len(failure_floors) == len(interior) - len(passed), "complete interior partition")
    for cap, values in ((28, old), (29, choices)):
        failed = [floor for t, floor in failure_floors.items() if t in values]
        floor = min(*failed, F(".0035"), F(".00118"))
        require(floor == F(".00103413"), "strict uniform all-top and all-scale floor")
        n_pass = sum(t in values for t in passed)
        print(f"cap={cap} rejected={len(values)-n_pass} passed={n_pass} spread>{floor}", flush=True)
    # The enclosed optimizer bands are disjoint by more than 2*TOL in
    # log time. The common P' < -1 bound excludes a shared passing scale
    # for both temperatures at any pair of top inputs or backgrounds.
    first_root, second_root = optimum_times
    split = F("26.637")
    require(ball(ROOT_WINDOW[0]) < ball(split) < ball(ROOT_WINDOW[1]) and
            first_root - ball(split) > ball(TOL) and ball(split) - second_root > ball(TOL),
            "disjoint passing scales for the two temperatures")
    print(f"two temperatures have disjoint passing scales separated by x={split}", flush=True)
    for t in passed:
        i = choices.index(t)
        lo, hi = choices[i-1], choices[i+1]
        require(lo in failure_floors and hi in failure_floors, "adjacent excluded ratios")
        print(f"branch T={t} adjacent_cap29_failures={lo},{hi}", flush=True)


if __name__ == "__main__":
    main()
