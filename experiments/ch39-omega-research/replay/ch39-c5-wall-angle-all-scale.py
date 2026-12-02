#!/usr/bin/env python3
"""Certify the original two-loop flow on the C5 wall-angle band."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

SOURCE = "ch39-two-fixed-mass-all-scale-low-angle.py"
SOURCE_SHA = "d267256f805c36ec84c877605cd223679d4714fb625c38588bb995b00f0a85a3"
ROOT_BOX = (F("26.644"), F("26.655"))
TOP = (F("0.8573"), F("0.8659"))
THRESHOLD = F("0.001")
DOMAIN = (F("6.59"), F("6.90"))
BAND = (F("6.59"), F("6.63"))
INNER = (F("6.60"), F("6.62"))
ROOT_TRANSFER = F("1e-12")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def make_flow():
    path = Path(__file__).resolve().with_name(SOURCE)
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_SHA, "fixed full-scale source")
    low = run_path(str(path))
    prior, fixed, group = (low["load"](low[key]) for key in ("PRIOR", "FIXED", "GROUP"))
    flow = low["make_flow"](prior, fixed, group)
    require(tuple(map(F, prior["TOP"])) == TOP, "published top band")
    require(fixed["ROWS"][-2:] == ((1, -1, 0), (0, 1, -1)), "original difference rows")
    # The wall's flat C5 character is ±1/5 on each of the five cyclic steps.
    # With h = (0,0,1,-1)/2, enumerate 100 Q[n+h+character]. Outside
    # [-1,1]^4 the coordinate of magnitude at least 2 contributes >= 13^2.
    for sign in (-1, 1):
        energies = []
        for n in product(range(-1, 2), repeat=4):
            v = tuple(10 * x + 2 * sign + h for x, h in zip(n, (0, 0, 5, -5), strict=True))
            energies.append(sum(x*x for x in v) + sum(v)**2)
        require(min(energies) == 30 < 13**2, "integer check of flat wall gap")
    shift = 6 * arb(2).sqrt() * ball(DOMAIN[1] / 10**9)
    require((ball(".12").sqrt() - shift)**2 > ball(".11999") and
            (1 - shift)**2 > ball(".99") and shift < ball(".12").sqrt(),
            "shifted full-angle tower gaps")

    # P = D12 + D23 and R = (D23 - D12)/2.
    row12, row23 = flow.coeffs[-2:]
    p_row = []
    r_row = []
    for (b12, m12), (b23, m23) in zip(row12, row23, strict=True):
        p_row.append((b12 + b23, tuple(a + b for a, b in zip(m12, m23, strict=True))))
        r_row.append(((b23 - b12) / 2, tuple((b - a) / 2 for a, b in zip(m12, m23, strict=True))))
    c12, c23 = flow.c[-2:]
    flow.coeffs = (*flow.coeffs[:3], tuple(p_row), tuple(r_row))
    flow.c = (*flow.c[:3], c12 + c23, (c23 - c12) / 2)
    first, second = flow.initial[-3:-1]
    flow.initial = (*flow.initial[:3], first + second, (second - first) / 2, flow.initial[-1])
    flow.eps *= 2
    state_error = 4 * flow.eps * ((flow.end / 4).exp() - 1)
    require(2 * state_error < ball(ROOT_TRANSFER), "full flow perturbation at the P root")
    for row, c in zip(flow.coeffs, flow.c, strict=True):
        require(sum(sum(map(abs, matrix)) for _, matrix in row) / 100 + abs(c) < ball(".25"),
                "projected gauge row Lipschitz bound")
    return flow


def tangent_step(flow, t, h, tube, masses, angle, tangents):
    # Derivatives of the zero-layer vector field with respect to (A1,A2,A3,L)
    # and s = 10^9 |d|. The difference coordinates do not feed back into it.
    inv = tuple(1 / a for a in tube[:3])
    z = tube[-1].exp()
    weights, = flow.weights(t, masses, 0)
    time_factor = (-2 * t).exp()
    scaled_kk = ball(F(flow.kk, flow.mu0 * 10**9))
    weights_s = (arb(0), *(-4 * (q * scaled_kk)**2
                           * angle * time_factor * w
                           for (q, _, _, _, _), w in zip(flow.fields, weights[1:], strict=True)))
    jacobian = []
    forcing = []
    for row, c in zip(flow.coeffs, flow.c, strict=True):
        jacobian.append((*(r**2 * sum(w * m[j] for w, (_, m) in zip(weights, row, strict=True))
                          for j, r in enumerate(inv)), c * z))
        forcing.append(-sum(w * (b + sum(a * v for a, v in zip(m, inv, strict=True)))
                            for w, (b, m) in zip(weights_s, row, strict=True)))
    jacobian.append((*(d * r**2 for d, r in zip(flow.d, inv, strict=True)), flow.self_top * z))
    forcing.append(arb(0))

    def rates(values, source):
        active = (*values[:3], values[-1])
        return tuple(f + sum(a * v for a, v in zip(row, active, strict=True))
                     for row, f in zip(jacobian, source, strict=True))

    pad = arb(1) / 32
    whole_step = arb(0).union(h)
    next_tangents, step_tangents = [], []
    for values, source in zip(tangents, (forcing, (arb(0),) * 6), strict=True):
        wide = tuple(v + arb(0, pad) for v in values)
        speed = rates(wide, source)
        require(all(h * abs(v) < pad for v in speed), "first exit of variational time tube")
        local = tuple(v + whole_step * dv for v, dv in zip(values, speed, strict=True))
        tight_speed = rates(local, source)
        next_tangents.append(tuple(v + h * dv for v, dv in zip(values, tight_speed, strict=True)))
        step_tangents.append(local)
    return tuple(next_tangents), tuple(step_tangents)


def enclose(flow, angles, top_inputs, step, check_tangents=False):
    require(DOMAIN[0] <= angles[0] <= angles[1] <= DOMAIN[1], "certified angle domain")
    require(TOP[0] <= top_inputs[0] <= top_inputs[1] <= TOP[1], "certified top domain")
    scaled_kk = F(flow.kk, flow.mu0 * 10**9)
    masses = tuple(box(F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * angles[0])**2,
                       F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * angles[1])**2)
                   for q, _, _, _, m in flow.fields)
    # A rational interpolation only chooses the time of evaluation. The
    # certified time faces and the integrals below enclose the moving root.
    middle = sum(angles) / 2
    top_middle = sum(top_inputs) / 2
    sample = (F("26.64803") + F(".0129") * (middle - F("6.61"))
              - F(".0059") * (top_middle - F(".8616")))
    require(ROOT_BOX[0] < sample < ROOT_BOX[1], "sample inside the root bracket")
    state = (*flow.initial[:-1], 2 * box(*top_inputs).log())
    center = None
    if check_tangents:
        zero = (arb(0),) * 6
        tangents = (zero, (*zero[:-1], arb(1)))
    root_tangents = None
    root_p_rate = root_r_rate = None
    gauge_floor = arb(100)
    disturbance = arb(0, flow.eps.abs_upper())
    root_window = box(*ROOT_BOX)
    s = box(*angles)
    physical_begin = (arb(10**13) / flow.mu0).log()
    require(23 < physical_begin < root_window < flow.end, "root box inside physical window")

    # Stop exactly at the common sample time, and then at the physical upper
    # endpoint. All earlier full steps have an exact dyadic length.
    for start, stop in ((F(0), ball(sample)), (sample, flow.end)):
        h_step = ball(step)
        count = int(((stop - ball(start)) / h_step).floor().unique_fmpz())
        for n in range(count + 1):
            t = ball(start + n * step)
            h = h_step if n < count else stop - t
            require(0 < h <= h_step, "positive final short step")
            time = t.union(t + h)
            tube = tuple(x + arb(0, flow.pad) for x in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical time tube")
            speed, _, third = flow.derivatives(time, tube, masses, 2)
            require(all(h * (abs(v) + flow.eps) < flow.pad for v in speed), "first exit")
            gauge_floor = min(gauge_floor, *(a.lower() for a in tube[:3]))
            if check_tangents and (time.overlaps(root_window) or t < ball(ROOT_BOX[1])):
                local = tuple(x + arb(0).union(h) * (v + disturbance)
                              for x, v in zip(state, speed, strict=True))
                tangents, step_tangents = tangent_step(flow, time, h, local, masses, s, tangents)
            if time > 23 or time.contains(23):
                p_rate, r_rate = (v + disturbance for v in speed[3:5])
                require(p_rate/2 - r_rate < 0 and p_rate/2 + r_rate < 0,
                        "D12 and D23 strictly decrease")
                if time.overlaps(root_window):
                    root_p_rate = p_rate if root_p_rate is None else root_p_rate.union(p_rate)
                    root_r_rate = r_rate if root_r_rate is None else root_r_rate.union(r_rate)
                    if check_tangents:
                        # Use the zero-layer rates from the same common tube.
                        dp, dr = speed[3:5]
                        require(dp < -1, "zero-layer P slope below -1")
                        partials = tuple(v[4] - v[3]*dr/dp for v in step_tangents)
                        root_tangents = partials if root_tangents is None else tuple(
                            a.union(b) for a, b in zip(root_tangents, partials, strict=True))
            speed, acceleration = flow.derivatives(t, state, masses, 1)
            error = arb(0, (flow.eps * h * (h/4).exp()).abs_upper())
            state = tuple(x + h * (v + h * (a/2 + h * j/6)) + error
                          for x, v, a, j in zip(state, speed, acceleration, third, strict=True))
        if start == 0:
            center = state

    p, r = center[3:5]
    require(root_p_rate < -1 and abs(root_r_rate) < 1,
            "root slopes for the full flow comparison")
    t_lo, t_hi = map(ball, ROOT_BOX)
    require(p - (ball(sample) - t_lo) * root_p_rate > 0 and
            p + (t_hi - ball(sample)) * root_p_rate < 0, "opposite P signs at both time faces")
    root_time = ball(sample) - p / root_p_rate
    root_gap = r - p * root_r_rate / root_p_rate
    if check_tangents:
        return root_gap, root_time, gauge_floor, root_tangents
    return root_gap, root_time, gauge_floor



def certify_tangents(flow):
    left, right = DOMAIN
    cells = 16
    width = (right - left) / cells
    edges = tuple(left + k * width for k in range(cells + 1))
    require(edges[-1] == right, "closed angle cover")
    time = None
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        _, root_time, gauge, slopes = enclose(flow, (lo, hi), TOP, F(1, 64), True)
        require(gauge > ball("11.09"), "strict inverse coupling floor")
        require(box("-.012", "-.005").contains(slopes[0]) and
                box("-.0047", "-.0043").contains(slopes[1]),
                f"strict negative zero-layer root-gap slopes, {lo} to {hi}: {slopes}")
        if lo < BAND[1]:
            time = root_time if time is None else time.union(root_time)
    require(time > ball("26.6471") and time < ball("26.6491"), "whole-band optimizer time")
    print("closed cells", cells, "whole-band optimizer time in (26.6471, 26.6491)",
          "inverse couplings > 11.09", flush=True)
    print("zero-layer root-gap slopes", "d/ds in [-.012,-.005]",
          "d/dlog(y^2) in [-.0047,-.0043]", flush=True)


def main():
    ctx.prec, ctx.threads = 160, 1
    flow = make_flow()
    certify_tangents(flow)
    transfer = 2 * ball(ROOT_TRANSFER)
    corners = {}

    def corner(s, y):
        key = F(s), F(y)
        if key not in corners:
            gap, _, _ = enclose(flow, (key[0], key[0]), (key[1], key[1]), F(1, 256))
            corners[key] = gap
        return corners[key]

    def extrema(angle, top=TOP):
        # Compare each full-flow input with the zero layer, use the two
        # monotone corner bounds, and then compare back with the full flow.
        low = corner(angle[1], top[1]).lower() - transfer
        high = corner(angle[0], top[0]).upper() + transfer
        return low, high

    for name, angles, floors in (("wide", BAND, (".001665", ".002102")),
                                 ("inner", INNER, (".001751", ".002016"))):
        lo, hi = extrema(angles)
        require(lo > ball(floors[0]) > ball(THRESHOLD) and hi < ball(floors[1]),
                f"{name} band signed optimizer gap: {lo}, {hi}")
        print(name, "certified D23 = -D12 in", floors,
              "corner-derived bounds", lo.str(13), hi.str(13), flush=True)

    tol = ball(THRESHOLD)
    excluded, _ = extrema((BAND[0], F("6.706")))
    good_lo, good_hi = extrema((F("6.718"), DOMAIN[1]))
    require(excluded > tol and -tol < good_lo <= good_hi < tol,
            f"adjacent all-fail/all-pass: {excluded}, {good_lo}, {good_hi}")
    print("all top inputs fail from 6.59 to 6.706 and pass from 6.718 to 6.90", flush=True)

    mixed = (F("6.7075"), F("6.716"))
    bad_lo, _ = extrema(mixed, (TOP[0], TOP[0]))
    pass_lo, pass_hi = extrema(mixed, (TOP[1], TOP[1]))
    require(bad_lo > tol and -tol < pass_lo <= pass_hi < tol,
            f"mixed envelope: {bad_lo}, {pass_lo}, {pass_hi}")
    print("6.7075 to 6.716 is mixed: lowest top fails, highest top passes", flush=True)

    slice_angle = (F("6.708"), F("6.715"))
    bad_lo, _ = extrema(slice_angle, (TOP[0], F(".858")))
    pass_lo, pass_hi = extrema(slice_angle, (F(".8652"), TOP[1]))
    require(bad_lo > tol and -tol < pass_lo <= pass_hi < tol,
            f"mixed top sub-bands: {bad_lo}, {pass_lo}, {pass_hi}")
    print("6.708 to 6.715: top .8573-.858 fails and .8652-.8659 passes", flush=True)
    for label, band in (("outer", BAND), ("inner", INNER)):
        require(2 * (band[1] - band[0]) / 10**9 == F("8e-11" if label == "outer" else "4e-11"),
                f"signed Haar measure of {label} band")
    print("signed angle measures wide 8e-11 inner 4e-11", flush=True)


if __name__ == "__main__":
    main()
