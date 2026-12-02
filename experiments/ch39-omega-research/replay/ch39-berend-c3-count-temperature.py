#!/usr/bin/env python3
"""Arb certificate for the nineteen-state count-ratio temperature scan."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


HERE = Path(__file__).resolve().parent
SOURCES = {
    "ch39-berend-c3-all-temperature.py":
        "d3ba92832a3aa4159c0cd77a427cd3dcce1934f3e4511d038a74f7c185a20789",
    "ch39-two-fixed-mass-all-scale-low-angle.py":
        "d267256f805c36ec84c877605cd223679d4714fb625c38588bb995b00f0a85a3",
    "ch39-two-fixed-mass-restoring-band-all-scale.py":
        "01a8c59465a1f62edcebd2b2d60af88aed35a6b63481316e7417ae70db591110",
    "ch39-c5-wall-angle-all-scale.py":
        "1014a2902d46dc581d229c0875af5df2d7c34e1b921710662c9d77867a088aef",
}
TOP = (F(".8573"), F(".8659"))
COLD = F("1.297582")
HOT = F("2.243137")
PASS = (F("1.377061"), F("1.383547"))
TOL = F(".001")
STEP = F(1, 64)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def ball(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def box(lo, hi):
    return ball(lo).union(ball(hi))


def down(value, places):
    return F(int((value.lower() * 10**places).lower().floor().unique_fmpz()), 10**places)


def up(value, places):
    return -down(-value, places)


def sources():
    for name, digest in SOURCES.items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == digest,
                f"published source digest: {name}")
    return tuple(run_path(str(HERE / name)) for name in tuple(SOURCES)[:2])


def angle_model(shell):
    invariant, single_character = shell["shell_multiplicities"]()
    charged = 2 * single_character
    require((invariant, charged) == (7, 12), "shell multiplicities")
    pi, coupling = arb.pi(), ball("5e-8")
    variation = shell["load_source"](*shell["VARIATION"])["variation"]
    drift = variation(ball("93.49e-9"), pi, 2214, 40518)
    require(drift < ball("2.46e-8"), "near-shell curvature variation")
    flat, _, _ = shell["load_source"](*shell["WALL"])["curvature"](pi, coupling)
    require(ball("18.2125926048") < flat < ball("18.2125926051"), "flat curvature")
    matter = flat + arb(0, (ball("1e-6") + drift).abs_upper())

    def inverse(angle):
        return shell["endpoint_temperature"](ball(angle / 10**9), matter, pi,
                                             coupling, invariant, charged)

    def bracket(temperature):
        def slope(angle):
            t = ball(angle / 10**9)
            arg = pi * t
            s = 2 * arg.sin() / (coupling * ball(temperature))
            response = shell["response"](s, invariant, charged)
            return matter - 2 * pi * coupling * arg.cos() * response / t

        def endpoint(upper):
            lo, hi = F("0.9"), F("17.3")
            require(slope(lo) < 0 and slope(hi) > 0, "global root bracket")
            # Search separately for verifiable negative and positive endpoints.
            for _ in range(25):
                mid = (lo + hi) / 2
                value = slope(mid)
                move_left = not value > 0 if upper else value < 0
                if move_left:
                    lo = mid
                else:
                    hi = mid
            return up(ball(hi), 6) if upper else down(ball(lo), 6)

        lo, hi = endpoint(False), endpoint(True)
        require(slope(lo) < 0 < slope(hi) and hi - lo < F(".00001"),
                f"strict selected-angle bracket at T={temperature}")
        return lo, hi

    cold_edge, hot_edge = inverse(F("9.27")), inverse(F("1.874"))
    require(ball(COLD) < cold_edge and hot_edge < ball(HOT),
            "temperature cutoffs lie inside the published exclusion ranges")
    print(f"T(9.27 nano)={cold_edge.str(20)}, T(1.874 nano)={hot_edge.str(20)}", flush=True)
    require(inverse(F("6.90")) < ball(PASS[0]) < ball(PASS[1]) < inverse(F("6.718")),
            "published whole-top pass subinterval")
    return bracket


def make_flow(low):
    loaded = (low["load"](low[key]) for key in ("PRIOR", "FIXED", "GROUP"))
    flow = low["make_flow"](*loaded)
    # Extend the original heat-domain checks to the full cold band for both
    # signs. The flat C5 wall gap is checked by the published C5 certificate.
    shift = 6 * arb(2).sqrt() * ball("73.82e-9")
    for gap in (ball(".12"), ball(".30")):
        require(shift < gap.sqrt() and (gap.sqrt() - shift)**2 > ball(".11999"),
                "shifted fermion gap on the stable backgrounds and flat wall")
    require(shift < 1 and (1 - shift)**2 > ball(".99"), "shifted scalar gap")
    return flow


def certify_cut(flow, angles):
    scaled_kk = F(flow.kk, flow.mu0 * 10**9)
    masses = tuple(box(F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * angles[0])**2,
                       F(m*m, flow.mu0**2) + 2 * (q * scaled_kk * angles[1])**2)
                   for q, _, _, _, m in flow.fields)
    state = (*flow.initial[:-1], 2 * box(*TOP).log())
    last = int((flow.end / ball(STEP)).floor().unique_fmpz())
    physical_begin = (arb(10**13) / flow.mu0).log()
    first_check = 23
    require(first_check < physical_begin, "lower scale coverage")
    disturbance = arb(0, flow.eps.abs_upper())
    tolerance = ball(TOL)
    best = None

    for n in range(last + 1):
        start = n * STEP
        t = ball(start)
        h = ball(STEP) if n < last else flow.end - t
        require(0 < h <= ball(STEP), "final partial step covers physical upper scale")
        time = t.union(t + h)
        wide = tuple(x + arb(0, flow.pad) for x in state)
        require(all(a > 10 for a in wide[:3]) and wide[-1] < 0, "physical time tube")
        speed, = flow.derivatives(time, wide, masses, 0)
        require(all(h * (abs(v) + flow.eps) < flow.pad for v in speed), "first-exit tube")
        local = tuple(x + arb(0).union(h) * (v + disturbance)
                      for x, v in zip(state, speed, strict=True))
        require(all(a > 10 for a in local[:3]) and local[-1] < 0, "refined physical tube")
        speed, _, third = flow.derivatives(time, local, masses, 2)
        first, second = flow.derivatives(t, state, masses, 1)

        def advance(duration):
            error = arb(0, (flow.eps * duration * (duration / 4).exp()).abs_upper())
            return tuple(x + duration * (v + duration * (a / 2 + duration * j / 6)) + error
                         for x, v, a, j in zip(state, first, second, third, strict=True))

        if start >= first_check:
            require(all(d + disturbance < 0 for d in speed[3:5]),
                    f"strict D12 and D23 decrease at {start}")
        end_state = advance(h)
        if t > physical_begin:
            # Interpolate two midpoints to choose a rational trial cut near
            # D13 = 0. Only the enclosed signs at that exact time certify it.
            before = float((state[3] + state[4]).mid())
            after = float((end_state[3] + end_state[4]).mid())
            if after < 0 <= before:
                elapsed = F(int(float(h.mid()) * before / (before - after) * 10**6), 10**6)
                duration = ball(elapsed)
                require(0 <= duration < h, "rational trial cut inside certified step")
                d12, d23 = advance(duration)[3:5]
                for positive, negative, sign in ((d12, -d23, "D12"), (d23, -d12, "D23")):
                    if positive > tolerance and negative > tolerance:
                        best = (start + elapsed, sign, min(positive.lower(), negative.lower()))
                        break
        state = end_state
    return best


def certify_temperature(flow, temperature, angles):
    certificate = certify_cut(flow, angles)
    require(certificate is not None,
            f"no whole-top cut certificate for T={temperature}, angles={angles}")
    time, sign, margin = certificate
    lower = down(margin, 9)
    require(lower > TOL, f"strict reported floor for T={temperature}")
    lo, hi = angles
    print(f"T={temperature} angle_nano=[{lo},{hi}] cut={time} positive={sign} floor={lower}",
          flush=True)
    return lower


def main():
    ctx.prec, ctx.threads = 160, 1
    shell, low_flow = sources()
    bracket = angle_model(shell)
    choices = sorted({F(p, q) for p in range(1, 20) for q in range(1, 20)})
    cold = [t for t in choices if t <= COLD]
    interior = [t for t in choices if COLD < t < HOT]
    hot = [t for t in choices if t >= HOT]
    require((len(choices), len(interior), len(cold) + len(hot)) == (239, 39, 200),
            "exact rational enumeration and partition")
    require(not any(t == HOT or t == COLD for t in choices), "no cutoff is a candidate")
    print(f"distinct={len(choices)} cold={len(cold)} interior={len(interior)} hot={len(hot)}",
          flush=True)

    first, witness, last = F(11, 8), F(29, 21), F(18, 13)
    require(first < PASS[0] <= witness <= PASS[1] < last,
            "29/21 lies in the published pass window between 11/8 and 18/13")
    require(18 * 8 - 11 * 13 == 1 and 8 + 13 == witness.denominator,
            "unimodular rational denominator bound")
    witness_angles = bracket(witness)
    require(F("6.718") < witness_angles[0] < witness_angles[1] < F("6.90"),
            "29/21 selects an angle in the published whole-top pass band")
    print(f"T={witness} angle_nano={witness_angles} minimum_pass_window_denominator=21", flush=True)

    flow = make_flow(low_flow)
    floors = [certify_temperature(flow, t, bracket(t)) for t in interior]
    print(f"all 239 temperatures excluded for all top inputs and all scales; "
          f"minimum interior certified spread floor={min(floors)}", flush=True)


if __name__ == "__main__":
    main()
