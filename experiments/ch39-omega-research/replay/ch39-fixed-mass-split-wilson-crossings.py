#!/usr/bin/env python3
"""Certify three pairs of full-tower crossing boxes for each fixed flow."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
BASELINE = "ch39-fixed-body-wilson-top-crossing.py"
BASELINE_SHA = "b213467dabebefa8a3e0c54c5e881f890eee8f6e5026b1562232a2819fa1b2be"
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9), (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9), (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
P = (1, 0, -1)
R = (F(-1, 2), 1, F(-1, 2))
TURN = F("1e-9")
RADIUS = 105 * TURN
LIMIT = 27
GAP = F("0.11999")
# Each row has an existence interval, endpoint time centers,
# an enclosure for every P root in the interval, and the left R sign.
CASES = {
    "gauge": (
        (("2.02", "2.16"), ("26.62920", "26.62734"), ("26.613", "26.644"), -1),
        (("6.95", "7.45"), ("26.65434", "26.66101"), ("26.61", "26.71"), 1),
        (("89", "95"), ("26.90582", "26.90479"), ("26.84", "26.98"), -1),
    ),
    "top": (
        (("2.16", "2.32"), ("26.62545", "26.62370"), ("26.609", "26.640"), -1),
        (("6.60", "7.05"), ("26.64791", "26.65377"), ("26.60", "26.71"), 1),
        (("90.5", "96.5"), ("26.90370", "26.90263"), ("26.83", "26.98"), -1),
    ),
}

# Fixed rational angle segments and fixed log scales for the spread tests.
SUBSEGMENTS = {
    "gauge": (
        ("2.086", "2.088", "26.62827"),
        ("7.186", "7.191", "26.65750"),
        ("91.85", "91.93", "26.90535"),
    ),
    "top": (
        ("2.234", "2.237", "26.62457"),
        ("6.822", "6.828", "26.65081"),
        ("93.38", "93.45", "26.90321"),
    ),
}
THETA_SOURCE = "ch39-adjacent-serre-real-phase-separation.py"
THETA_SHA = "9ddf7f89aa34cbad60ae2c545f7ef7e4ecdd178b8cc526f8ab44f25524548f30"
ORDINAL = 61929922
HEIGHT = "27244369.2801876689402304927260"


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def load(name, expected):
    path = HERE / name
    require(sha256(path.read_bytes()).hexdigest() == expected, name)
    return run_path(str(path))


ctx.prec, ctx.threads = 128, 1
baseline = load(BASELINE, BASELINE_SHA)
top = baseline["top"]
ball, box, dot, project = (top[x] for x in ("ball", "box", "dot", "project"))
rows = (*top["UNIT"], P, R)


class Flow(top["TopFlow"]):
    def __init__(self, sectors, angle, include_top, c, d, tails):
        self.two_pi = 2 * arb.pi()
        self.norm = 2 * self.two_pi**2
        self.initial_gauge = tuple(2*self.two_pi/ball(g)**2 for g in top["GAUGE_INPUT"])
        self.initial_top = 2*ball("0.8616").log()
        self.mass_squared = tuple(
            ball(F(mass, 1000)**2) + 2*(q*20000*angle)**2 for q, _, _, _, mass in FIELDS
        )
        self.betas = tuple(tuple(ball(dot(row, b))/self.two_pi for row in rows)
                           for b, _ in sectors[:8])
        self.matrices = tuple(tuple(tuple(ball(x)/self.norm for x in project(row, B))
                                    for row in rows) for _, B in sectors[:8])
        self.c = tuple(ball(dot(row, c))/ (2*self.two_pi*self.norm) if include_top else arb(0)
                       for row in rows)
        self.d = tuple(2*self.two_pi*ball(x)/self.norm if include_top else arb(0) for x in d)
        self.self_top = ball(F(9, 2))/self.norm if include_top else arb(0)
        self.tail = ball("1e-68")
        for row, c_i in zip(rows, self.c, strict=True):
            coefficients = [(dot(row, b), project(row, B)) for b, B in sectors]
            omitted = sum(k*(abs(ball(b))/self.two_pi +
                             sum(abs(ball(x)) for x in B)/(10*self.norm))
                          for k, (b, B) in zip(tails, coefficients[1:], strict=True))
            require(omitted < self.tail, "full-spectrum forcing")
            lipschitz = sum(abs(ball(x)) for _, B in coefficients[:8] for x in B)
            require(lipschitz/(100*self.norm)+abs(c_i) < ball("0.25"), "gauge Lipschitz")
        require(self.self_top+sum(self.d)/100 < ball("0.25"), "top Lipschitz")

    def evolve(self, endpoints):
        # The inherited Taylor step tests the first-exit tube and P' on every step.
        t, step = arb(0), arb(1)/128
        gauge = self.initial_gauge
        state = (*gauge, dot(P, gauge), dot(tuple(map(ball, R)), gauge), self.initial_top)
        outputs = []
        for end in endpoints:
            n = max(0, int(float(((end-t)/step).lower())) - 1)
            for _ in range(n):
                state = self.advance(t, step, state)
                t += step
            h = end-t
            require(0 < h < 3*step, "bounded final step")
            state = self.advance(t, h, state)
            t = end
            outputs.append(state)
        return outputs


def setup():
    prior = top["prior"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    group = load(name, prior["SOURCES"][name])
    gram_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    gram = load(gram_name, prior["SOURCES"][gram_name])
    for name, digest in gram["SOURCE_HASHES"].items():
        gram["verify_source"](name, digest)
    half_gap, _, _, trace_five = gram["exposure_constants"]()
    shift = 6*arb(2).sqrt()*ball(RADIUS)
    require(half_gap > shift and (half_gap-shift)**2 > ball(GAP), "shifted Dirac gap")
    require((1-shift)**2 > ball("0.99"), "shifted lattice gap")
    a = (2*10**13 * (-arb(LIMIT)).exp())**2
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    old = load(old_name, prior["SOURCES"][old_name])
    scalar, dirac = old["flat_tail"](ball("0.99")*a), trace_five*(-(a-5)*ball(GAP)).exp()
    require(a > 5 and scalar < ball("2.29e-607") and dirac < ball("1.73e-73"), "heat tails")
    print("heat bounds", scalar.str(8), dirac.str(8), flush=True)
    sectors = (
        (group["SM_BETA"], group["SM_MATRIX"]),
        *(baseline["scalar_coefficients"]((q, w, c), n, group) for q, w, c, n, _ in FIELDS),
        *(group["dirac_group"](((q, w, c),)) for q, w, c, _, _ in FIELDS[:5]),
    )
    c, d = top["top_coefficients"](group)
    tails = (scalar,)*7 + (dirac,)*5
    return lambda angle, label: Flow(sectors, angle, label == "top", c, d, tails)


def check_signs(flow, bounds, sign, *, horizon=False):
    lo, hi = bounds
    times = (lo, hi, arb(LIMIT)) if horizon else (lo, hi)
    left, right, *_ = flow.evolve(times)
    require(left[3] > 0 > right[3], f"P time signs at {lo} and {hi}: {left[3]}, {right[3]}")
    _, _, speed = flow.tube(lo, hi-lo, left)
    residual = left[4] + arb(0, 1)*(hi-lo)*(speed[4]+arb(0, flow.tail))
    require(sign*residual > 0, f"R angle sign {sign}: {residual}")
    return residual


def certify_box(make, label, case):
    angles, times, rectangle, left_sign = case
    lo, hi = map(ball, rectangle)
    whole = make(box(*angles), label)
    left, right = whole.evolve((lo, hi))
    require(left[3] > 0 > right[3], f"{label} {angles}: P rectangle {left[3]}, {right[3]}")
    for angle, time, sign in zip(angles, times, (left_sign, -left_sign), strict=True):
        center = ball(time)
        half = ball("0.002")
        residual = check_signs(make(ball(angle), label), (center-half, center+half), sign)
        print(label, "s", angle, "R sign", sign, residual.lower().str(8),
              residual.upper().str(8), flush=True)
    print(label, "existence in +/-", angles, "t", rectangle, flush=True)


def spread_at(flow, endpoint):
    state, = flow.evolve((endpoint,))
    # R=A2-(A1+A3)/2, so the three signed gaps are P and R +/- P/2.
    p, r = state[3:5]
    return tuple(map(abs, (p, r-p/2, r+p/2)))


def certify_subsegments(make, label):
    for lo, hi, time in SUBSEGMENTS[label]:
        # Split rationally to limit interval dependency without holes.
        points = [F(lo)+(F(hi)-F(lo))*j/2 for j in range(3)]
        for left, right in zip(points[:-1], points[1:], strict=True):
            gaps = spread_at(make(box(left, right), label), ball(time))
            require(all(gap < ball(F(1, 1000)) for gap in gaps),
                    f"{label} rational segment {left}, {right}: {gaps}")
        print(label, "fixed t", time, "on +/-", (lo, hi), "spread < 1/1000", flush=True)


def hardy_z(t):
    phase = acb(arb(1)/4, t/2).lgamma().imag - t*arb.pi().log()/2
    value = acb(arb(1)/2, t).zeta() * acb(0, phase).exp()
    require(value.imag.contains(0), "Hardy Z is real")
    return value.real


def certify_ordinal(make):
    # LMFDB height is a locator. Strip counts and Hardy Z certify the ordinal.
    denominator = 2**48
    tick = (ball(HEIGHT)*denominator).floor().unique_fmpz()
    require(tick is not None, "dyadic height cell")
    left, right = (arb(j)/denominator for j in (tick, tick+1))
    counts = tuple(t.zeta_nzeros().unique_fmpz() for t in (left, right))
    require(counts == (ORDINAL-1, ORDINAL), f"ordinal counts: {counts}")
    require(hardy_z(left)*hardy_z(right) < 0, "Hardy Z sign change")
    height = left.union(right)
    theta_244, theta_724, theta_804 = ((1-arb(d)/1734).acos() for d in (244, 724, 804))
    u = height*(theta_724-theta_244)/(2*arb.pi())
    d = height*(theta_724-theta_804)/(2*arb.pi())
    u_turn = u.floor().unique_fmpz()
    d_turn = (d+arb(1)/2).floor().unique_fmpz()
    require(u_turn is not None and d_turn is not None, "clock windings")
    u -= u_turn
    angle = (d-d_turn)/ball(TURN)
    stability_distance = min(abs(u-edge).lower() for edge in (arb(0), arb(1)/2, arb(1)))
    require(stability_distance > ball("0.093"), "first clock away from both bad points")
    theta = load(THETA_SOURCE, THETA_SHA)
    x, y = theta["geometry"]()
    tail = theta["tail_bound"]()
    require(all(abs(theta["direct_theta"](x, y, tail, u, j)) > ball("0.09")
                for j in range(-2, 3)), "five direct theta moduli")
    require(ball("91.9111") < angle < ball("91.9115"), "positive outer angle")
    print("n", ORDINAL, "height ticks", tick, tick+1, "over 2^48",
          "strip counts", counts, "u", u.str(13), "s", angle.str(13), flush=True)
    print("five normalized theta moduli > 0.09", flush=True)
    for label, time, low, high, sign in (
        ("gauge", "26.905345", "0.00007", "0.0002", 1),
        ("top", "26.90346", "0.003", "0.004", -1),
    ):
        center, half = ball(time), ball("0.00002")
        flow = make(angle, label)
        residual = check_signs(flow, (center-half, center+half), sign, horizon=True)
        require(ball(low) < sign*residual < ball(high), f"{label} ordinal P-root spread")
        gaps = spread_at(flow, center)
        require(any(gap > ball(low) for gap in gaps) and all(gap < ball(high) for gap in gaps),
                f"{label} actual spread: {gaps}")
        print(label, "n", ORDINAL, "fixed t", time, "and sole P root through t=27: spread in",
              (low, high), flush=True)


def main():
    make = setup()
    for label, cases in CASES.items():
        for index in (0, 2, 1):
            certify_box(make, label, cases[index])
        certify_subsegments(make, label)
    certify_ordinal(make)


if __name__ == "__main__":
    main()
