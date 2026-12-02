#!/usr/bin/env python3
"""Certify actual zeta ordinates and the fixed two-mass full-tower match."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
ANGLE = "ch39-fixed-body-wilson-top-crossing.py"
GAUGE = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
GRAM = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
FLAT = "ch39-periodic-scalars-zero-wilson-crossing.py"
THETA = "ch39-cyclic-serre-explicit-first-zero-theta.py"
SERRE = "ch39-metric-serre-three-charge-self-dual-bundle.py"
DIGESTS = {
    ANGLE: "b213467dabebefa8a3e0c54c5e881f890eee8f6e5026b1562232a2819fa1b2be",
    GAUGE: "1eb4217abf64e6b6be38a20cf39a8ce4355d8a4163844f3d20b2d48e8dd4d883",
    GRAM: "3c4cbd4f14ef7b8fbc3ac5560e9256ffd583d9a5ff6cb09f98a7b0f09b3b6778",
    FLAT: "45f6316dcf0f9ca6681b7eea1012730a478495dc89db2c80c31925d3ffb3ae0f",
    THETA: "7c3fba537e7f62611e1856f140e26d468abd225ae99fb8810063c48392c41852",
    SERRE: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}

MU0, KK = 1000, 2 * 10**16
FIELDS = (
    (1, 2, 3, 10, 10**9),
    (-4, 1, 3, 9, 10**9),
    (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9),
    (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0),
    (-4, 1, 3, 1, 0),
)
TOP = "0.8616"
CASES = (
    ("pure gauge", 61_929_922, 241_418, "27244369.28018767",
     ("26.90534575", "26.90534615"), ("0.000103", "0.000106")),
    ("SM top", 332_714_659, 1_168_066, "131817931.75175984",
     ("26.90315465", "26.90315510"), ("0.000620", "0.000623")),
)
D13 = (1, 0, -1)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def verified_source(name, digest):
    source = (HERE / name).read_bytes()
    require(sha256(source).hexdigest() == digest, f"source digest: {name}")
    return source


def checked_module(name):
    # Preserve the older marked-period and theta checks under python -O.
    namespace = {"__file__": str(HERE / name), "__name__": "<checked replay>"}
    exec(compile(verified_source(name, DIGESTS[name]), str(HERE / name), "exec", optimize=0),
         namespace)
    return namespace


def hardy(t):
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t * arb.pi().log() / 2
    return (acb(arb(1) / 2, t).zeta() * acb(0, theta).exp()).real


def isolate(ordinal, event, seed, ball):
    # Endpoints are dyadic and independent of acb.zeta_zero's returned ball.
    ticks = 2**40
    middle = round(Fraction(seed) * ticks)
    left, right = (arb(middle + offset) / ticks for offset in (-2**15, 2**15))
    require(left.is_exact() and right.is_exact(), "exact count endpoints")
    require(left.zeta_nzeros() == ordinal - 1 and right.zeta_nzeros() == ordinal,
            "full-strip zero counts")
    require(hardy(left) * hardy(right) < 0, "independent Hardy sign crossing")
    zero = acb.zeta_zero(ordinal)
    gamma = zero.imag
    require(zero.real == arb(1) / 2 and left < gamma < right, "ordinal ball")
    th244, th724, th804 = ((1 - arb(k) / 1734).acos() for k in (244, 724, 804))
    a, b = ((th724 - th244) / (2 * arb.pi()), (th804 - th724) / (2 * arb.pi()))
    turns = a * gamma
    winding = turns.floor().unique_fmpz()
    require(winding is not None, "first-clock winding")
    u, d = turns - int(winding), event - b * gamma
    require(0 < u < 1 and abs(u - ball("0.5")) > ball("0.001"), "first-clock guard")
    require(0 < abs(d) < ball("1e-7") and abs(d) < arb(1) / 2, "signed angle lift")
    print("event", event, "ordinal", ordinal, "counts", (ordinal - 1, ordinal))
    print("gamma", gamma.str(23), "u", u.str(20), "d (turns)", d.str(18))
    return u, d


def certify_stability(u, theta, serre):
    x, y, steps, shifts = theta["marked_geometry"](serre)
    pairs = tuple(tuple(a + b for a, b in zip(v, w, strict=True))
                  for v, w in zip(steps, steps[1:] + steps[:1], strict=True))
    require(pairs[0] == (1, 1, 0, 0) and shifts == (4, 3, 2, 1), "marked orbit")
    require(all(gcd(*(a - b for a, b in zip(v, w, strict=True))) == 1
                for v, w in combinations(pairs, 2)), "primitive point differences")
    tail = theta["theta_tail"](1)
    require(0 < tail < arb("3.09e-43"), "theta tail")
    point = tuple(u * entry for entry in pairs[0])
    moduli = []
    for j in range(5):
        translate = tuple(z - arb(j * shift) / 5
                          for z, shift in zip(point, shifts, strict=True))
        value = theta["normalized_theta"](x, y, translate, 1, (1, 1), (1, 0), tail)
        magnitude = abs(value)
        require(magnitude > arb("0.001"), "five theta divisors avoided")
        moduli.append(magnitude.str(12))
    print("theta moduli j=0..4", ", ".join(moduli))


def flow_model(angle, gauged, scalar_tail, fermion_tail, baseline, group):
    top = baseline["top"]
    ball, dot, project = (top[key] for key in ("ball", "dot", "project"))
    rows = (*top["UNIT"], D13, top["D23"])
    zero = (0, 0, 0)
    if gauged:
        c, d = top["top_coefficients"](group)
    else:
        c, d = zero, zero
    family = tuple(field[:3] for field in FIELDS[:5])
    sectors = (
        (group["SM_BETA"], group["SM_MATRIX"]),
        *(baseline["scalar_coefficients"]((q, weak, color), copies, group)
          for q, weak, color, copies, _ in FIELDS),
        *(group["dirac_group"]((rep,)) for rep in family),
    )
    require(tuple(sum(sector[0][i] for sector in sectors[1:6]) for i in range(3))
            == (Fraction(199, 30), Fraction(15, 2), Fraction(19, 3)), "heavy beta")
    require(tuple(sum(sector[0][i] for sector in sectors[6:8]) for i in range(3))
            == (Fraction(1, 3), 1, Fraction(5, 6)), "light beta")
    require(tuple(sum(sector[0][i] for sector in sectors[8:]) for i in range(3))
            == (Fraction(8, 3),) * 3, "fermion beta")

    class WilsonFlow(top["TopFlow"]):
        def __init__(self):
            self.two_pi = 2 * arb.pi()
            self.norm = 2 * self.two_pi**2
            self.initial_gauge = tuple(2 * self.two_pi / ball(g)**2 for g in top["GAUGE_INPUT"])
            self.initial_top = 2 * ball(TOP).log() if gauged else arb(-1)
            self.mass_squared = tuple(arb((mass // MU0)**2) + 2 * (q * (KK // MU0) * angle)**2
                                      for q, _, _, _, mass in FIELDS)
            self.betas = tuple(tuple(ball(dot(row, b)) / self.two_pi for row in rows)
                               for b, _ in sectors[:8])
            self.matrices = tuple(tuple(tuple(ball(x) / self.norm for x in project(row, B))
                                        for row in rows) for _, B in sectors[:8])
            self.c = tuple(ball(dot(row, c)) / (2 * self.two_pi * self.norm) for row in rows)
            self.d = tuple(2 * self.two_pi * ball(x) / self.norm for x in d)
            self.self_top = ball(Fraction(9, 2)) / self.norm if gauged else arb(0)
            self.tail = ball("1e-65")
            for row, yukawa in zip(rows, self.c, strict=True):
                projected = tuple(project(row, B) for _, B in sectors)
                forcing = sum(
                    k * (abs(ball(dot(row, b))) / self.two_pi
                         + sum(abs(ball(x)) for x in m) / (10 * self.norm))
                    for k, (b, _), m in zip((scalar_tail,) * 7 + (fermion_tail,) * 5,
                                             sectors[1:], projected[1:], strict=True)
                )
                require(forcing < self.tail, "full-tower forcing")
                partial = sum(abs(ball(x)) for m in projected[:8] for x in m)
                require(partial / (100 * self.norm) + abs(yukawa) < ball("0.25"),
                        "Lipschitz bound for gauge rows")
            require(self.self_top + sum(self.d) / 100 < ball("0.25"),
                    "Lipschitz bound for top row")

        def to_bracket(self, lo, hi):
            step = arb(1) / 512
            t = arb(0)
            gauge = self.initial_gauge
            state = (*gauge, dot(D13, gauge), dot(top["D23"], gauge), self.initial_top)
            steps = int((lo / step).floor().unique_fmpz())
            for _ in range(steps):
                state = self.advance(t, step, state)
                t += step
            require(0 < lo - t < step, "final step")
            left = self.advance(t, lo - t, state)
            _, _, speed = self.tube(lo, hi - lo, left)
            right = self.advance(lo, hi - lo, left)
            reach = arb(0, 1) * (hi - lo)
            residual = left[4] + reach * (speed[4] + arb(0, self.tail))
            gauge_box = tuple(left[i] + reach * (speed[i] + arb(0, self.tail))
                              for i in range(3))
            return left[3], right[3], residual, gauge_box

    return WilsonFlow()


def main():
    ctx.prec, ctx.threads = 160, 1
    baseline, group, gram, flat = (checked_module(name) for name in (ANGLE, GAUGE, GRAM, FLAT))
    theta, serre = (checked_module(name) for name in (THETA, SERRE))
    ball = baseline["ball"]
    for name, digest in gram["SOURCE_HASHES"].items():
        verified_source(name, digest)
    half_root, line_norm, _, trace_five = gram["exposure_constants"]()
    max_shift = 6 * line_norm * ball("1e-7")
    require(line_norm < ball("1.415") and half_root > max_shift, "character shift")
    require((half_root - max_shift)**2 > ball("0.11999"), "fermion spectral gap")
    require((1 - max_shift)**2 > ball("0.99"), "scalar excited spectrum")
    a = (arb(KK // MU0) * (-arb(27)).exp())**2
    require(a > 5 and 27 < (arb(KK) / MU0).log(), "scale cutoff")
    scalar_tail = flat["flat_tail"](ball("0.99") * a)
    fermion_tail = trace_five * (-(a - 5) * ball("0.11999")).exp()
    require(scalar_tail < ball("1e-600") and fermion_tail < ball("1e-72"),
            "analytic heat-trace tails")
    print("1 TeV gauge inputs", baseline["top"]["GAUGE_INPUT"], "KK", KK, "spin 0011")
    print("fixed scalars", FIELDS)
    print("t <= 27: scalar excited tail < 1e-600, fermion tower heat < 1e-72")
    # Same-connection one-loop potential of the nine families plus extra
    # scalars. Use the directional winding-moment bound from ad7a1ba2.
    moment = 8 * 120 + sum(q*q*weak*color*copies for q, weak, color, copies, _ in FIELDS)
    shell = 8 * (20 * arb(3).zeta() + 10 * arb(5).zeta())
    coefficient = 3 * moment * shell / (8 * arb(5).sqrt() * arb.pi()**6)
    require(moment == 2214 and coefficient < 107, "relative potential upper bound")
    for label, ordinal, event, seed, times, bounds in CASES:
        print(label, "y_t", TOP if label == "SM top" else "omitted")
        u, d = isolate(ordinal, event, seed, ball)
        certify_stability(u, theta, serre)
        energy_lower, energy_upper = ball("0.0081858") * d**2, 107 * d**2
        require(energy_lower > ball("6e-17") and energy_upper < ball("1e-12"),
                "positive relative Wilson energy")
        print("one-loop relative energy", energy_lower.str(12), "< delta V / KK^4 <",
              energy_upper.str(12))
        flow = flow_model(d, label == "SM top", scalar_tail, fermion_tail, baseline, group)
        lo, hi = map(ball, times)
        left, right, residual, gauge_box = flow.to_bracket(lo, hi)
        require(left > 0 > right, f"{label}: D13 bracket {left} {right}")
        require(all(A > 10 for A in gauge_box), "positive couplings at match")
        lower, upper = map(ball, bounds)
        require(0 < lower < residual < upper < ball("0.001"),
                f"{label}: D23 residual {residual}")
        print("t faces", times, "D13", left.str(12), right.str(12))
        print("mu (GeV)", (MU0 * lo.union(hi).exp()).str(12))
        print("gauge box", *(A.str(12) for A in gauge_box))
        print("D23 at A1=A3", residual.str(12), "Delta bounds", bounds)


if __name__ == "__main__":
    main()
