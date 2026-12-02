#!/usr/bin/env python3
"""Certify two actual zeta ordinals in the fixed-two-mass full-tower flow."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
BODY = "ch39-fixed-body-wilson-top-crossing.py"
FIELD_SOURCE = "ch39-two-fixed-mass-periodic-scalars.py"
STABILITY = "ch39-adjacent-serre-real-phase-separation.md"
DIGESTS = {
    BODY: "b213467dabebefa8a3e0c54c5e881f890eee8f6e5026b1562232a2819fa1b2be",
    FIELD_SOURCE: "ed8f9b6f796550843ce7da2ac2cb54b5b140d3ac6196519efb580bf4e49c4009",
    STABILITY: "fbddeb3e1028f922f18663ad0cd5fb3b03402afdff63e1073e6ad895aa0c482f",
}
KK, M0 = 2*10**16, 1000
STOP = "26.90320645"
RADIUS = "9.35e-8"
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
# n, k, dyadic outer height interval, strict u and d enclosures, stability radius.
ZEROS = (
    (1665780304, 5336817, ("602267490.9375", "602267490.953125"),
     ("0.97213736899854510", "0.97213736899854511"),
     ("-9.33795355399e-8", "-9.33795355397e-8"), "0.0278"),
    (2852211511, 8877903, ("1001884150.15625", "1001884150.1875"),
     ("0.66082244122865152", "0.66082244122865153"),
     ("9.34152325953e-8", "9.34152325955e-8"), "0.1608"),
)
D12 = (1, -1, 0)
D23 = (0, 1, -1)
ROWS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), D12, D23)
CERTIFIED_CAPS = {
    1665780304: ("0.0000770", "0.0001421"),
    2852211511: ("0.00000582", "0.0001090"),
}


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check_source(name, expected):
    require(sha256((HERE/name).read_bytes()).hexdigest() == expected, f"source digest: {name}")


def hardy_z(height):
    half = arb(1)/2
    theta = acb(half/2, height/2).lgamma().imag - height*arb.pi().log()/2
    return (acb(0, theta).exp()*acb(half, height).zeta()).real


def hardy_sign(height):
    value = hardy_z(height)
    require(value > 0 or value < 0, f"Hardy sign undecided at {height}")
    return 1 if value > 0 else -1


def angles():
    theta244, theta724, theta804 = ((1-arb(i)/1734).acos() for i in (244, 724, 804))
    first = (theta724-theta244)/(2*arb.pi())
    difference = (theta804-theta724)/(2*arb.pi())
    for n, k, endpoints, u_bounds, d_bounds, stability in ZEROS:
        left, right = map(arb, endpoints)
        require(left.is_exact() and right.is_exact(), "outer endpoints must be exact")
        counts = (left.zeta_nzeros(), right.zeta_nzeros())
        require(counts[0].is_exact() and counts[0] == n-1 and
                counts[1].is_exact() and counts[1] == n, f"total counts at ordinal {n}")
        sign_left, sign_right = hardy_sign(left), hardy_sign(right)
        require(sign_left == -sign_right, f"outer Hardy sign change at ordinal {n}")
        for _ in range(86):
            midpoint = (left+right)/2
            require(midpoint.is_exact(), "dyadic bisection midpoint")
            if hardy_sign(midpoint) == sign_left:
                left = midpoint
            else:
                right = midpoint
        require(right-left <= arb(2)**-91, "isolating bracket width")
        height = left.union(right)
        phase = first*height
        lift = phase.floor().unique_fmpz()
        require(lift is not None, f"first-clock lift at ordinal {n}")
        u = phase-int(lift)
        d = k-difference*height
        require(arb(u_bounds[0]) < u < arb(u_bounds[1]), f"first clock at ordinal {n}")
        require(arb(d_bounds[0]) < d < arb(d_bounds[1]), f"difference clock at ordinal {n}")
        require(abs(d) < arb(RADIUS), f"nearest-integer difference lift at ordinal {n}")
        require(all(abs(u-wall) > arb(stability) for wall in (arb(0), arb(1)/2, arb(1))),
                f"stable first clock at ordinal {n}")
        print(f"zeta ordinal {n}: N=({n-1}, {n}), Z signs=({sign_left}, {sign_right}), k={k}")
        print(f"  gamma={height.str(34)}, u={u.str(26)}, d={d.str(17)}, stability>{stability}")
        yield n, d


def make_flow_class(top, sectors, c, d, scalar_tail, fermion_tail):
    ball, dot, project = top["ball"], top["dot"], top["project"]
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    # Reuse the time jets and Taylor step with two directly integrated differences.
    class FixedMassFlow(top["TopFlow"]):
        def __init__(self, angle, y_top):
            self.mass_squared = tuple(
                (arb(mass)/M0)**2 + 2*(q*(KK//M0)*angle)**2
                for q, _, _, _, mass in FIELDS
            )
            self.initial_gauge = tuple(2*two_pi/ball(g)**2 for g in top["GAUGE_INPUT"])
            self.initial_top = 2*y_top.log()
            projected_betas = tuple(tuple(ball(dot(row, b))/two_pi for row in ROWS)
                                    for b, _ in sectors)
            projected_matrices = tuple(tuple(tuple(ball(x)/norm for x in project(row, matrix))
                                              for row in ROWS) for _, matrix in sectors)
            self.betas = projected_betas[:1+len(FIELDS)]
            self.matrices = projected_matrices[:1+len(FIELDS)]
            self.c = tuple(ball(dot(row, c))/(2*two_pi*norm) for row in ROWS)
            self.d = tuple(2*two_pi*ball(x)/norm for x in d)
            self.self_top = ball(Fraction(9, 2))/norm
            tails = (scalar_tail,)*len(FIELDS)+(fermion_tail,)*5
            self.tail = ball("1e-80")
            for i, c_i in enumerate(self.c):
                omitted = sum(
                    bound*(abs(b[i])+sum(abs(x) for x in matrix[i])/10)
                    for bound, b, matrix in zip(tails, projected_betas[1:],
                                                 projected_matrices[1:], strict=True)
                )
                lipschitz = sum(abs(x) for matrix in self.matrices for x in matrix[i])/100
                require(omitted < self.tail, "full-tower vector field remainder")
                require(lipschitz+abs(c_i) < ball("0.25"), "gauge row Lipschitz bound")
            require(self.self_top+sum(self.d)/100 < ball("0.25"), "top row Lipschitz bound")

        def tube(self, t, h, state):
            span = t.union(t+h)
            pad = ball("0.1")
            tube = tuple(value+arb(0, pad) for value in state)
            require(all(a > 10 for a in tube[:3]) and tube[-1] < 0, "physical time tube")
            speed = self.jets(span, tube, 0)[0]
            require(all(h*(abs(v)+self.tail) < pad for v in speed), "first-exit tube")
            return span, tube, speed

        def end_state(self, end):
            t, step = arb(0), ball(Fraction(1, 512))
            gauge = self.initial_gauge
            state = (*(dot(row, gauge) for row in ROWS), self.initial_top)
            steps = int(((end/step).lower().floor()).unique_fmpz())
            for _ in range(steps):
                state = self.advance(t, step, state)
                t += step
            require(0 < end-t < step, "exact positive final step")
            return self.advance(t, end-t, state)

    return FixedMassFlow


def spectral_tails(body, top, end):
    prior = top["prior"]
    old_name = "ch39-periodic-scalars-zero-wilson-crossing.py"
    gap_name = "ch39-small-wilson-angle-excludes-all-common-matching-windows.py"
    checked = body["checked_source"]
    old = checked(old_name, prior["SOURCES"][old_name])
    gap = checked(gap_name, prior["SOURCES"][gap_name])
    for name, digest in gap["SOURCE_HASHES"].items():
        gap["verify_source"](name, digest)
    half_root, direction_norm, _, trace_five = gap["exposure_constants"]()
    displacement = 6*direction_norm*arb(RADIUS)
    require(displacement < half_root and (half_root-displacement)**2 > arb("0.11999"),
            "shifted Dirac gap")
    require(displacement < 1 and (1-displacement)**2 > arb("0.99"),
            "shifted nonzero scalar momenta")
    a = (arb(KK//M0)*(-end).exp())**2
    require(a > 5, "terminal heat parameter")
    scalar = old["flat_tail"](arb("0.99")*a)
    fermion = trace_five*(-arb("0.11999")*(a-5)).exp()
    require(scalar < arb("4e-737") and fermion < arb("3.3e-89"), "reported heat bounds")
    print(f"full-tower heat bounds: a={a.str(11)}, scalar={scalar.str(11)}, Dirac={fermion.str(11)}")
    return scalar, fermion


def main():
    ctx.prec, ctx.threads = 192, 1
    for name, digest in DIGESTS.items():
        check_source(name, digest)
    body = run_path(str(HERE/BODY))
    table = run_path(str(HERE/FIELD_SOURCE))
    top = body["top"]
    name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    source = body["checked_source"](name, top["prior"]["SOURCES"][name])
    family = tuple(field[:3] for field in FIELDS[:5])
    expected = tuple((*rep, 9+n, 10**9) for rep, n in zip(family, table["HEAVY"], strict=True))
    expected += tuple((*rep, n, 0) for rep, n in zip(family, table["LIGHT"], strict=True) if n)
    require(FIELDS == expected and family == ((1, 2, 3), (-4, 1, 3), (2, 1, 3), (-3, 2, 1), (6, 1, 1)),
            "fixed spectrum and mass table")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "fixed low-energy inputs")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in FIELDS),
               *(source["dirac_group"]((rep,)) for rep in family))
    c, d = top["top_coefficients"](source)
    end = arb(STOP)
    mu = M0*end.exp()
    require(482963273787050 < mu < 482963273787051, "reported matching scale")
    print(f"t={STOP}, mu/GeV={mu.str(17)}, scalar table={FIELDS}")
    flow = make_flow_class(top, sectors, c, d, *spectral_tails(body, top, end))
    y_lo, y_center, y_hi = top["Y_TOP"]
    y_band = top["box"](y_lo, y_hi)
    print(f"top input at 1 TeV: center={y_center}, full band=[{y_lo},{y_hi}]")
    for n, angle in angles():
        inputs = (("center", arb(y_center)), ("full band", y_band))
        for (label, y_top), cap in zip(inputs, CERTIFIED_CAPS[n], strict=True):
            state = flow(angle, y_top).end_state(end)
            require(all(a > arb("27.65") for a in state[:3]), f"positive matches for {n} at {label}")
            d12, d23 = state[3:5]
            pairs = (d12, d23, d12+d23)
            spread = max(abs(pair).abs_upper() for pair in pairs)
            print(f"{n} {label}: A={tuple(a.str(12) for a in state[:3])}")
            print(f"  D12,D23,D13={tuple(pair.str(11) for pair in pairs)}, certified spread<{cap}")
            require(spread < arb(cap) < arb("0.001"), f"strict absolute spread for {n} at {label}")
        energy_lower = arb("0.0081858")*angle**2
        energy_upper = 1060*angle**2
        require(energy_lower > arb("7.13e-17") and energy_upper < arb("9.26e-12"),
                "relative one-loop angular energy")
    print("both ordinals: relative one-loop angular energy / M_KK^4 in (7.13e-17, 9.26e-12)")


if __name__ == "__main__":
    main()
