#!/usr/bin/env python3
"""Certify two specified actual zeta ordinals at one pure-gauge scale."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
BODY = "ch39-fixed-body-wilson-top-crossing.py"
FIELD_SOURCE = "ch39-two-fixed-mass-periodic-scalars.py"
STABILITY = "ch39-adjacent-serre-real-phase-separation.py"
DIGESTS = {
    BODY: "b213467dabebefa8a3e0c54c5e881f890eee8f6e5026b1562232a2819fa1b2be",
    FIELD_SOURCE: "ed8f9b6f796550843ce7da2ac2cb54b5b140d3ac6196519efb580bf4e49c4009",
    STABILITY: "9ddf7f89aa34cbad60ae2c545f7ef7e4ecdd178b8cc526f8ab44f25524548f30",
}
KK, M0 = 2*10**16, 1000
STOP = "26.9053541"
RADIUS = "9.20e-8"
FIELDS = (
    (1, 2, 3, 10, 10**9), (-4, 1, 3, 9, 10**9), (2, 1, 3, 9, 10**9),
    (-3, 2, 1, 15, 10**9), (6, 1, 1, 9, 10**9),
    (1, 2, 3, 2, 0), (-4, 1, 3, 1, 0),
)
# n, k, dyadic outer height interval, strict u and d enclosures, stability radius.
ZEROS = (
    (991831665, 3269801, ("369001755.9375", "369001755.953125"),
     ("0.0599085285402630", "0.0599085285402632"),
     ("9.1835922872e-8", "9.1835922875e-8"), "0.0599",
     ("6.3832e-5", "6.3863e-5"), ("6.90e-17", "8.95e-12")),
    (1939980794, 6164177, ("695636259.5", "695636259.515625"),
     ("0.3823153727909934", "0.3823153727909937"),
     ("-9.1908832980e-8", "-9.1908832976e-8"), "0.1176",
     ("1.05868e-4", "1.05898e-4"), ("6.91e-17", "8.96e-12")),
)
D12 = (1, -1, 0)
D23 = (0, 1, -1)
ROWS = ((1, 0, 0), (0, 1, 0), (0, 0, 1), D12, D23)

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
    for n, k, endpoints, u_bounds, d_bounds, stability, spread, energy in ZEROS:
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
        yield n, u, d, spread, energy


def make_flow_class(top, sectors, scalar_tail, fermion_tail):
    ball, dot, project = top["ball"], top["dot"], top["project"]
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2
    # Use the pure-gauge jets and the general first-exit Taylor step.
    class FixedMassFlow(top["prior"]["Flow"]):
        advance = top["TopFlow"].advance

        def __init__(self, angle):
            self.mass_squared = tuple(
                (arb(mass)/M0)**2 + 2*(q*(KK//M0)*angle)**2
                for q, _, _, _, mass in FIELDS
            )
            self.initial_gauge = tuple(2*two_pi/ball(g)**2 for g in top["GAUGE_INPUT"])
            projected_betas = tuple(tuple(ball(dot(row, b))/two_pi for row in ROWS)
                                    for b, _ in sectors)
            projected_matrices = tuple(tuple(tuple(ball(x)/norm for x in project(row, matrix))
                                              for row in ROWS) for _, matrix in sectors)
            self.betas = projected_betas[:1+len(FIELDS)]
            self.matrices = projected_matrices[:1+len(FIELDS)]
            tails = (scalar_tail,)*len(FIELDS)+(fermion_tail,)*5
            self.tail = ball("1e-80")
            for i in range(len(ROWS)):
                omitted = sum(
                    bound*(abs(b[i])+sum(abs(x) for x in matrix[i])/10)
                    for bound, b, matrix in zip(tails, projected_betas[1:],
                                                 projected_matrices[1:], strict=True)
                )
                lipschitz = sum(abs(x) for matrix in self.matrices for x in matrix[i])/100
                require(omitted < self.tail, "full-tower vector field remainder")
                require(lipschitz < ball("0.25"), "gauge row Lipschitz bound")

        def jets(self, t, state, order):
            return super().jets(t, state[:3], order)

        def tube(self, t, h, state):
            span = t.union(t+h)
            pad = ball("0.1")
            tube = tuple(value+arb(0, pad) for value in state)
            require(all(a > 10 for a in tube[:3]), "positive gauge time tube")
            speed = self.jets(span, tube, 0)[0]
            require(all(h*(abs(v)+self.tail) < pad for v in speed), "first-exit tube")
            return span, tube, speed

        def end_state(self, end):
            t, step = arb(0), ball(Fraction(1, 512))
            gauge = self.initial_gauge
            state = tuple(dot(row, gauge) for row in ROWS)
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
    require(scalar < arb("5.65e-734") and fermion < arb("7.82e-89"), "reported heat bounds")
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
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583"), "fixed low-energy gauge center")
    sectors = ((source["SM_BETA"], source["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], source) for row in FIELDS),
               *(source["dirac_group"]((rep,)) for rep in family))
    end = arb(STOP)
    mu = M0*end.exp()
    require(484001624469813 < mu < 484001624469814, "reported matching scale")
    print(f"t={STOP}, mu/GeV={mu.str(17)}, scalar table={FIELDS}")
    flow = make_flow_class(top, sectors, *spectral_tails(body, top, end))
    theta = run_path(str(HERE/STABILITY))
    x, y = theta["geometry"]()
    tail = theta["tail_bound"]()
    for n, u, angle, spread, energy in angles():
        norms = tuple(abs(theta["direct_theta"](x, y, tail, u, j)) for j in range(-2, 3))
        require(all(value > arb("0.05") for value in norms), f"nonvanishing theta sections at {n}")
        print(f"  normalized theta moduli j=-2..2: {tuple(value.str(12) for value in norms)}")
        state = flow(angle).end_state(end)
        require(all(a > arb("27") for a in state[:3]), f"positive matches for {n}")
        d12, d23 = state[3:5]
        pairs = (d12, d23, d12+d23)
        spread_upper = max(abs(pair).abs_upper() for pair in pairs)
        spread_lower = max(abs(pair).abs_lower() for pair in pairs)
        print(f"{n}: A={tuple(a.str(15) for a in state[:3])}")
        print(f"  D12,D23,D13={tuple(pair.str(15) for pair in pairs)}")
        print(f"  spread between {spread_lower.str(16)} and {spread_upper.str(16)}", flush=True)
        require(0 < arb(spread[0]) < spread_lower <= spread_upper < arb(spread[1]) < arb("0.001"),
                f"strict reported spread for {n}")
        energy_lower = arb("0.0081858")*angle**2
        energy_upper = 1060*angle**2
        print(f"  relative energy between {energy_lower.str(14)} and {energy_upper.str(14)}")
        require(0 < arb(energy[0]) < energy_lower < energy_upper < arb(energy[1]),
                f"reported positive relative one-loop angular energy for {n}")


if __name__ == "__main__":
    main()
