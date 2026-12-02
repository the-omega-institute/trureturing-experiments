#!/usr/bin/env python3
"""Certify the fixed-scale gauge window for every periodic scalar A4 grid."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
WINDOW_SOURCE = "ch39-two-fixed-mass-full-top-extended-joint-box.py"
WINDOW_SHA = "a1c30f7b0ff6285967a2e835fa1bc6ad61246213bf87e6198f555a339bea984b"
CONTINUOUS_CAPS = ("0.000462851490", "0.000193", "0.000464422686")


def heat_difference(a, maximum_shift, continuum_tail, require):
    # The first four residues determine the fifth. At maximum residue j,
    # there are at most (2j+1)^4-(2j-1)^4 = 64j^3+16j possibilities.
    require(a > 1714 and 0 < maximum_shift < 1, "heat scale and twist radius")
    gap_factor = 4*(1-maximum_shift)**2/arb.pi()**2
    # With j >= 1, the shell prefactor grows by at most 8 and
    # (j+1)^2-j^2 >= 3. Use even the weaker heat scale a > 1700.
    decay = 1700*gap_factor
    finite_tail = 80*(-decay).exp()/(1-8*(-3*decay).exp())
    require(finite_tail < arb("1e-295"), "finite nonprincipal heat tail")
    require(continuum_tail < arb("4e-737"), "continuous nonprincipal heat tail")
    # Taylor bounds for sinc squared at L >= 2. The mean value theorem
    # and sup_{x >= 0} x exp(-x) = 1/e bound the principal heat shift.
    rho = (arb.pi()*maximum_shift/2)**2/3
    require(0 < rho < 1, "positive principal dispersion lower bound")
    principal = rho/((1-rho)*arb(1).exp())
    total = principal + finite_tail + continuum_tail
    require(total < arb("9.521e-14"), "all-L scalar weight perturbation")
    print(f"rho={rho.str(13)}, finite tail={finite_tail.str(13)}, "
          f"continuum tail={continuum_tail.str(13)}, heat difference={total.str(13)}")
    return total


def flow_difference(top, sectors, rows, c, d, heat_error, fermion_tail, end, require):
    """Bound the comparison independently of the trajectory integrator."""
    ball, dot, project = (top[name] for name in ("ball", "dot", "project"))
    two_pi = 2*arb.pi()
    norm = 2*two_pi**2

    def weights(row, entries):
        return sum(abs(ball(dot(row, b)))/two_pi
                   + sum(abs(ball(x)) for x in project(row, matrix))/(10*norm)
                   for b, matrix in entries)

    scalar_norms = [weights(row, sectors[1:-5]) for row in rows]
    require(all(value < arb("2.187") for value in scalar_norms),
            "all five scalar projections on A_i > 10")
    require(all(fermion_tail*weights(row, sectors[-5:]) < arb("1e-80") for row in rows),
            "separate Dirac remainder bound in each flow")
    gauge_lipschitz = [
        sum(abs(ball(x)) for _, matrix in sectors[:-5]
            for x in project(row, matrix))/(100*norm)
        + abs(ball(dot(row, c)))/(2*two_pi*norm)
        for row in rows
    ]
    top_lipschitz = ball(Fraction(9, 2))/norm + 2*two_pi*sum(abs(ball(x)) for x in d)/(100*norm)
    row_lipschitz = (*gauge_lipschitz, top_lipschitz)
    require(all(value < arb("0.25") for value in row_lipschitz),
            "principal-field Jacobian row sums on A_i > 10, z < 0")
    speed_error = max(value.upper() for value in scalar_norms)*heat_error + 2*arb("1e-80")
    require(speed_error < arb("2.083e-13"), "vector field comparison budget")
    factor = 4*((end/4).exp()-1)
    error_cap = arb("6.94e-10")
    require(factor*arb("2.083e-13") < error_cap, "Gronwall coordinate budget")
    print("scalar projection norms:", tuple(value.str(12) for value in scalar_norms))
    print("principal Jacobian row sums:", tuple(value.str(12) for value in row_lipschitz))
    print(f"velocity error < 2.083e-13, integrated factor={factor.str(14)}, "
          "coordinate error < 6.94e-10")
    return error_cap


def replay_tubes(flow, top, edges, parts, end, coordinate_error, require):
    class FlowWithMargins(flow):
        gauge_lower = None
        top_upper = None

        def tube(self, t, h, state):
            span, tube, speed = super().tube(t, h, state)
            lower = min(value.lower() for value in tube[:3])
            upper = tube[-1].upper()
            if self.gauge_lower is None or lower < self.gauge_lower:
                self.gauge_lower = lower
            if self.top_upper is None or upper > self.top_upper:
                self.top_upper = upper
            return span, tube, speed

    y_lo, _, y_hi = top["Y_TOP"]
    y_band = top["box"](y_lo, y_hi)
    for (lo, hi), count, cap in zip(edges, parts, CONTINUOUS_CAPS, strict=True):
        spread, gauge_lower, top_upper = arb(0), arb("inf"), arb("-inf")
        for index in range(count):
            left = lo + (hi-lo)*index/count
            right = lo + (hi-lo)*(index+1)/count
            angle = top["ball"](left).union(top["ball"](right))
            instance = FlowWithMargins(angle, y_band)
            state = instance.end_state(end)
            gauge_lower = min(gauge_lower, instance.gauge_lower)
            top_upper = max(top_upper, instance.top_upper)
            d12, d23 = state[3:5]
            spread = max(spread, *(abs(diff).upper() for diff in (d12, d23, d12+d23)))
        require(gauge_lower > 11 and top_upper < arb("-0.17"), "positive all-time tube margins")
        require(coordinate_error < 1 and coordinate_error < arb("0.17"), "first-exit closure")
        require(spread < arb(cap), "replayed continuum spread")
        finite_cap = arb(cap)+2*coordinate_error
        require(finite_cap < arb("0.000465"), "retained finite-grid spread")
        print(f"10^9 |d| in [{float(10**9*lo):.2f}, {float(10**9*hi):.2f}], {count} cells: "
              f"A_i lower={gauge_lower.str(13)}, z upper={top_upper.str(13)}, "
              f"continuous spread={spread.str(14)}, grid spread < {finite_cap.str(13)}", flush=True)


def main():
    ctx.prec, ctx.threads = 192, 1
    window_path = HERE/WINDOW_SOURCE
    if sha256(window_path.read_bytes()).hexdigest() != WINDOW_SHA:
        raise RuntimeError(f"source digest: {WINDOW_SOURCE}")
    window = run_path(str(window_path))
    checked = window["checked_source"]
    prior = checked(window["PRIOR"], window["PRIOR_SHA"])
    cert = checked(prior["FLOW_SOURCE"], prior["FLOW_SHA"])
    require = cert["require"]
    edges = window["check_boxes"](prior, cert)
    for name, digest in cert["DIGESTS"].items():
        cert["check_source"](name, digest)
    body = run_path(str(HERE/cert["BODY"]))
    top = body["top"]
    group_name = "ch39-adjacent-fixed-kk-coupled-two-loop-threshold-flow.py"
    group = body["checked_source"](group_name, top["prior"]["SOURCES"][group_name])
    fields = cert["FIELDS"]
    kk, m0 = cert["KK"], cert["M0"]
    require((kk, m0) == (2*10**16, 1000) and max(abs(row[0]) for row in fields) == 6,
            "fixed KK normalization and maximal scalar charge")
    require(top["GAUGE_INPUT"] == ("0.467453", "0.63811", "1.0583")
            and top["Y_TOP"] == ("0.8573", "0.8616", "0.8659"), "fixed low-energy inputs")
    sectors = ((group["SM_BETA"], group["SM_MATRIX"]),
               *(body["scalar_coefficients"](row[:3], row[3], group) for row in fields),
               *(group["dirac_group"]((row[:3],)) for row in fields[:5]))
    c, d = top["top_coefficients"](group)
    end = arb(cert["STOP"])
    require(482963273787050 < m0*end.exp() < 482963273787051, "fixed scale in GeV")
    scalar_tail, fermion_tail = cert["spectral_tails"](body, top, end)
    a = (arb(kk//m0)*(-end).exp())**2
    maximum_shift = 6*top["ball"](edges[-1][1])
    heat_error = heat_difference(a, maximum_shift, scalar_tail, require)
    error = flow_difference(top, sectors, cert["ROWS"], c, d, heat_error, fermion_tail, end, require)
    flow = cert["make_flow_class"](top, sectors, c, d, scalar_tail, fermion_tail)
    parts = (window["PARTS"], prior["CELLS"], window["PARTS"])
    replay_tubes(flow, top, edges, parts, end, error, require)
    print("all integer L >= 2: fixed full-top spread < 0.000465 on the reflected joint box")


if __name__ == "__main__":
    main()
