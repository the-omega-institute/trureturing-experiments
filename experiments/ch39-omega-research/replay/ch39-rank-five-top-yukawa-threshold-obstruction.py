#!/usr/bin/env python3
"""Validated sharp-threshold gauge and third-generation Yukawa running."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
INPUT_BOX = "ch39-rank-five-input-box-two-doublets"
INPUT_HASHES = {
    INPUT_BOX + ".md": "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    INPUT_BOX + ".py": "a6740e7dbf88897d21442e00e5025972bf1b53f5708dffa24fed1756c91c85b6",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.py":
        "37052827c995e39cb74ace1f28997a5a438d8c4a6449135fbda95734dea028da",
}

# Antusch, Hinze and Saad, arXiv:2510.01312v2, table 2 at 1 TeV.
YUKAWA_BOX = tuple(tuple(map(F, pair)) for pair in (
    ("0.8573", "0.8659"), ("0.01392", "0.01410"), ("0.010099", "0.010103"),
))
# Buttazzo et al., JHEP 12 (2013) 089, eqs. (96)-(98) and (101)-(103).
# The outer index of GAUGE_YUKAWA lists the gauge-equation columns t, b, tau.
GAUGE_YUKAWA = (
    (F(17, 10), F(3, 2), F(2)),
    (F(1, 2), F(3, 2), F(2)),
    (F(3, 2), F(1, 2), F(0)),
)
YUKAWA_SELF = (
    (F(9, 2), F(3, 2), F(1)),
    (F(3, 2), F(9, 2), F(1)),
    (F(3), F(3), F(5, 2)),
)
YUKAWA_GAUGE = (
    (F(17, 20), F(9, 4), F(8)),
    (F(1, 4), F(9, 4), F(8)),
    (F(9, 4), F(9, 4), F(0)),
)
STEPS_PER_UNIT = 64
END = 28
ROOT_LEFT, ROOT_RIGHT = F(49, 2), F(197, 8)


def verify_hashes(hashes):
    for name, expected in hashes.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name


def bounds(label, value, lower, upper):
    assert arb(lower) < value < arb(upper), (label, value, lower, upper)
    print(f"{label} in ({lower}, {upper})")


def exposure(time, threshold):
    difference = time - threshold
    if difference >= 0:
        return difference
    if difference <= 0:
        return arb(0)
    return arb(0).union(difference.upper())


def integrate(inputs, threshold_low, threshold_high, flavor_count):
    pi, to_arb, dot = (inputs[name] for name in ("PI", "as_arb", "dot"))
    gauge_coeffs = tuple(inputs["two_loop_coefficients"]())
    b_sm = tuple(to_arb(v) for v in inputs["SM_B"])
    b_doublet = tuple(to_arb(v) for v in inputs["L_B"])
    t_coeff, l_coeff = (inputs[name] for name in ("T_COEFF", "M_COEFF"))
    gauge_min, gauge_max = (inputs["box_couplings"]((sign,) * 3) for sign in (-1, 1))
    a_low = inputs["inverse_couplings"](gauge_max)
    a_high = inputs["inverse_couplings"](gauge_min)
    initial_a = tuple(lo.union(hi) for lo, hi in zip(a_low, a_high))
    t_initial = inputs["extrema"](t_coeff, pi)
    l_initial = inputs["extrema"](l_coeff, pi)
    zero_to_one = arb(0).union(arb(1))
    h = to_arb(F(1, STEPS_PER_UNIT))

    projected_gauge = tuple(tuple(
        tuple(-to_arb(dot(vector, col)) / (8*pi) for col in zip(*matrix))
        for vector in (t_coeff, l_coeff)
    ) for _, matrix in gauge_coeffs)
    gauge_factor = 1 / (8*pi**2)
    yukawa_factor = 1 / (32*pi**3)
    matrices = tuple(tuple(tuple(-to_arb(v)*gauge_factor for v in row)
                           for row in matrix) for _, matrix in gauge_coeffs)
    gauge_yukawa = tuple(tuple(to_arb(v)*yukawa_factor for v in row)
                         for row in zip(*GAUGE_YUKAWA[:flavor_count]))
    yukawa_t = tuple(pi*to_arb(dot(t_coeff, col))*yukawa_factor
                     for col in GAUGE_YUKAWA[:flavor_count])
    yukawa_l = tuple(pi*to_arb(dot(l_coeff, col))*yukawa_factor
                     for col in GAUGE_YUKAWA[:flavor_count])
    yukawa_w = tuple(to_arb(dot(inputs["W_PROJ"], col))*yukawa_factor
                     for col in GAUGE_YUKAWA[:flavor_count])
    yukawa_self = tuple(tuple(to_arb(v) for v in row[:flavor_count])
                        for row in YUKAWA_SELF[:flavor_count])
    yukawa_gauge = tuple(tuple(to_arb(v) for v in row) for row in YUKAWA_GAUGE[:flavor_count])
    squares = tuple(to_arb(lo**2).union(to_arb(hi**2)) for lo, hi in YUKAWA_BOX[:flavor_count])
    square_speed = (to_arb(F(1, 4)),) + (to_arb(F(1, 4096)),) * (flavor_count - 1)
    gauge_speed = to_arb(F(1, 8))
    q = (arb(0),) * 3
    gauge_t = gauge_l = arb(0)
    integrals = (arb(0),) * flavor_count
    root_index_low = int(ROOT_LEFT * STEPS_PER_UNIT)
    root_index_high = int(ROOT_RIGHT * STEPS_PER_UNIT)
    root_gauge_l = root_integrals = None

    for k in range(END * STEPS_PER_UNIT):
        left, right = k*h, (k+1)*h
        time = left.union(right)
        # Both physical thresholds lie in this range, independently of their split.
        # Resolving the time envelope of the exact one-loop term avoids accumulating
        # uncertain one-loop slopes on all slabs that can contain a threshold.
        v = (2*exposure(left, threshold_high)).union(2*exposure(right, threshold_low))
        tree = tuple(a - (bi*time + di*v)/(2*pi)
                     for a, bi, di in zip(initial_a, b_sm, b_doublet))
        q_tube = tuple(item + arb(0, h*gauge_speed) for item in q)
        a_tube = tuple(a + item for a, item in zip(tree, q_tube))
        x_tube = tuple(x + arb(0, h*speed) for x, speed in zip(squares, square_speed))
        assert all(a > 0 for a in a_tube), (k, a_tube)
        assert all(x > 0 for x in x_tube), (k, x_tube)
        inverse = tuple(1/a for a in a_tube)
        g_sq = tuple(4*pi*a for a in inverse)
        dx = tuple(x*(dot(row, x_tube) - dot(g_row, g_sq))/(8*pi**2)
                   for x, row, g_row in zip(x_tube, yukawa_self, yukawa_gauge))
        assert all(abs(d) < speed for d, speed in zip(dx, square_speed)), (k, dx)
        active = (0,) if right < threshold_low else (2,) if left > threshold_high else (0, 1, 2)
        da_y = tuple(dot(row, x_tube) for row in gauge_yukawa)
        rhs = tuple(
            tuple(dot(row, inverse) + dy for row, dy in zip(matrices[n], da_y))
            for n in active
        )
        projected = tuple(tuple(dot(row, inverse) for row in projected_gauge[n]) for n in active)
        dq = rhs[0]
        dt, dl = projected[0]
        for next_dq, (next_dt, next_dl) in zip(rhs[1:], projected[1:]):
            dq = tuple(a.union(b) for a, b in zip(dq, next_dq))
            dt, dl = dt.union(next_dt), dl.union(next_dl)
        assert all(abs(d) < gauge_speed for d in dq), (k, dq)
        t_slope = -1 + dt + dot(yukawa_t, x_tube)
        assert t_slope < arb("-0.99"), (k, t_slope)

        if root_index_low <= k < root_index_high:
            partial_l = gauge_l + zero_to_one*h*dl
            partial_integrals = tuple(i + zero_to_one*h*x for i, x in zip(integrals, x_tube))
            if root_gauge_l is None:
                root_gauge_l, root_integrals = partial_l, partial_integrals
            else:
                root_gauge_l = root_gauge_l.union(partial_l)
                root_integrals = tuple(a.union(b) for a, b in zip(root_integrals, partial_integrals))

        q = tuple(item + h*d for item, d in zip(q, dq))
        squares = tuple(x + h*d for x, d in zip(squares, dx))
        gauge_t, gauge_l = gauge_t + h*dt, gauge_l + h*dl
        integrals = tuple(i + h*x for i, x in zip(integrals, x_tube))
        if k+1 == root_index_low:
            t_left = t_initial[0] - right + gauge_t + dot(yukawa_t, integrals)
        if k+1 == root_index_high:
            t_right = t_initial[1] - right + gauge_t + dot(yukawa_t, integrals)

    assert to_arb(ROOT_LEFT) > threshold_high
    assert t_left > arb("0.03757") and t_right < arb("-0.03533"), (t_left, t_right)
    ell_initial = l_initial[0].union(l_initial[1])
    threshold = threshold_low.union(threshold_high)
    direct = tuple(coeff * integral for coeff, integral in zip(yukawa_w, root_integrals))
    j_scale = 88/(15*pi)
    projected_yukawa = tuple(j_scale * coeff * integral
                             for coeff, integral in zip(yukawa_l, root_integrals))
    j = j_scale*(ell_initial + root_gauge_l - threshold) + sum(projected_yukawa)
    print(f"{flavor_count} Yukawas: projected root in (24.5, 24.625)")
    print("T(24.5) > 0.03757, T(24.625) < -0.03533, dT/dt < -0.99")
    bounds("L of the integrated pure-gauge term", root_gauge_l, "2.8515", "2.9283")
    integral_bounds = (("8.802", "10.842"), ("0.001739", "0.002673"), ("0.002372", "0.002665"))
    direct_bounds = (("0.03903", "0.04809"), ("-5.387e-7", "-3.506e-7"), ("4.783e-7", "5.372e-7"))
    for name, integral, contribution, integral_range, direct_range in zip(
        ("t", "b", "tau"), root_integrals, direct, integral_bounds, direct_bounds,
    ):
        bounds(f"integral y_{name}^2", integral, *integral_range)
        bounds(f"direct J_{name}", contribution, *direct_range)
    if flavor_count == 3:
        bounds("bottom J term with scale eliminated", projected_yukawa[1], "-4.849e-6", "-3.155e-6")
        bounds("tau J term with scale eliminated", projected_yukawa[2], "4.304e-6", "4.835e-6")
    bounds("J at the projected root", j, "4.1068", "7.3126")
    bounds("max(a_i)-min(a_i) at the projected root", 5*j/44,
           "0.4666", "0.8310")


def main():
    if not __debug__:
        raise RuntimeError("run Python without -O")
    ctx.prec, ctx.threads = 192, 1
    verify_hashes(INPUT_HASHES)
    inputs = run_path(str(HERE / (INPUT_BOX + ".py")))
    verify_hashes(inputs["HASHES"])
    base = run_path(str(HERE / (inputs["EXTENSION"] + ".py")))
    verify_hashes(base["SOURCE_HASHES"])
    base["check_flux_and_phases"]()
    boundary = run_path(str(HERE / (inputs["BOUNDARY"] + ".py")))
    assert boundary["G"] == inputs["GC"] and boundary["WIDTHS"] == inputs["WIDTH"]
    to_arb, dot = inputs["as_arb"], inputs["dot"]
    t_coeff, l_coeff, w = (inputs[name] for name in ("T_COEFF", "M_COEFF", "W_PROJ"))
    assert dot(t_coeff, (1, 1, 1)) == dot(w, (1, 1, 1)) == 0
    assert dot(t_coeff, inputs["SM_B"]) == 2 and dot(t_coeff, inputs["L_B"]) == 0
    assert l_coeff == tuple(t + F(15, 88)*wi for t, wi in zip(t_coeff, w))
    assert t_coeff == tuple(F(v, 22) for v in (5, -3, -2))
    assert w == (F(23, 6), F(-111, 10), F(109, 15))
    assert tuple(dot(t_coeff, col) for col in GAUGE_YUKAWA) == (0, F(-3, 11), F(3, 11))
    assert tuple(dot(l_coeff, col) for col in GAUGE_YUKAWA) == (F(3, 4), F(-27, 88), F(27, 88))
    assert tuple(dot(w, col) for col in GAUGE_YUKAWA) == (F(22, 5), F(-1, 5), F(1, 5))
    phase_lo, phase_hi = base["DX_LOW"], base["DX_HIGH"]
    assert (phase_lo, phase_hi) == (F(499, 10**15), F(501, 10**15))
    assert F(5, 3)*2*phase_lo > 49*(phase_hi-phase_lo)
    c_low, c_high = (to_arb(F(10, 3) * d**2).sqrt() for d in (phase_lo, phase_hi))
    kk_low, kk_high = base["KK_LOW"], base["KK_HIGH"]
    mu0 = inputs["MU0"]
    mass_low, mass_high = kk_low*c_low, kk_high*c_high
    threshold_low, threshold_high = ((mass/mu0).log() for mass in (mass_low, mass_high))
    assert kk_low == 10**16 and kk_high == 3*10**16 and mu0 == 1000
    assert arb(10**15) == kk_low/10 and arb(END) > arb(10**12).log()
    assert arb(0) < threshold_low < threshold_high < to_arb(ROOT_LEFT)
    assert to_arb(ROOT_RIGHT) < arb(10**12).log()
    bounds("each light mass in GeV", mass_low.union(mass_high), "9110.45", "27440.91")
    bounds("each threshold log", threshold_low.union(threshold_high), "2.2094", "3.3121")
    root_energy = tuple(mu0*to_arb(t).exp() for t in (ROOT_LEFT, ROOT_RIGHT))
    bounds("energy at the projected root in GeV", root_energy[0].union(root_energy[1]),
           "4.3673e13", "4.9489e13")
    for flavor_count in (1, 3):
        integrate(inputs, threshold_low, threshold_high, flavor_count)


if __name__ == "__main__":
    main()
