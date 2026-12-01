#!/usr/bin/env python3
"""Replay the rank-five input-box bounds and the light-EFT gauge-only comparison."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import ceil, exp, log, pi
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

ctx.prec, ctx.threads = 192, 1
PI = arb.pi()
HERE = Path(__file__).resolve().parent
EXTENSION = "ch39-three-chiral-vectorlike-resonance-extension"
BOUNDARY = "ch39-relative-dirac-boundary-scheme"
GLOBAL = "ch39-global-finite-energy-dirac-threshold-window"
HASHES = {
    EXTENSION + ".md": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    EXTENSION + ".py": "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    BOUNDARY + ".md": "ec59ddfbf239ba9b8dd63636bb5b1828e6db63cea73ebaf3042648da9229818f",
    BOUNDARY + ".py": "c75ea1a9a4c38ff72b75e57f8bae4f8a8f0fb5c847c898ec5128f2ea4a8bd708",
    GLOBAL + ".py": "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    "ch39-native-dirac-tower-gauge-threshold-projection.md":
        "8c5c37b443e3bbff032869bbe9075072111882a9398945a66a76c13db7b4d5aa",
}
MU0 = 1000
GC = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
WIDTH = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
SM_B = (F(41, 10), F(-19, 6), F(-7))
L_B = (F(2, 5), F(2, 3), F(0))
W_PROJ = (F(23, 6), F(-111, 10), F(109, 15))
T_COEFF = tuple(F(v, 22) for v in (5, -3, -2))
W_COEFF = tuple(-F(15, 44) * v for v in W_PROJ)
M_COEFF = tuple(t - w/2 for t, w in zip(T_COEFF, W_COEFF))
A_COEFF = tuple(F(v, 44) for v in (35, -21, 30))
COEFFICIENTS = (T_COEFF, W_COEFF, M_COEFF, A_COEFF)
FACTORS = (PI, PI, PI, arb(1))
SM_B2 = tuple(tuple(map(F, row)) for row in (
    ("199/50", "27/10", "44/5"), ("9/10", "35/6", "12"), ("11/10", "9/2", "-26")
))
DIRAC_T = (F(3, 10), F(1, 2), F(0))
DIRAC_C = (F(3, 20), F(3, 4), F(0))
ADJOINT_C = (0, 2, 3)
L_B2 = tuple(tuple(4*ti*cj + (F(20, 3)*ADJOINT_C[i]*ti if i == j else 0)
                   for j, cj in enumerate(DIRAC_C)) for i, ti in enumerate(DIRAC_T))
SIGNS = tuple(product((-1, 1), repeat=3))


def as_arb(value):
    rational = F(value)
    return arb(rational.numerator) / rational.denominator


def dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def between(value, low, high):
    assert arb(low) < value < arb(high), (value, low, high)


def box_couplings(signs):
    return tuple(g + s*h for g, s, h in zip(GC, signs, WIDTH))


def inverse_couplings(g):
    return tuple(4*PI*as_arb(1/v**2) for v in g)


def affine(coefficients, factor, couplings):
    return 4*PI*factor*as_arb(dot(coefficients, tuple(1/g**2 for g in couplings)))


def extrema(coefficients, factor):
    lower_signs = tuple(1 if c > 0 else -1 for c in coefficients)
    upper_signs = tuple(-s for s in lower_signs)
    return tuple(affine(coefficients, factor, box_couplings(s))
                 for s in (lower_signs, upper_signs))


def two_pt_exposures(t, mass):
    low_argument = (mass/MU0)**2
    high_argument = low_argument*(-2*t).exp()
    return high_argument.expint(1) - low_argument.expint(1)


def one_loop(base):
    assert dot(W_PROJ, SM_B) == dot(W_PROJ, (1, 1, 1)) == 0
    assert dot(W_PROJ, L_B) == -F(88, 15)
    assert dot(T_COEFF, SM_B) == 2 and dot(T_COEFF, L_B) == 0
    assert W_COEFF == (F(-115, 88), F(333, 88), F(-218, 88))
    assert M_COEFF == (F(155, 176), F(-357, 176), F(202, 176))
    assert A_COEFF == tuple(7*t/2 + (i == 2) for i, t in enumerate(T_COEFF))
    assert L_B == tuple(F(4, 3)*v for v in DIRAC_T)

    bands = tuple(extrema(coeff, factor) for coeff, factor in zip(COEFFICIENTS, FACTORS))
    (t_lo, t_hi), (w_lo, w_hi), (ell_lo, ell_hi), (a_lo, a_hi) = bands
    for label, interval in zip(("t*", "W*", "log m*/mu0", "A*"), bands):
        print(label, "exact corner values:", *(v.str(17, radius=False) for v in interval))
    between(t_lo, "24.61141494", "24.61141495")
    between(t_hi, "24.65972328", "24.65972330")
    between(w_lo, "42.90416864", "42.90416866")
    between(w_hi, "44.01784936", "44.01784938")
    between(ell_lo, "2.63882556", "2.63882558")
    between(ell_hi, "3.17130364", "3.17130367")
    between(a_lo, "38.61632200", "38.61632201")
    between(a_hi, "38.71640514", "38.71640515")

    kk_lo, kk_hi = base["KK_LOW"], base["KK_HIGH"]
    short_lo, short_hi = map(as_arb, (base["SHORT_MASS_LOW"], base["SHORT_MASS_HIGH"]))
    phase_lo, phase_hi = base["DX_LOW"], base["DX_HIGH"]
    assert F(5, 3)*2*phase_lo > 49*(phase_hi-phase_lo)
    c_lo = as_arb(F(10, 3)).sqrt()*as_arb(phase_lo)
    c_hi = as_arb(F(10, 3)).sqrt()*as_arb(phase_hi)
    assert short_lo < c_lo < c_hi < short_hi
    relative_offset = (phase_hi-phase_lo)/(phase_hi+phase_lo)
    assert relative_offset == F(1, 500)
    ratio_sq = (F(5, 6) + F(49, 2)*relative_offset**2)/(
        F(5, 6) + F(25, 2)*relative_offset**2
    )
    ratio = as_arb(ratio_sq).sqrt()
    quarter_log = as_arb(ratio_sq).log()/4
    between(ratio, "1.00002879", "1.00002881")
    assert (phase_hi-phase_lo)**2 == F(4, 10**30)
    raw_low, raw_high = kk_lo*short_lo, kk_hi*short_hi
    assert raw_low > MU0 and raw_high < 30000

    gamma = arb.const_euler()
    eta = arb("0.01")
    t_pad_lo, t_pad_hi = t_lo-eta, t_hi+eta
    assert (kk_lo/(MU0*t_pad_hi.exp()))**2 > 37000
    assert 1+(32*PI).sqrt() < 12
    assert arb(3).sqrt()/PI > as_arb(F(1, 2))
    assert 1+2/(as_arb(F(1, 2)).exp()-1) < 5
    assert 12/(1-as_arb(F(-1, 2)).exp())**2 < 80
    assert 4*144*5 + 80 < 3000

    heavy = 2/(3*PI)*(arb(300000)/37000)*arb("-369.99").exp()
    derivative = 2*3000/(3*PI)*arb("-369.99").exp()
    assert heavy < arb("1e-160") and derivative < arb("1e-157")
    norms = tuple(factor*as_arb(sum(map(abs, coeff)))
                  for coeff, factor in zip(COEFFICIENTS, FACTORS))
    t_norm, w_norm, ell_norm, a_norm = norms
    for norm, cap in zip(norms, ("1.5e-160", "2.4e-159", "1.3e-159", "2e-160")):
        assert norm*heavy < arb(cap)
    assert 1 - t_norm*derivative > arb("0.99")
    assert t_norm*derivative/(1-t_norm*derivative) < arb("1e-156")
    assert 2*arb("1e-156") + w_norm*derivative*(1+arb("1e-156")) < arb("0.01")

    pt_u_max = (raw_high/(MU0*t_pad_lo.exp()))**2
    pt_u_min = (raw_low/(MU0*t_pad_hi.exp()))**2
    pt_v_min = (raw_low/MU0)**2
    e1_max = (-pt_v_min).exp()/pt_v_min
    assert pt_u_max < arb("4e-19")
    assert pt_u_min-pt_u_min**2/4-e1_max > arb("2e-20")
    assert 2*((-pt_u_max).exp()-(-pt_v_min).exp()) > arb("1.99")
    assert all(abs(as_arb(c)) > pt_u_max*abs(as_arb(t)) for c, t in zip(M_COEFF, T_COEFF))
    assert t_hi < w_lo < w_hi < 2*t_pad_lo-gamma-arb(1).expint(1)

    # Exact affine extrema go into the mass-face conditions before taking bounds.
    lower_face_mass = (kk_lo*c_hi/MU0).log()
    upper_face_mass = (kk_hi*c_lo/MU0).log()
    light_error = arb("2e-19")
    assert 2*(ell_lo - eta - lower_face_mass) - gamma - e1_max - w_norm*heavy > arb("0.23")
    assert 2*(ell_hi + eta - upper_face_mass) + w_norm*heavy < arb("-0.23")
    assert pt_u_max < gamma and t_norm*heavy < eta

    # Deliberate additive changes in the input A, independent of the spectral error.
    radius = arb("0.008")
    assert (kk_lo/(MU0*(t_hi+eta+t_norm*radius).exp()))**2 > 36000
    perturbed_heavy = 2/(3*PI)*(arb(300000)/36000)*arb("-359.99").exp()
    assert perturbed_heavy < arb("1e-155") and t_norm*perturbed_heavy < eta
    assert (raw_high/(MU0*(t_lo-eta-t_norm*radius).exp()))**2 < arb("4e-19")
    assert 2*(ell_lo-ell_norm*radius-eta-lower_face_mass)-gamma-e1_max-(
        w_norm*perturbed_heavy) > arb("0.02")
    assert 2*(ell_hi+ell_norm*radius+eta-upper_face_mass)+w_norm*perturbed_heavy < arb("-0.02")
    sharp_radius = min(ell_lo-lower_face_mass, upper_face_mass-ell_hi)/ell_norm
    between(sharp_radius, "0.01072831", "0.01072832")
    assert (kk_lo/(MU0*(t_hi+eta+t_norm*sharp_radius).exp()))**2 > 36000
    print("sharp exact additional A box radius:", sharp_radius.str(12, radius=False))

    # Implicit PT equal roots at the two correlated corners, without substituting
    # independent t and W extrema. These are roots of the light-only equation.
    equal_brackets = []
    for signs, mass_lo, mass_hi in (
        ((1, -1, 1), "10487.85307618", "10487.85307620"),
        ((-1, 1, -1), "17862.36205685", "17862.36205688"),
    ):
        g = box_couplings(signs)
        t = affine(T_COEFF, PI, g)
        w = affine(W_COEFF, PI, g)
        assert two_pt_exposures(t, arb(mass_lo)) > w > two_pt_exposures(t, arb(mass_hi))
        equal_brackets.append((mass_lo, mass_hi))

    assert arb("4.88204e13") < MU0*(t_lo-t_norm*heavy).exp()
    assert MU0*(t_hi+t_norm*heavy).exp() < arb("5.12368e13")
    assert arb("38.61632") < a_lo-a_norm*heavy < a_hi+a_norm*heavy < arb("38.71641")
    assert arb("13996.75") < MU0*ell_lo.exp() < MU0*ell_hi.exp() < arb("23838.55")
    assert arb("10487.85") < MU0*(ell_lo-gamma/2).exp()
    assert MU0*(ell_hi-gamma/2+light_error+ell_norm*heavy).exp() < arb("17862.37")
    assert ell_norm*heavy < arb("1e-20")
    assert light_error+ell_norm*heavy < arb("2.01e-19")

    for shift, lower, upper in (
        (arb(0), "13996.55", "23838.90"),
        (-gamma/2, "10487.70", "17862.63"),
    ):
        assert arb(lower) < MU0*(ell_lo+shift-quarter_log).exp()
        assert MU0*(ell_hi+shift+quarter_log+light_error+ell_norm*heavy).exp() < arb(upper)
    for shift, lower, upper in ((arb(0), "1.5302e16", "2.6167e16"),
                                (-gamma/2, "1.1465e16", "1.9607e16")):
        assert arb(lower) < MU0*(ell_lo+shift).exp()/c_hi
        assert MU0*(ell_hi+shift+light_error+ell_norm*heavy).exp()/c_lo < arb(upper)
    assert inverse_couplings(box_couplings((1, 1, 1)))[1] - (
        as_arb(2*L_B[1])*t_pad_hi/(2*PI)+heavy
    ) > 0
    assert (3*PI*5*arb("10487.70")**2/MU0**2)**(-1) < arb("0.0002")
    print("one loop: common KK roots, sharp/PT mass bounds, split ratio and heavy tail verified")
    print("PT auxiliary equal-root corner brackets:", *equal_brackets)
    print("heavy correction bound:", heavy.str(12, radius=False))
    return bands


def two_loop_coefficients():
    for count in (0, 1, 2):
        b = tuple(b+count*db for b, db in zip(SM_B, L_B))
        matrix = tuple(tuple(b+count*db for b, db in zip(row, addition))
                       for row, addition in zip(SM_B2, L_B2))
        yield b, matrix


def interval_two_loop(base, bands):
    # A slab crossing either light threshold permits all three active counts.
    # A single tube encloses the path and the integrands throughout that slab.
    kk_lo, kk_hi = base["KK_LOW"], base["KK_HIGH"]
    phase_square_lo = F(10, 3)*base["DX_LOW"]**2
    phase_square_hi = F(10, 3)*base["DX_HIGH"]**2
    s_lo = (kk_lo*as_arb(phase_square_lo).sqrt()/MU0).log()
    s_hi = (kk_hi*as_arb(phase_square_hi).sqrt()/MU0).log()
    g_min, g_max = (box_couplings((s,)*3) for s in (-1, 1))
    state = tuple(lo.union(hi) for lo, hi in zip(inverse_couplings(g_max),
                                                inverse_couplings(g_min)))
    step = as_arb(F(1, 16))
    total_t = total_m = arb(0)
    range_m = None
    tc_at_24 = tc_at_25 = None
    coeffs = tuple(two_loop_coefficients())
    b_drift = tuple(tuple(-as_arb(v)/(2*PI) for v in b) for b, _ in coeffs)
    matrices = tuple(tuple(tuple(-as_arb(v)/(8*PI**2) for v in row) for row in matrix)
                     for _, matrix in coeffs)
    projections = tuple(tuple(
        tuple(-PI*as_arb(dot(vector, column))/(8*PI**2) for column in zip(*matrix))
        for vector in (T_COEFF, M_COEFF)
    ) for _, matrix in coeffs)
    assert L_B2 == ((F(9, 50), F(9, 10), 0), (F(3, 10), F(49, 6), 0), (0, 0, 0))
    assert arb(28) > arb(10**12).log()
    for k in range(28*16):
        left, right = k*step, (k+1)*step
        active = (0,) if right < s_lo else (2,) if left > s_hi else (0, 1, 2)
        tube = tuple(a+arb(0, 2*step) for a in state)
        assert all(a > 0 for a in tube)
        inverse = tuple(1/a for a in tube)
        full_drift = tuple(
            tuple(b+dot(row, inverse) for b, row in zip(b_drift[n], matrices[n]))
            for n in active
        )
        projected = tuple(tuple(dot(row, inverse) for row in projections[n]) for n in active)
        drift = full_drift[0]
        dt, dm = projected[0]
        for drift_next, (dt_next, dm_next) in zip(full_drift[1:], projected[1:]):
            drift = tuple(a.union(b) for a, b in zip(drift, drift_next))
            dt, dm = dt.union(dt_next), dm.union(dm_next)
        assert all(abs(item) < 2 for item in drift)
        assert dt < 1  # d[t_*(A(t))]/dt = -1 + dt
        state = tuple(a+step*d for a, d in zip(state, drift))
        m_at_right = total_m + step*dm
        if 24*16 <= k < 25*16:
            partial = total_m + arb(0).union(step)*dm
            range_m = partial if range_m is None else range_m.union(partial)
        total_t, total_m = total_t+step*dt, m_at_right
        if k+1 == 24*16:
            tc_at_24 = total_t
        if k+1 == 25*16:
            tc_at_25 = total_t

    (t_lo, t_hi), _, (ell_lo, _), _ = bands
    assert t_lo-24+tc_at_24 > 0
    assert t_hi-25+tc_at_25 < 0
    gap = 2*(ell_lo+range_m-s_hi)
    assert gap > 3
    j_gap = 44/(15*PI)*gap
    assert j_gap > arb("3.97")
    print("two loops, interval: t in (24, 25) at the only projected zero")
    print("two loops, interval: L shift endpoints over [24, 25] (approx.):",
          range_m.lower().str(10, radius=False), range_m.upper().str(10, radius=False))
    print("two loops, interval: J at projected zero > 3.97")


def rk4(state, duration, coefficients, max_step):
    b, matrix = coefficients

    def drift(values):
        inverse = tuple(1/v for v in values)
        return tuple(bi+dot(row, inverse) for bi, row in zip(b, matrix))

    steps = max(1, ceil(duration/max_step))
    h = duration/steps
    for _ in range(steps):
        k1 = drift(state)
        k2 = drift(tuple(a+h*k/2 for a, k in zip(state, k1)))
        k3 = drift(tuple(a+h*k/2 for a, k in zip(state, k2)))
        k4 = drift(tuple(a+h*k for a, k in zip(state, k3)))
        state = tuple(a+h*(v1+2*v2+2*v3+v4)/6
                      for a, v1, v2, v3, v4 in zip(state, k1, k2, k3, k4))
    return state


def numerical_two_loop():
    # Equal masses for this extrapolation. The rigorous enclosure above
    # already covers unequal masses throughout the original KK window.
    coefficients = tuple(
        (tuple(-float(v)/(2*pi) for v in b),
         tuple(tuple(-float(v)/(8*pi*pi) for v in row) for row in matrix))
        for b, matrix in two_loop_coefficients()
    )
    tc = tuple(map(float, T_COEFF))
    weights = tuple(map(float, W_PROJ))

    def projected_zero(s, initial, step):
        low_state = rk4(initial, s, coefficients[0], step)
        t = 24.5
        for _ in range(5):
            a = rk4(low_state, t-s, coefficients[2], step)
            t += pi*dot(tc, a)
        a = rk4(low_state, t-s, coefficients[2], step)
        assert abs(pi*dot(tc, a)) < 1e-10
        return t, a[2], dot(weights, a)

    def mass_root(initial, step):
        lo, hi = log(200), log(600)
        assert projected_zero(lo, initial, step)[2] > 0
        assert projected_zero(hi, initial, step)[2] < 0
        for _ in range(26):
            mid = (lo+hi)/2
            t, a3, j = projected_zero(mid, initial, step)
            if j > 0:
                lo = mid
            else:
                hi = mid
        return MU0*exp(mid), MU0*exp(t), a3

    values = []
    for signs in ((0, 0, 0), *SIGNS):
        initial = tuple(4*pi/float(g)**2 for g in box_couplings(signs))
        coarse = mass_root(initial, 0.5)
        fine = mass_root(initial, 0.25)
        assert abs(coarse[0]/fine[0]-1) < 1e-6
        assert abs(coarse[1]/fine[1]-1) < 1e-6
        assert abs(coarse[2]-fine[2]) < 1e-6
        values.append(fine)
    print("two loops, RK4 prognosis center (mass, energy, A):", values[0])
    print("two loops, RK4 prognosis ranges at 8 corners:",
          tuple((min(column), max(column)) for column in zip(*values[1:])))


def main():
    for name, expected in HASHES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    base = run_path(str(HERE/(EXTENSION+".py")))
    for name, expected in base["SOURCE_HASHES"].items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == expected, name
    base["check_flux_and_phases"]()
    boundary = run_path(str(HERE/(BOUNDARY+".py")))
    assert boundary["G"] == GC and boundary["WIDTHS"] == WIDTH
    global_replay = run_path(str(HERE/(GLOBAL+".py")))
    _, lower_j, upper_j = global_replay["check_spectrum_and_boundary"]()
    wt_lo, wt_hi = extrema(W_COEFF, PI)
    assert wt_lo.overlaps(lower_j*15*PI/44) and wt_hi.overlaps(upper_j*15*PI/44)
    bands = one_loop(base)
    interval_two_loop(base, bands)
    numerical_two_loop()


if __name__ == "__main__":
    main()
