#!/usr/bin/env python3
"""Recompute the rank-five light bulk Higgs bounds in Arb and exact fractions."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path


SOURCES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-rank-five-input-box-two-doublets.md":
        "fc0866350117fde45e936c1f9ed54957b8c25c12d39e70507b1a61530b32bb4e",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    "ch39-two-actual-native-dirac-determinant-thresholds.md":
        "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
}
MU0, MU_MAX, KK_MIN = 1000, 10**15, 10**16
ENERGY_RATIO = F(MU_MAX, MU0)
N_TERMS = 48


def dot(left, right):
    return sum(a*b for a, b in zip(left, right, strict=True))


def verify_inputs():
    here = Path(__file__).resolve().parent
    for name, digest in SOURCES.items():
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name

    b1, b2, b3 = b = (F(41, 10), F(-19, 6), F(-7))
    w = (b2-b3, b3-b1, b1-b2)
    assert w == (F(23, 6), F(-111, 10), F(109, 15))
    assert sum(w) == dot(w, b) == 0
    assert sum(c for c in w if c > 0) == F(111, 10)

    # Representation order Q, U, D, L, E; q is 6Y, eps is the flavor sign.
    fields = ((3, 2, 1, 1), (3, 1, -4, -1), (3, 1, 2, -1),
              (1, 2, -3, 1), (1, 1, 6, -1))
    traces = [(F(3, 5)*F(q, 6)**2*nc*nw, F(nc, 2) if nw == 2 else 0,
               F(nw, 2) if nc == 3 else 0) for nc, nw, q, eps in fields]
    assert tuple(map(sum, zip(*traces))) == (2, 2, 2)
    c_q, c_u, c_d, c_l, c_e = tuple(dot(w, trace) for trace in traces)
    assert (c_q, c_u, c_d, c_l, c_e) == (-9, F(67, 10), F(22, 5), F(-22, 5), F(23, 10))
    assert c_q+c_u+c_d == -(c_l+c_e) == F(21, 10)
    assert c_u+c_d+c_e == -c_q-c_l == F(67, 5)
    higgs_trace = (F(3, 10), F(1, 2), 0)
    assert -dot(w, higgs_trace)/6 == F(11, 15)
    r_q, r_u, r_d, r_l, r_e = (q*eps for _, _, q, eps in fields)
    assert (r_u-r_q, r_d-r_q, r_e-r_l) == (3, -3, -3)
    for spin in product((F(0), F(1, 2)), repeat=2):
        assert all((eps*s-s).denominator == 1 for _, _, _, eps in fields for s in spin)

    # The split fluxes use ordered entries 12,13,14,23,24,34.
    u, v = (1, 0, 0, 0, 0, 0), (0, 1, -1, 1, -1, 3)
    full = tuple(-a-b for a, b in zip(u, v))
    fluxes = (u, v, full, u, tuple(-a for a in u))
    assert tuple(map(sum, zip(*fluxes))) == (0,) * 6
    assert tuple(a*f-b*e+c*d for a, b, c, d, e, f in fluxes) == (0, 0, 3, 0, 0)
    a, b, c, d, e, f = v
    v_matrix = ((0, a, b, c), (-a, 0, d, e), (-b, -d, 0, f), (-c, -e, -f, 0))
    for kernel_vector in ((1, -1, 0, 0), (3, 0, 1, 1)):
        assert tuple(dot(row, kernel_vector) for row in v_matrix) == (0,) * 4
        assert dot((0, 0, 1, -1), kernel_vector) == 0

    # Short inverse Gram eigenvalues and the fixed twist's sum-coordinate gap.
    g_diag, g_off = F(4, 3), F(1, 3)
    assert (g_diag+g_off, g_diag-g_off) == (F(5, 3), 1)
    assert 2*(g_diag-g_off) == 2
    ratio = F(MU_MAX, KK_MIN)
    assert 2*ratio < 1  # At most one integer momentum can enter the window.
    twist_sum = F(1, 6)+F(1, 3)
    assert twist_sum == F(1, 2)
    assert (2*ratio)**2 * F(6, 5) < twist_sum**2

    center = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
    widths = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
    corner = tuple(g-h if weight > 0 else g+h for g, h, weight in zip(center, widths, w))
    assert corner == tuple(map(F, ("0.467426", "0.63814", "1.0553")))
    return -4*sum(weight/g**2 for weight, g in zip(w, corner))


def rational_log(value):
    """Enclose log(value) by range reduction and the positive atanh series."""
    assert value >= 1
    exponent = value.numerator.bit_length()-value.denominator.bit_length()
    if value < 2**exponent:
        exponent -= 1
    reduced = value / 2**exponent
    assert 1 <= reduced < 2

    def atanh_bounds(z):
        partial = 2*sum(z**(2*k+1)/F(2*k+1) for k in range(N_TERMS))
        tail = 2*z**(2*N_TERMS+1)/((2*N_TERMS+1)*(1-z*z))
        return partial, partial+tail

    log2 = atanh_bounds(F(1, 3))
    log_reduced = atanh_bounds((reduced-1)/(reduced+1))
    return tuple(exponent*a+b for a, b in zip(log2, log_reduced))


def rational_pi():
    """Machin's identity with alternating arctangent remainder intervals."""
    def arctan_bounds(z):
        partial = sum((-1)**k * z**(2*k+1)/F(2*k+1) for k in range(N_TERMS))
        assert N_TERMS % 2 == 0
        return partial, partial+z**(2*N_TERMS+1)/F(2*N_TERMS+1)

    a_lo, a_hi = arctan_bounds(F(1, 5))
    b_lo, b_hi = arctan_bounds(F(1, 239))
    return 16*a_lo-4*b_hi, 16*a_hi-4*b_lo


def verify_numerics(log, pi_bounds, boundary_over_pi):
    pi_lo, pi_hi = pi_bounds
    assert pi_hi**2 < 12  # sqrt(3)/pi > 1/2 for every positive fermion magnetic step.
    assert MU_MAX**2 < KK_MIN**2/2
    assert boundary_over_pi > 0
    j_lo, j_hi = boundary_over_pi*pi_lo, boundary_over_pi*pi_hi
    assert F("40.060008382619") < j_lo <= j_hi < F("40.060008382620")
    t_bounds = log(ENERGY_RATIO)

    def envelopes(mass):
        ell = F(mass)/MU0
        assert 1+ell < ENERGY_RATIO
        return tuple(
            (F(21, 10)*t + F(67, 5)*eta,
             max(F(67, 5)*eta, F(21, 10)*t + F(23, 10)*eta + 9*end))
            for t, eta, end in zip(t_bounds, log(1+ell),
                                   log(ENERGY_RATIO/(ENERGY_RATIO-ell)))
        )

    def gain(raw, count, pi):
        return F(2*count, 3)*raw/pi

    coarse, refined = envelopes(130)[1]
    assert gain(coarse, 3, pi_lo) < F("37.98255675") < F("38.2")
    assert (j_lo-gain(coarse, 3, pi_lo))/F("11.1") > F("0.1871578")
    for count, ceiling, spread in ((3, "37.11890836", "0.26496396"),
                                   (2, "24.74593891", "1.37964589")):
        assert gain(refined, count, pi_lo) < F(ceiling)
        assert (j_lo-gain(refined, count, pi_lo))/F("11.1") > F(spread)
    assert 130**2 < 2*(F("9.193e-15")*KK_MIN)**2

    # Each envelope is increasing. Verify both sides of its unique zero-margin mass.
    roots = ((3, 0, "441.586157", "441.586158"),
             (3, 1, "7422.076226", "7422.076227"),
             (2, 1, "1144925.615443", "1144925.615444"))
    for count, index, lo, hi in roots:
        assert gain(envelopes(lo)[1][index], count, pi_lo) < j_lo
        assert gain(envelopes(hi)[0][index], count, pi_hi) > j_hi
    critical_eta = log(1+F(roots[-1][3])/MU0)[1]
    top_end = log(ENERGY_RATIO/(ENERGY_RATIO-F(roots[-1][3])/MU0))[1]
    assert gain(F("2.1")*t_bounds[1] + F("2.3")*critical_eta + 9*top_end, 2, pi_lo) < j_lo
    three_line_eta = log(1+F(roots[1][3])/MU0)[1]
    assert gain(F("13.4")*three_line_eta, 3, pi_lo) < j_lo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rational-only", action="store_true", help="run without python-flint")
    args = parser.parse_args()
    boundary_over_pi = verify_inputs()
    if not args.rational_only:
        from flint import arb, ctx

        ctx.threads, ctx.prec = 1, 192

        def arb_bounds(value):
            endpoints = (value.lower().fmpq(), value.upper().fmpq())
            return tuple(F(int(x.p), int(x.q)) for x in endpoints)

        def arb_log(value):
            value = F(value)
            return arb_bounds((arb(value.numerator)/value.denominator).log())

        verify_numerics(arb_log, arb_bounds(arb.pi()), boundary_over_pi)
        print("Arb (192 bit, one thread): PASS")
    verify_numerics(rational_log, rational_pi(), boundary_over_pi)
    print("Exact rational enclosures: PASS")
    print("Minimum required J gain in (40.060008382619, 40.060008382620)")
    print("At 130 GeV, coarse gain < 37.98255675, spread > 0.1871578")
    print("At 130 GeV, any three short lines: gain < 37.11890836, spread > 0.26496396")
    print("At 130 GeV, source fixed twist: gain < 24.74593891, spread > 1.37964589")
    print("Zero-margin mass brackets (GeV): (441.586157, 441.586158), "
          "(7422.076226, 7422.076227), (1144925.615443, 1144925.615444)")


if __name__ == "__main__":
    main()
