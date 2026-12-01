#!/usr/bin/env python3
"""Exact grid and interval replay for the first-zero winding density bounds."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

import flint
from flint import acb, arb, ctx, fmpq

F = Fraction
HERE = Path(__file__).resolve().parent
ZERO_HELPER = "ch39-two-actual-native-dirac-determinant-thresholds.py"
SOURCE_HASHES = {
    "ch39-first-zero-winding-holdout-design.md":
        "4e9123eb78e92c6357fb1cca9ec3090521b3e665b1a01dda09deaa119cc4b564",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-spacelike-vacuum-polarization-dirac-thresholds.md":
        "88e8c0fd047a988b80b96a09f103f12bcac2a7fce8912b662d8d4072fe917dff",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
    "ch39-real-zero-clock-flat-twists-three-chiral-modes.md":
        "499b80d3b275da55e1aaf3f72841c330f3a749621ace9034221feef36b76ea3c",
    "ch39-hypercharge-from-native-short-flavor-line.md":
        "b2bfcb9d5ac4953c386a2717c0fe680da7f23cc74011e59bb585ad45223e7435",
    ZERO_HELPER:
        "a7dae40fa10537d3638f2ea82fa7b7f32dfb435d61d4c00eddf78fe7c239abb2",
}
WINDING = (905759, -726773)
MU0, MU_LO, MU_HI = 1000, 49 * 10**12, 51 * 10**12
TOL = F(1, 100)
GAUGES = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
SM = (F(41, 10), F(-19, 6), F(-7))


def ball(value):
    value = F(value)
    return arb(fmpq(value.numerator, value.denominator))


def differences(triple):
    a, b, c = triple
    return a-b, b-c


def source_inputs(helpers):
    beta, original, added = {}, {}, {}
    for name, public_name in zip("QUDLE", ("Q", "u^c", "d^c", "L", "e^c")):
        color, weak, q, eps = helpers["FIELDS"][public_name]
        beta[name] = (F(color*weak*q*q, 45),
                      F(2*color, 3) if weak == 2 else F(0),
                      F(2*weak, 3) if color == 3 else F(0))
        original[name] = 1+2*eps*q
        added[name] = 3+eps*q
    assert tuple(original.values()) == (3, 9, -3, -5, -11)
    assert tuple(added.values()) == (4, 7, 1, 0, -3)
    assert tuple(map(sum, zip(*beta.values()))) == (F(8, 3),)*3
    return beta, original, added


def first_zero(helpers, pi):
    assert [arb(t).zeta_nzeros().unique_fmpz() for t in (14, 15)] == [0, 1]
    proposed = acb.zeta_zero(1).imag
    assert proposed.is_finite()
    scale = 2**128
    lo, hi = helpers["outward"](proposed, scale)
    lo, hi = lo-1, hi+1
    left, right = ball(F(lo, scale)), ball(F(hi, scale))
    signs = [helpers["hardy_sign"](endpoint, pi) for endpoint in (left, right)]
    assert 14 < left < right < 15 and signs[0]*signs[1] == -1
    x, y = helpers["raw_clocks"](left.union(right), pi)
    eta = helpers["phase_mod_one"](WINDING[0]*x + WINDING[1]*y, ball(F(1, 2)))
    assert arb(0) < abs(eta) < arb("1e-12")
    return (lo, hi), signs, x, y, eta


def centers(k, parity):
    return tuple(F(2*j+parity, 2*k) for j in range(k))


def distance(a, b):
    diff = abs(a-b)
    return min(diff, 1-diff)


def verify_strips(r, added):
    # Bounds on |kd-n-parity/2| and |p*d-n|, respectively.
    added_error, original_error = F(1, 500), F(1, 250)
    sqrt2 = arb(2).sqrt()
    assert r/sqrt2 < ball(added_error) and sqrt2*r < ball(original_error)
    assert r/ball(F(10, 3)).sqrt() < ball(F(1, 4))

    added_k = sorted(abs(k) for k in added.values() if k)
    factors = []
    for parity in (0, 1):
        radii = {}
        for k in added_k:
            for d in centers(k, parity):
                radii[d] = max(radii.get(d, F(0)), F(1, k))
        for a, b in combinations(radii, 2):
            assert distance(a, b) > added_error*(radii[a]+radii[b])
        factors.append(sum(radii.values()))

        for q_center in centers(4, parity):
            for k, other_parity, other_error in (
                (7, parity, added_error), (3, parity, added_error),
                (9, 0, original_error), (11, 0, original_error),
            ):
                for other in centers(k, other_parity):
                    if q_center == other:
                        assert q_center == 0 and parity == 0
                    else:
                        assert distance(q_center, other) > added_error/4 + other_error/k
    assert factors == [F(275, 84), F(74, 21)]
    return factors


def verify_slopes(beta):
    slopes = {name: differences(coefficients) for name, coefficients in beta.items()}
    assert {name: beta[1] for name, beta in slopes.items()} == dict(
        zip("QUDLE", (F(2, 3), F(-2, 3), F(-2, 3), F(2, 3), F(0))))
    b12, b23 = differences(SM)
    f_weights = {
        name: -beta23-F(5, 44)*(b23*beta12-b12*beta23)
        for name, (beta12, beta23) in slopes.items()
    }
    assert tuple(f_weights.values()) == (F(23, 33), F(-23, 66), 0, 0, F(-23, 66))
    f12, f23 = F(5, 44)*b23, 1-F(5, 44)*b12
    assert f12 > f23 > 0 and 2*f12/f_weights["Q"] == F(5, 4)
    assert b23/f_weights["Q"] == F(11, 2)

    qd = tuple(q+d for q, d in zip(slopes["Q"], slopes["D"]))
    grouped = (qd, slopes["U"], slopes["L"], slopes["E"],
               *((2*a, 2*b) for a, b in slopes.values()))
    boundary = differences(tuple(1/g**2 for g in GAUGES))
    minimum_determinant = None
    for mask in product((0, 1), repeat=len(grouped)):
        a, b = b12, b23
        for on, (step12, step23) in zip(mask, grouped):
            a, b = a+on*step12, b+on*step23
        determinant = abs(b*boundary[0] - a*boundary[1])
        assert determinant > 0, mask
        if minimum_determinant is None or determinant < minimum_determinant:
            minimum_determinant = determinant
    return len(grouped), minimum_determinant, slopes["L"]


def main():
    if not __debug__:
        raise RuntimeError("run without Python assertion optimization")
    ctx.threads, ctx.prec = 1, 192
    for name, digest in SOURCE_HASHES.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    helpers = run_path(str(HERE/ZERO_HELPER))
    pi = arb.pi()
    beta, original, added = source_inputs(helpers)
    slope_count, min_determinant, (l12, l23) = verify_slopes(beta)
    ticks, signs, x, y, eta = first_zero(helpers, pi)
    a0 = tuple(4*pi/ball(g)**2 for g in GAUGES)
    d12, d23 = differences(a0)
    b12, b23 = map(ball, differences(SM))
    j0 = b23*d12-b12*d23
    w_star = -15*pi*j0/44
    t_star = (2*pi*d23-2*w_star/3)/b23
    m_star = MU0*(t_star-w_star/2).exp()
    a_star = a0[2]+7*t_star/(2*pi)
    metric_eta = ball(F(10, 3)).sqrt()
    eta1 = abs(eta)
    kk = m_star/(metric_eta*eta1)
    t_lo, t_hi = (arb(mu//MU0).log() for mu in (MU_LO, MU_HI))
    u_hi, u_lo = t_hi-t_star, t_lo-t_star
    r = MU_HI/kk
    assert r < arb("0.0027") and r*r < ball(F(1, 32)) < arb(3).sqrt()/pi
    factors = verify_strips(r, added)
    determinant = -WINDING[0]-WINDING[1]
    assert determinant == -178986

    d = x-y
    centered = lambda angle: helpers["phase_mod_one"](angle, ball(F(1, 2)))
    phase_pairs = [(x + (p-1)//2*d, y - (p-1)//2*d) for p in original.values()]
    phase_pairs += [(eta+k*d, eta-k*d) for k in added.values() if k]
    for a, b in phase_pairs:
        a, b = centered(a), centered(b)
        assert 5*(a+b)**2/6 + (a-b)**2/2 > r*r
    a, b = centered(x), centered(y+ball(F(1, 2)))
    assert 2*(a-b/2)**2 + b*b/6 > r*r

    delta = ball(TOL)
    sm12, sm23 = differences(SM)
    slope12, slope23 = sm12+2*l12, sm23+2*l23
    slope_ratio = 2*(l12+l23)/(slope12+slope23)
    residual = -2*l12+slope12*slope_ratio
    v_limit = 2*pi*delta/ball(residual)
    u_limit = ball(slope_ratio)*v_limit
    assert u_lo < -u_limit < u_limit < u_hi
    assert MU0 < m_star*(-v_limit).exp() < m_star*v_limit.exp() < MU_LO
    assert w_star-ball(F(3, 2))*b23*u_hi-3*pi*delta > t_hi
    # At most one universal v family is active on the window.
    assert a_star-7*u_limit/(2*pi)-ball(F(8, 3))*t_hi/(2*pi)-delta > 0
    eta_low, eta_high = eta1*(-v_limit).exp(), eta1*v_limit.exp()
    band = 2*(eta_high-eta_low)

    q_cap = 5*pi*delta/4+ball(F(11, 2))*u_hi
    shell_cut = 25
    assert t_hi < shell_cut and q_cap > 0
    assert w_star-ball(F(3, 2))*b23*u_hi-3*pi*delta-shell_cut-q_cap > 0
    cap = eta1*(ball(F(31, 8))*u_hi+3*pi*delta/2+q_cap/2).exp()
    assert eta_high < cap and cap*(t_hi/2+ball(F(1, 2))).exp() < r/metric_eta
    sqrt2 = arb(2).sqrt()
    added_slice = 2*r/sqrt2*ball(factors[0])
    grid = arb(1)/abs(determinant)
    original_slice = 2*sqrt2*r*(2*r/metric_eta+grid)
    # Sum the two geometric series of the integer exposure shells to infinity.
    original_l_integral = 4*cap*sqrt2*r*ball(F(1, 2)).exp()*(
        (2*r/metric_eta)/(1-ball(F(-3, 2)).exp())
        + grid/(1-ball(F(-1, 2)).exp()))
    original_l_tail = 4*(r*arb(-shell_cut).exp())**2
    sub_boundary_exclusions = 32*(MU0/kk)**2
    favor_lower = band*(1-added_slice-4*original_slice)-sub_boundary_exclusions
    full_upper = (band+2*cap*(added_slice+3*original_slice)
                  + original_l_integral+original_l_tail)
    assert favor_lower > 0 and full_upper > favor_lower

    scaled = lambda value, digits: helpers["outward"](value, 10**digits)
    print(json.dumps({
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": ctx.prec,
        "first_zero_height_dyadic_128": ticks,
        "first_zero_hardy_signs": signs,
        "first_zero_eta_abs_ticks_38": scaled(eta1, 38),
        "kk_GeV_ticks_0": scaled(kk, 0),
        "t_star_ticks_18": scaled(t_star, 18),
        "m_star_GeV_ticks_10": scaled(m_star, 10),
        "winding": WINDING,
        "window_GeV": [MU_LO, MU_HI],
        "tolerance": str(TOL),
        "phase_map_determinant": determinant,
        "added_slice_factors": list(map(str, factors)),
        "exact_crossing_slope_masks": 2**slope_count,
        "minimum_nonzero_slope_determinant_ticks_12": scaled(ball(min_determinant), 12),
        "upper_activation_radius_ticks_12": scaled(r, 12),
        "uniform_added_slice_cap_ticks_12": scaled(added_slice, 12),
        "uniform_original_slice_cap_ticks_12": scaled(original_slice, 12),
        "log_mass_band_halfwidth_ticks_18": scaled(v_limit, 18),
        "eta_full_slice_cap_ticks_28": scaled(cap, 28),
        "two_doublet_band_area_ticks_28": scaled(band, 28),
        "original_l_contribution_cap_ticks_28": scaled(original_l_integral, 28),
        "original_l_exposure_tail_cap_ticks_32": scaled(original_l_tail, 32),
        "sub_boundary_exclusion_cap_ticks_32": scaled(sub_boundary_exclusions, 32),
        "favorable_area_lower_certificate_ticks_28": scaled(favor_lower, 28),
        "full_area_upper_certificate_ticks_28": scaled(full_upper, 28),
        "source_sha256": SOURCE_HASHES,
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
