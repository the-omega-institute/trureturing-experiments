#!/usr/bin/env python3
"""Certify full native 003 relative determinants and one-loop projections."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx, fmpq

HERE = Path(__file__).resolve().parent
SOURCE_REVISION_FROM_BRIEF = "bbdcc460c"
SOURCE_HASHES = {
    "ch39-two-actual-zeros-finite-dirichlet-count.py":
        "9b399338658c1347e560eaa5d153dbc228f433443c85499694596a50bd944e20",
    "ch39-two-positive-zeros-common-gauge-scale.py":
        "04da5f17adc185efd73e98c99850da00234bafb3100d2a1fdcbe3ada471af3f5",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
    "ch39-native-three-flavor-flux-orbits-kinetic-gap.md":
        "1d2b0f6714736cecfcf13d2033e0a7d112d16e0c95bdfe4b669190597c712302",
    "ch39-native-dirac-tower-gauge-threshold-projection.py":
        "b1bbd28d1867c0e47dc2476b9a48eddc9d994cb6ed0d9c496051464f306f3d6f",
    "ch39-two-zero-one-loop-reference-cancellation.md":
        "d454e719cb7f6a77e70f7416407866c17b2ef15d16d4353f224a17b6cc790e73",
}
# Public cuts from ch39-two-positive-zeros-common-gauge-scale.py.
CUTS = {
    99596: (24, (1252427438599, 1252427438600), (1, -1)),
    4194321: (41, (4918464076523573853, 4918464076523573855), (-1, 1)),
}
# (dim color, dim weak, 6Y, flavor sign), in the output column order.
FIELDS = {
    "Q": (3, 2, 1, 1), "u^c": (3, 1, -4, -1), "d^c": (3, 1, 2, -1),
    "L": (1, 2, -3, 1), "e^c": (1, 1, 6, -1),
}
UV_POWER, SWITCH_POWER, IR_POWER = -9, -4, 5
BOX = 6
HEIGHT_BITS = 92
PRECISION = 192
DIGITS = 18


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rational(p, q):
    return arb(fmpq(p, q))


def outward(value, scale):
    scaled = value * scale
    require(scaled.is_finite(), "non-finite enclosure")
    return [int(scaled.lower().floor().unique_fmpz()),
            int(scaled.upper().ceil().unique_fmpz())]


def hardy_sign(t, pi):
    theta = acb(rational(1, 4), t / 2).lgamma().imag - t * pi.log() / 2
    value = acb(0, theta).exp() * acb(rational(1, 2), t).zeta()
    require(value.imag.contains(0) and not value.real.contains(0),
            "Hardy Z enclosure does not certify a real nonzero sign")
    return 1 if value.real > 0 else -1


def actual_height(number, pi):
    bits, ticks, signs = CUTS[number]
    lo, hi = (rational(k, 2**bits) for k in ticks)
    counts = [int(t.zeta_nzeros().unique_fmpz()) for t in (lo, hi)]
    require(counts == [number - 1, number], "fixed cut has wrong zero counts")
    require(tuple(hardy_sign(t, pi) for t in (lo, hi)) == signs, "fixed cut has wrong signs")
    # Use the library's proposed zero only to select dyadic endpoints.
    proposed = acb.zeta_zero(number).imag
    narrow = outward(proposed, 2**HEIGHT_BITS)
    require(narrow[1] - narrow[0] == 1, "dyadic refinement is too wide")
    left, right = (rational(k, 2**HEIGHT_BITS) for k in narrow)
    require(lo < left < right < hi, "refinement is outside the fixed cut")
    require(tuple(hardy_sign(t, pi) for t in (left, right)) == signs,
            "refinement failed to isolate the fixed cut's zero")
    return left.union(right), {
        "fixed_cut_bits": bits, "fixed_cut_ticks": ticks,
        "fixed_cut_counts": counts, "hardy_signs_on_both_cuts": signs,
        "refined_cut_bits": HEIGHT_BITS, "refined_cut_ticks": narrow,
    }


def phase_mod_one(value, center=0):
    word = (value + center).floor().unique_fmpz()
    require(word is not None, "phase enclosure crosses a choice of representative")
    return value - int(word)


def raw_clocks(height, pi):
    first = (1 - rational(244, 1734)).acos()
    return tuple(phase_mod_one(height * ((1 - rational(d, 1734)).acos() - first) / (2*pi))
                 for d in (724, 804))


def centered_phase(x, y, r):
    return tuple(phase_mod_one(a, rational(1, 2))
                 for a in (x + r*(x-y), y - r*(x-y)))


def traces(field):
    color, weak, charge, _ = field
    return (3 * color * weak * rational(charge, 6)**2 / 5,
            rational(color, 2) if weak == 2 else arb(0),
            rational(weak, 2) if color == 3 else arb(0))


def scale_residual(diff_12, diff_23):
    return (218*diff_23 - 115*diff_12) / 333


def dyadic(power):
    return arb(2)**power


def lattice_shell_tail(rate, shift, first):
    """Bound sum_{n>=first} n exp[-rate*(n-shift)^2]."""
    ratio = (-rate * (2*(first-shift)+1)).exp()
    return (-rate * (first-shift)**2).exp() * (
        first / (1-ratio) + ratio / (1-ratio)**2)


def quadrature(function, first_power, last_power):
    total = acb(0)
    for power in range(first_power, last_power):
        part = acb.integral(function, dyadic(power), dyadic(power+1),
                            abs_tol=dyadic(-72), rel_tol=dyadic(-72))
        require(part.is_finite() and part.imag.contains(0) and part.real.rad() < dyadic(-66),
                f"quadrature failed at [2^{power}, 2^{power+1}]")
        total += part
    return total.real


def certify_determinants(phases, pi):
    # Restrict G=I-J/5 to E3,E4; b^2 is the e^1,e^2 minor of G^-1=I+J.
    metric_diagonal, metric_offdiag = rational(4, 5), rational(-1, 5)
    det_h = metric_diagonal**2 - metric_offdiag**2
    b = arb(2**2 - 1**2).sqrt()
    k, prefactor = 2*pi*b, det_h.sqrt() / (4*pi)
    gauss = 4*pi**2
    c = rational(3, 20)
    start, switch, end = (dyadic(p) for p in (UV_POWER, SWITCH_POWER, IR_POWER))
    lattice = tuple(product(range(-BOX, BOX+1), repeat=2))

    q_uv = (-c/start).exp()
    uv = 16*prefactor*q_uv/(1-q_uv)**2 * (1/c + (1+c/start)/(k*c**2))
    dual_omission = (switch-start) * 16*prefactor*(k*start).coth()/start**2 * (
        lattice_shell_tail(c/switch, 0, BOX+1))
    direct_shell = lattice_shell_tail(gauss*switch, rational(1, 2), BOX+1)
    direct_omission = (end-switch)*16*(k*switch).coth()/switch * direct_shell

    # Poisson pairs n,-n give cosine coefficients; n=0 cancels exactly.
    dual = tuple((i, j, (metric_diagonal*(i*i+j*j)+2*metric_offdiag*i*j)/4)
                 for i, j in lattice if i > 0 or (i == 0 and j > 0))
    momenta = {}
    gaps = {}
    for r, (a, d) in phases.items():
        require(all(abs(v) < rational(1, 2) for v in (a, d)), "phase is not centered")
        # H^-1 has diagonal 4/3 and off-diagonal 1/3. Its least eigenvalue is 1.
        momenta[r] = tuple(gauss * (4*((i+a)**2+(j+d)**2)+2*(i+a)*(j+d))/3
                           for i, j in lattice)
        gaps[r] = gauss*(a*a+d*d)
        require(gaps[r] > 0, "no certified IR gap")

    def theta_at_switch(r):
        return sum((-lam*switch).exp() for lam in momenta[r]) + 8*direct_shell

    theta_bounds = {r: theta_at_switch(r) for r in phases}
    values, evidence = {}, {}
    ax, ay = phases[0]
    # r=1 and r=-2 are exact coordinate swaps before reduction modulo integers.
    for r in (1, 4, -3, -6):
        x, y = phases[r]
        coefs = tuple((2*((2*(i*x+j*y)).cos_pi()-(2*(i*ax+j*ay)).cos_pi()), rate)
                      for i, j, rate in dual)

        def dual_heat(t, analytic):
            if analytic and not t.real > 0:
                return acb("nan")
            series = sum(weight*(-rate/t).exp() for weight, rate in coefs)
            return -prefactor*(k*t).coth()*series/t**2

        def direct_heat(t, analytic):
            if analytic and not t.real > 0:
                return acb("nan")
            newer, base = (sum((-lam*t).exp() for lam in momenta[key]) for key in (r, 0))
            return -(k*t).coth()*(newer-base)/t

        short_middle = quadrature(dual_heat, UV_POWER, SWITCH_POWER)
        long_middle = quadrature(direct_heat, SWITCH_POWER, IR_POWER)
        ir = (k*end).coth()/end * sum(
            theta_bounds[key]*(-gaps[key]*(end-switch)).exp()/gaps[key] for key in (0, r))
        tail = uv+ir+dual_omission+direct_omission
        require(tail < dyadic(-80), "analytic remainder exceeds bound")
        values[r] = short_middle + long_middle + arb(0, tail.upper())
        evidence[r] = {"UV": uv, "IR": ir, "dual_lattice": dual_omission,
                       "direct_lattice": direct_omission,
                       "middle_radius": (short_middle+long_middle).rad()}
    values[-2] = values[1]
    evidence[-2] = evidence[1]
    return values, evidence, gaps, momenta, b


def one_heat_term(momenta, pi):
    """Compare the m=(0,0), magnetic-ground contribution for Q using Frullani."""
    middle = (2*BOX+1)**2 // 2
    old, new = momenta[0][middle], momenta[1][middle]
    log_ratio = (new/old).log()
    resolvent = acb.integral(lambda u, _: (new-old)/(old+(new-old)*u),
                            0, 1, abs_tol=dyadic(-72), rel_tol=dyadic(-72))
    require(resolvent.is_finite() and resolvent.real.rad() < dyadic(-66)
            and resolvent.imag.contains(0) and log_ratio.overlaps(resolvent.real),
            "one heat term disagrees with log of squared-mass ratio")
    index_diff = traces(FIELDS["Q"])[0] - traces(FIELDS["Q"])[1]
    projected = index_diff*log_ratio/(3*pi)
    dirac_beta_diff = 4*index_diff/3
    sharp_threshold = dirac_beta_diff/(2*pi) * (new.sqrt()/old.sqrt()).log()
    require(projected.overlaps(sharp_threshold), "one Dirac contribution has incorrect normalization")
    return {"lambda_reference": old, "lambda_Q": new, "log_lambda_ratio": log_ratio,
            "resolvent_integral": resolvent.real, "Theta_12": projected}


def main():
    ctx.prec = PRECISION
    ctx.threads = 1
    for name, digest in SOURCE_HASHES.items():
        require(sha256((HERE/name).read_bytes()).hexdigest() == digest,
                f"source SHA-256 mismatch: {name}")
    beta = (Fraction(41, 10), Fraction(-19, 6), Fraction(-7))
    require(sum(x*y for x, y in zip((-115, 333, -218), beta, strict=True)) == 0,
            "scale-elimination coefficients do not annihilate SM running")
    pi = arb.pi()
    g_input = (rational(467453, 10**6), rational(63811, 10**5), rational(10583, 10**4))
    a1, a2, a3 = (4*pi/g**2 for g in g_input)
    public_residual = scale_residual(a1-a2, a2-a3)
    scale = 10**DIGITS

    def intervals(mapping):
        return {key: outward(value, scale) for key, value in mapping.items()}

    rows = []
    for number in CUTS:
        height, certificate = actual_height(number, pi)
        x, y = raw_clocks(height, pi)
        r_by_field = {name: charge*sign for name, (_, _, charge, sign) in FIELDS.items()}
        phases = {r: centered_phase(x, y, r) for r in (0, *r_by_field.values())}
        values, errors, gaps, momenta, b = certify_determinants(phases, pi)
        determinants = {name: values[r] for name, r in r_by_field.items()}
        columns = zip(*(traces(field) for field in FIELDS.values()), strict=True)
        shift = [sum(t*d for t, d in zip(column, determinants.values(), strict=True))/(3*pi)
                 for column in columns]
        theta12, theta23 = shift[0]-shift[1], shift[1]-shift[2]
        residual = scale_residual(theta12, theta23)
        row = {
            "index": number, "height_certificate": certificate,
            "raw_clocks_e18": intervals({"x": x, "y": y}),
            "delta_e18": intervals(determinants),
            "projection_e18": intervals({"Theta_12": theta12, "Theta_23": theta23,
                                         "R_Theta": residual}),
            "conditional_constant_offset_R_A_plus_Theta_e18": outward(public_residual+residual, scale),
            "gap_lower_e18_by_r": {r: outward(value, scale)[0] for r, value in gaps.items()},
            "error_upper_e30_by_r": {r: {k: outward(v, 10**30)[1] for k, v in bounds.items()}
                                     for r, bounds in errors.items()},
            "one_heat_term_e18": intervals(one_heat_term(momenta, pi)),
        }
        require(all(hi-lo < 200 for lo, hi in (*row["delta_e18"].values(),
                                               *row["projection_e18"].values())),
                "reported determinant or projection is too wide")
        rows.append(row)
    print(json.dumps({"source_revision_from_brief": SOURCE_REVISION_FROM_BRIEF,
                      "source_sha256": SOURCE_HASHES, "b_squared": 3,
                      "b_e18": outward(b, scale), "boxes_include_all_tails": True,
                      "public_1TeV_SM_R_A_e18": outward(public_residual, scale),
                      "rows": rows}, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
