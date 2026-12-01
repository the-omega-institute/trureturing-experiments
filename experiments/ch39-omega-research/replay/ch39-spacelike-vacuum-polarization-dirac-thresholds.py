#!/usr/bin/env python3
"""重放类空 Dirac 阈值的全环面单侧界，使用有理数和 192 位 Arb。"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx


ctx.prec = 192
ctx.threads = 1
PI = arb.pi()
Q0_GEV = 10**3
KK_MIN_GEV = 10**13
KK_MAX_GEV = 10**17
B_MIN = (KK_MIN_GEV // Q0_GEV)**2
B_MAX = (KK_MAX_GEV // Q0_GEV)**2
SOURCES = {
    "ch39-global-finite-energy-dirac-threshold-window.md":
        "a681820d4bd909a3f8caa3cf914bc4f9c0253ddd229e1dfff3503941dd0de9f1",
    "ch39-global-finite-energy-dirac-threshold-window.py":
        "23bbb9bdc22623f13fa1294c5fbbb7e5c264b9588818d83220ee864b13443ff5",
    "ch39-source-clock-gauge-mismatch-light-mode.md":
        "fd48411db8575694a570fb729b3a492b999ee8cc05b743fbdb6fd7e6d2cd27af",
    "ch39-two-actual-native-dirac-determinant-thresholds.md":
        "31279a47ac2eb0bc22839e2074cd83d1394f6094bd82f2909450080e7dc40a2c",
}


def ball(value):
    number = Fraction(value)
    return arb(number.numerator) / number.denominator


def spectrum_and_boundary():
    # H、G、B_r 在 (1,1) 与 (1,-1) 方向上的本征值。
    h_eigenvalues = (Fraction(4 - 1, 5), Fraction(4 + 1, 5))
    g_eigenvalues = (Fraction(4 + 1, 3), Fraction(4 - 1, 3))
    assert all(h * g == 1 for h, g in zip(h_eigenvalues, g_eigenvalues))
    assert min(h_eigenvalues) == Fraction(3, 5) and min(g_eigenvalues) == 1
    marks = (1, 4, -2, -3, -6)
    q, u, d, _, _ = (1 + 2 * mark for mark in marks)
    assert d == -q and u == q**2 and q == 3

    charges = tuple(Fraction(charge, 6) for charge in (1, -4, 2, -3, 6))
    dimension_color = (3, 3, 3, 1, 1)
    dimension_weak = (2, 1, 1, 2, 1)
    assert tuple(s * 6 * y for s, y in zip((1, -1, -1, 1, -1), charges)) == marks
    indices = [
        (Fraction(3, 5) * y**2 * nc * nw,
         Fraction(nc, 2) * (nw == 2), Fraction(nw, 2) * (nc == 3))
        for y, nc, nw in zip(charges, dimension_color, dimension_weak)
    ]
    assert tuple(map(sum, zip(*indices))) == (2, 2, 2)
    b1, b2, b3 = (Fraction(v) for v in ("41/10", "-19/6", "-7"))
    b12, b23 = b1 - b2, b2 - b3
    weights = (b23, -(b12 + b23), b12)
    assert sum(weights) == sum(w*b for w, b in zip(weights, (b1, b2, b3))) == 0
    c_q, c_u, c_d, c_l, c_e = (sum(w*t for w, t in zip(weights, ts)) for ts in indices)
    assert (c_q, c_u, c_d, c_l, c_e) == (-9, Fraction(67, 10), Fraction(22, 5),
                                         Fraction(-22, 5), Fraction(23, 10))
    combined = (c_q + c_d, c_u, c_l, c_e)
    positive_sum = sum(c for c in combined if c > 0)
    negative_sum = -sum(c for c in combined if c < 0)
    assert positive_sum == negative_sum == 9
    assert c_u + combined[0] == Fraction(21, 10)
    assert Fraction(4, 3) / 2 == Fraction(2, 3)  # 无质量 Dirac 层的对数系数。

    centers = tuple(Fraction(v) for v in ("0.467453", "0.63811", "1.0583"))
    widths = tuple(Fraction(v) for v in ("0.000027", "0.00003", "0.0030"))
    lower_corner = tuple(g - e if w > 0 else g + e
                         for g, e, w in zip(centers, widths, weights))
    upper_corner = tuple(2*g - lo for g, lo in zip(centers, lower_corner))

    def required(couplings):
        return -4 * PI * ball(sum(w / g**2 for w, g in zip(weights, couplings)))

    center, lower, upper = map(required, (centers, lower_corner, upper_corner))
    assert ball("40.58190070") < center < ball("40.58190071")
    assert ball("40.06000838") < lower < ball("40.06000839")
    assert ball("41.09986209") < upper < ball("41.09986210")
    return center, lower, upper, weights, combined


def heat_envelopes(weight_norm):
    area = PI * ball("3/5").sqrt()
    minimum_p = ball("3/5") * PI**2
    q = (-minimum_p).exp()
    short_time = 8 * ball(weight_norm) * area * q / (minimum_p * (1 - q)**2)
    assert short_time < ball("0.16")

    amplitude = 1 + (-ball("3/4")).exp()
    amplitude += arb(-2).exp() / (1 - arb(-4).exp())
    amplitude += (-ball("15/4")).exp() / (1 - arb(-5).exp())

    def e1_upper(z):
        return (-z.log() - (1 - z) + (1 - z**2) / 4
                + arb(-1).exp() - arb(-2).exp() / 2)

    residual = 2 * amplitude * e1_upper(ball("1/4"))
    residual += amplitude**2 * e1_upper(ball("1/2"))
    assert amplitude < ball("1.634") and residual < ball("5.644")

    h = arb(3).sqrt() / PI
    beta = ball("12/5")
    assert h > ball("1/2") and minimum_p.sqrt() > beta
    assert 4 * area / minimum_p < 2
    modes, levels = 4, 36
    quadratic_counts = Counter(4*i*i - 2*i*j + 4*j*j
                               for i in range(-modes, modes + 1)
                               for j in range(-modes, modes + 1) if i or j)
    assert sum(quadratic_counts.values()) == 80
    magnetic_finite = arb(0)
    for quadratic, multiplicity in sorted(quadratic_counts.items()):
        p = PI**2 * ball(Fraction(quadratic, 5))
        for level in range(1, levels + 1):
            z = 2 * (p * level * h).sqrt()
            magnetic_finite += (multiplicity * 2 * area / p * (-z).exp()
                                * (PI * z / 2).sqrt() * (1 + 3 / (8 * z)))

    q = (-beta).exp()
    root_levels = arb(levels).sqrt()
    q_tail = (-beta * root_levels).exp()
    mode_tail = 16 * (1 + 2/beta + 2/beta**2) * q**(modes + 1) / ((modes + 1)*(1 - q))
    level_tail = 16 * (2*root_levels/beta + 2/beta**2) * q_tail / (1 - q_tail)
    magnetic_tail = mode_tail + level_tail
    assert magnetic_tail < ball("0.000095")
    assert magnetic_finite + magnetic_tail < ball("0.16")
    return short_time, residual, magnetic_finite, magnetic_tail


def kernel_moments_and_check():
    inverse_u_mean = 6
    density_mass = 6 * (Fraction(1, 2) - Fraction(1, 3))
    u_mean = 6 * (Fraction(1, 3) - Fraction(1, 2) + Fraction(1, 5))
    log_u_mean = 12 * (Fraction(-1, 4) + Fraction(1, 9))
    assert (density_mass, u_mean, log_u_mean) == (1, Fraction(1, 5), Fraction(-5, 3))

    # Q/Q0=2、m/Q0=1。半区间上核随 x 单调，面板质量精确积分。
    lower, upper = arb(0), arb(0)
    for panel in range(128):
        left, right = Fraction(panel, 256), Fraction(panel + 1, 256)
        panel_mass = 2 * (3*(right**2 - left**2) - 2*(right**3 - left**3))
        u_left, u_right = left*(1 - left), right*(1 - right)
        lower += ball(panel_mass) * ball((1 + 4*u_left)/(1 + u_left)).log()
        upper += ball(panel_mass) * ball((1 + 4*u_right)/(1 + u_right)).log()
    sharp_lower = arb(-1).exp() * arb(4).log()
    assert ball("0.39") < lower < upper < ball("0.41") < sharp_lower

    jensen = arb(1 + inverse_u_mean).log()
    exact_log_moment = -ball(log_u_mean) - arb.const_euler()
    negative_log_tail_bound = ball(u_mean / B_MIN)
    clipped_moment_upper = exact_log_moment + negative_log_tail_bound
    assert 0 < exact_log_moment < clipped_moment_upper < jensen
    return lower, upper, sharp_lower, jensen, clipped_moment_upper


def main():
    if not __debug__:
        raise RuntimeError("区间复算要求启用断言，请去掉 Python 的优化参数")
    for name, digest in SOURCES.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest, name

    center, required_min, required_max, weights, combined = spectrum_and_boundary()
    weight_norm = sum(abs(c) for c in combined)
    short_time, residual, magnetic_finite, magnetic_tail = heat_envelopes(weight_norm)
    kernel_lo, kernel_hi, sharp_sample_lo, jensen, clipped = kernel_moments_and_check()
    negative_sum = weight_norm / 2
    constant = (-ball(combined[0]) * arb(9).log() + ball("0.16")
                + ball(negative_sum) * ball("5.644") + ball(weight_norm) * ball("0.16"))
    coefficient = -ball(combined[2]) / (3 * PI)
    window_bound = constant / (3 * PI) + coefficient * arb(B_MAX).log()
    jensen_bound = window_bound + coefficient * jensen
    spacelike_bound = window_bound + coefficient * clipped
    margin = required_min - spacelike_bound
    center_margin = center - spacelike_bound
    spread = margin / ball(sum(w for w in weights if w > 0))
    critical_extra_log_moment = (required_min - window_bound) / coefficient
    assert window_bound < ball("36.88381")
    assert spacelike_bound < ball("37.392425") < jensen_bound < ball("37.792267")
    assert jensen_bound < required_min
    assert margin > ball("2.667583") and center_margin > ball("3.189475")
    assert spread > ball("0.2403228")
    assert ball("6.8034") < critical_extra_log_moment < ball("6.8035")

    intervals = {
        "ground_short_time_upper": short_time,
        "ground_residual_upper_per_phase": residual,
        "magnetic_finite_upper_per_phase": magnetic_finite,
        "magnetic_tail_upper_per_phase": magnetic_tail,
        "sharp_window_delta_J_bound": window_bound,
        "spacelike_sample_enclosure_lower": kernel_lo,
        "spacelike_sample_enclosure_upper": kernel_hi,
        "sharp_window_sample_lower": sharp_sample_lo,
        "extra_log_upper_jensen": jensen,
        "extra_log_upper_clipped": clipped,
        "spacelike_delta_J_upper_jensen": jensen_bound,
        "spacelike_delta_J_upper": spacelike_bound,
        "required_delta_J_box_min": required_min,
        "required_delta_J_center": center,
        "required_delta_J_box_max": required_max,
        "J_negative_margin_box": margin,
        "J_negative_margin_center": center_margin,
        "relative_inverse_coupling_spread_lower": spread,
        "critical_extra_log_moment": critical_extra_log_moment,
    }
    print(json.dumps({
        "source_sha256": SOURCES,
        "scheme": "one-loop spacelike Dirac polarization subtracted at fixed Q0",
        "Q0_GeV": Q0_GEV,
        "mandated_energy_window_GeV": [Q0_GEV, 10**17],
        "proof_energy_domain": "finite Q >= Q0",
        "M_KK_GeV": [KK_MIN_GEV, KK_MAX_GEV],
        "all_marked_phases_including_zero_modes": True,
        "crossing_exists": False,
        "values": {name: value.str(24) for name, value in intervals.items()},
    }, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
