"""复算第 39 章单塔的边界扰动、动量减除包络与 Dirac 有限常数。"""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

from flint import arb, ctx


ctx.prec = 192
ctx.threads = 1
PI = arb.pi()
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
G = tuple(map(F, ("0.467453", "0.63811", "1.0583")))
WIDTHS = tuple(map(F, ("0.000027", "0.00003", "0.0030")))
SIGNS = (-1, 1, -1)
Q0 = 1000
B_MAX = 10**28


def as_arb(value):
    f = F(value)
    return arb(f.numerator) / f.denominator


BETA = (F(41, 10), -F(19, 6), -F(7))
B12 = BETA[0] - BETA[1]
B23 = BETA[1] - BETA[2]
WEIGHTS = (B23, -(B12 + B23), B12)
WEIGHT_NORM = sum(map(abs, WEIGHTS))
L_TRACES = (F(3, 10), F(1, 2), F(0))
L_WEIGHT = -sum(w * t for w, t in zip(WEIGHTS, L_TRACES))


def required(couplings):
    return -4 * PI * as_arb(sum(w / g**2 for w, g in zip(WEIGHTS, couplings)))


def favorable_corner(center, radii, factor=F(1)):
    return tuple(g + sign * factor * radius for g, sign, radius
                 in zip(center, SIGNS, radii))


def box_threshold(center, radii, cap, upper):
    """用严格的 Arb 比较夹逼单调方程 required(g(ε)) = cap。"""
    low = F(0)
    high = F(upper)
    assert required(center) > cap
    assert required(favorable_corner(center, radii, high)) < cap
    for _ in range(64):
        middle = (low + high) / 2
        demand = required(favorable_corner(center, radii, middle))
        if demand > cap:
            low = middle
        else:
            assert demand < cap
            high = middle
    return as_arb(low).union(as_arb(high))


def decimal(value):
    return value.str(14)


def boundary_result(cap):
    favorable = favorable_corner(G, WIDTHS)
    center_gap = required(G) - cap
    box_gap = required(favorable) - cap
    norm = as_arb(WEIGHT_NORM)
    center_a = center_gap / norm
    box_a = box_gap / norm
    unit = (1, 1, 1)
    center_g = box_threshold(G, unit, cap, "0.01")
    box_g = box_threshold(favorable, unit, cap, "0.01")
    sigma = box_threshold(G, WIDTHS, cap, 12)
    # 三种单坐标扰动分别以其余两支为论文边际盒的有利角点。
    one_coordinate = []
    for g, w in zip(favorable, WEIGHTS):
        inverse_sq = as_arb(1 / g**2) + box_gap / (4 * PI * as_arb(w))
        one_coordinate.append(inverse_sq.rsqrt() - as_arb(g))
    return {
        "J_cap": decimal(cap),
        "residual_center": decimal(center_gap),
        "residual_marginal_box": decimal(box_gap),
        "A_Linf_center": decimal(center_a),
        "A_Linf_additional_to_box": decimal(box_a),
        "g_Linf_center": decimal(center_g),
        "g_Linf_additional_to_box": decimal(box_g),
        "marginal_box_scale_from_center": decimal(sigma),
        "one_g_coordinate_from_favorable_corner": list(map(decimal, one_coordinate)),
    }, box_a, box_g


def fermion_kernel(q_over_m):
    """Binger–Brodsky (3) 减去 5/3。输入严格正。"""
    beta = (1 + 4 / q_over_m**2).sqrt()
    return (beta * (1 / beta).atanh() - 1) * (3 - beta**2) + as_arb("1/3")


def beta_moment(power):
    # ∫(x(1-x))^power dx = (power!)^2/(2*power+1)!。
    return F(factorial(power)**2, factorial(2 * power + 1))


def main():
    for name, digest in SOURCES.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest
    assert sum(WEIGHTS) == 0
    assert sum(w * b for w, b in zip(WEIGHTS, BETA)) == 0
    assert WEIGHT_NORM == F(111, 5) and L_WEIGHT == F(22, 5)
    traces = (
        (F(1, 10), F(3, 2), F(1)),
        (F(4, 5), F(0), F(1, 2)),
        (F(1, 5), F(0), F(1, 2)),
        L_TRACES,
        (F(3, 5), F(0), F(0)),
    )
    assert tuple(map(sum, zip(*traces))) == (2, 2, 2)
    projections = tuple(sum(w * t for w, t in zip(WEIGHTS, row)) for row in traces)
    assert projections == (-9, F(67, 10), F(22, 5), -F(22, 5), F(23, 10))
    assert 6 * beta_moment(1) == 1 and 6 * beta_moment(2) == F(1, 5)
    # 6∫ x(1-x) log[x(1-x)] dx = 12∫(x-x²)log(x) dx。
    mean_log_u = 12 * (-F(1, 4) + F(1, 9))
    assert mean_log_u == -F(5, 3)
    mean_log_v = -as_arb(mean_log_u) - arb.const_euler()
    scalar_constant = -6 * (-1 + F(4, 4) - F(4, 9))
    gauge_projection = sum(w * ca for w, ca in zip(WEIGHTS, (0, 2, 3)))
    sm_projection = -F(67, 9) * gauge_projection - scalar_constant * L_WEIGHT / 3
    assert scalar_constant == F(8, 3) and sm_projection == -F(14, 15)
    sm_conversion = as_arb(sm_projection) / (4 * PI)

    # 直接使用固定证书给出的三个向外取整的全子窗包络。
    overhead = as_arb("23/5") * arb(9).log() + as_arb("0.16")
    overhead += 9 * as_arb("5.644") + 18 * as_arb("0.16")
    light = as_arb(L_WEIGHT)
    heat = (overhead + light * arb(B_MAX).log()) / (3 * PI)
    momentum = heat + light * (mean_log_v + 1 / arb(5 * B_MAX)) / (3 * PI)
    assert arb("36.88380") < heat < arb("36.88382")
    assert arb("37.392") < momentum < arb("37.393")

    heat_result, heat_radius, heat_g = boundary_result(heat)
    momentum_result, momentum_radius, momentum_g = boundary_result(momentum)
    assert arb("0.14307") < heat_radius < arb("0.14308")
    assert arb("0.1201") < momentum_radius < arb("0.1202")
    assert arb("0.0014") < heat_g < arb("0.0015")
    assert arb("0.0012") < momentum_g < arb("0.0013")

    mass_max = as_arb("0.0184")
    ratio = Q0 / mass_max
    finite_ms = ratio**2
    kernel = fermion_kernel(ratio)
    log_remainder = kernel - finite_ms.log() - as_arb(mean_log_u)
    assert 0 < log_remainder < 6 / finite_ms
    heavy_ratio = as_arb("1/100")
    assert 0 < fermion_kernel(heavy_ratio) < heavy_ratio**2 / 5
    ms_shift = -as_arb(mean_log_u) * light / (3 * PI)
    heat_momentum_shift = light * mean_log_v / (3 * PI)
    assert arb("0.778") < ms_shift < arb("0.779")
    assert arb("0.508") < heat_momentum_shift < arb("0.510")
    delta_em = -kernel / (3 * PI)
    assert arb("-2.138") < delta_em < arb("-2.136")

    mz = as_arb("91.1880")
    gf = as_arb("0.000011663788")
    z_to_neutral_dirac = gf * mz**3 / (6 * arb(2).sqrt() * PI)
    assert arb("0.331") < z_to_neutral_dirac < arb("0.333")
    z = (mass_max / mz)**2
    phase_space_deficit = (12*z**2 + 16*z**3) / (1 + (1 + 2*z)*(1 - 4*z).sqrt())
    assert 0 < phase_space_deficit < arb("1e-13")
    # 对更低的共同校准点，B_max 变大。继续用 1/(5 B_max_at_1_TeV)。
    slope = 2 * light / (3 * PI)
    from_mz = momentum + slope * (Q0 / mz).log()
    calibration_floor = Q0 * ((momentum - required(favorable_corner(G, WIDTHS)))
                              / slope).exp()
    assert arb("39.62") < from_mz < arb("39.64")
    assert arb("57") < calibration_floor < arb("58")
    print(json.dumps({
        "source_sha256": SOURCES,
        "minus_J_center": decimal(required(G)),
        "minus_J_favorable_marginal_corner": decimal(required(favorable_corner(G, WIDTHS))),
        "proper_time": heat_result,
        "spacelike_momentum_subtraction": momentum_result,
        "massless_SM_J_MOM_minus_MS": decimal(sm_conversion),
        "massless_SM_calibration_residual_marginal_box":
            decimal(required(favorable_corner(G, WIDTHS)) - momentum - sm_conversion),
        "massless_L_J_full_MS_minus_MOM": decimal(ms_shift),
        "massless_L_J_heat_minus_MOM": decimal(heat_momentum_shift),
        "finite_ms_log_remainder_at_18p4_MeV": decimal(log_remainder),
        "charged_Dirac_Aem_shift_from_Thomson_at_18p4_MeV": decimal(delta_em),
        "neutral_Dirac_tree_level_Z_partial_width_GeV": decimal(z_to_neutral_dirac),
        "spacelike_calibration_at_MZ_J_cap": decimal(from_mz),
        "sufficient_spacelike_calibration_floor_GeV": decimal(calibration_floor),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
