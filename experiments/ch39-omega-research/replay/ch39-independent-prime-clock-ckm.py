#!/usr/bin/env python3
"""Certify the full CKM fit with two independently weighted prime clocks."""

from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

from flint import acb, acb_mat, arb, arb_mat, ctx


ORDINAL = 8_533_062_591
PHASE_SOURCE = "ch39-two-clocks-prime-phases.py"
PHASE_SHA256 = "b9dc323da87b5e42e637e058197c735c73375d09d027bfd5f2a638010a5380ab"
CHARACTERS = (0, 1, 2)
ANGLES = ("0.22704", "0.04275", "0.00377", "1.139")
SEED = ("0.00274262366", "-0.13374397195")
BISECTIONS = 64


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def fixed_height():
    source = Path(__file__).with_name(PHASE_SOURCE)
    require(sha256(source.read_bytes()).hexdigest() == PHASE_SHA256, "prime-phase source digest")
    phase = run_path(str(source))
    outer, inner = (phase["load_source"](*item) for item in phase["SOURCES"])
    witness, = (row for row in inner["WITNESSES"] if row[2] == ORDINAL)
    _, scale, _, lift, numerators, angle_bounds, spread_cap = witness
    require((scale, lift, angle_bounds, spread_cap) ==
            ("26.6508", 25101755, ("6.812833e-9", "6.812835e-9"), "0.000360069"),
            "published gauge parameters")
    denominator = inner["DYADIC_DENOMINATOR"]
    hardy_sign = outer["hardy_sign"]
    endpoints = lo, hi = tuple(arb(v) / denominator for v in numerators)
    require(lo.is_exact() and hi.is_exact(), "exact original endpoints")
    require((hardy_sign(lo), hardy_sign(hi)) == (-1, 1), "oriented original sign change")
    for _ in range(BISECTIONS):
        mid = (lo + hi) / 2
        require(mid.is_exact(), "exact Hardy midpoint")
        if hardy_sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    with redirect_stdout(sys.stderr):
        height = phase["zero_height"](ORDINAL, endpoints, (lo, hi), hardy_sign)
    require((hardy_sign(lo), hardy_sign(hi)) == (-1, 1), "oriented inner sign change")
    inner_denominator = denominator * 2**BISECTIONS
    inner_numerators = [(end * inner_denominator).unique_fmpz() for end in (lo, hi)]
    require(all(n is not None for n in inner_numerators), "integer inner numerators")

    tau = 2 * arb.pi()
    a, b, c = ((1 - arb(s) / 1734).acos() for s in (244, 724, 804))
    first = (b - a) * height / tau
    first_lift = first.floor().unique_fmpz()
    require(first_lift is not None, "first clock lift")
    first -= int(first_lift)
    difference = lift - (c - b) * height / tau
    require(arb(angle_bounds[0]) < difference < arb(angle_bounds[1]), "signed difference angle")
    require(all(abs(first - wall) > arb("0.005") for wall in (0, arb(1) / 2, 1)),
            "first clock away from walls")

    relative_angle = height * (arb(3) / 2).log()
    phase_turns = relative_angle / tau
    phase_lift = phase_turns.floor().unique_fmpz()
    require(phase_lift is not None, "relative prime phase lift")
    phase_turns -= int(phase_lift)
    eta = acb(0, relative_angle).exp()
    phases = tuple(acb(0, height * arb(p).log()).exp() for p in (2, 3))
    require((eta - phases[1] * phases[0].conjugate()).contains(0), "positive prime phase")
    return eta, phases, {
        "ordinal": ORDINAL,
        "height": height.str(39),
        "original_dyadic_numerators": list(map(str, numerators)),
        "original_dyadic_denominator_power": denominator.bit_length() - 1,
        "inner_dyadic_numerators": list(map(str, inner_numerators)),
        "inner_dyadic_denominator_power": inner_denominator.bit_length() - 1,
        "inner_hardy_signs": [-1, 1],
        "counts": [ORDINAL - 1, ORDINAL],
        "first_clock_turns": first.str(26),
        "wilson_difference_nanoturns": (10**9 * difference).str(26),
        "wilson_difference_strict_bounds_nanoturns": ["6.812833", "6.812835"],
        "gauge_fixed_log_scale_cited": scale,
        "gauge_spread_strict_cap_cited": spread_cap,
        "relative_prime_phase_turns": phase_turns.str(26),
    }


def ckm(angles):
    s12, c12 = angles[0].sin_cos()
    s23, c23 = angles[1].sin_cos()
    s13, c13 = angles[2].sin_cos()
    phase = acb(0, angles[3]).exp()
    return acb_mat([
        [c12*c13, s12*c13, s13*phase.conjugate()],
        [-s12*c23-c12*s23*s13*phase, c12*c23-s12*s23*s13*phase, s23*c13],
        [s12*s23-c12*c23*s13*phase, -c12*s23-s12*c23*s13*phase, c23*c13],
    ])


def gram_factor(v):
    # sqrt(rho) = 1/50 exactly.
    return acb_mat([[v[j, 1]/50, v[j, 2]] for j in CHARACTERS])


def equations(z, factor, eta):
    q, derivative = [], []
    for j in CHARACTERS:
        a, b = factor[j, 0], factor[j, 1]
        left, right = a*z + b, a.conjugate() - b.conjugate()*z
        q.append(left * right)
        derivative.append(a*right - left*b.conjugate())
    products, rows = [], []
    for j in CHARACTERS[1:]:
        phase = eta.conjugate() ** (j - CHARACTERS[0])
        products.append(phase * q[j] * q[0].conjugate())
        dz = phase * derivative[j] * q[0].conjugate()
        dbar = phase * q[j] * derivative[0].conjugate()
        rows.extend(((dz+dbar).imag, (dz-dbar).real))
    return arb_mat(2, 1, [value.imag for value in products]), arb_mat(2, 2, rows), products


def preconditioner(inverse):
    point = arb_mat(2, 2, [inverse[j, k].mid() for j in range(2) for k in range(2)])
    require(not point.det().contains(0), "invertible point preconditioner")
    return point


def certify_box(center, radius, factor, eta):
    value, at_center, _ = equations(acb(*center), factor, eta)
    require(not at_center.det().contains(0), "invertible Jacobian at center")
    inverse = at_center.inv()
    c = preconditioner(inverse)
    error = arb(0, radius)
    delta = arb_mat(2, 1, [error, error])
    box = tuple(x + error for x in center)
    _, jacobian, products = equations(acb(*box), factor, eta)
    determinant = jacobian.det()
    require(not determinant.contains(0), "invertible Jacobian throughout box")
    defect = arb_mat(2, 2, [1, 0, 0, 1]) - c * jacobian
    norm = max(sum(abs(defect[j, k]).upper() for k in range(2)).upper() for j in range(2))
    require(norm < 1, "uniform contraction in infinity norm")
    offset = -c * value + defect * delta
    require(all(abs(offset[j, 0]) < arb(radius) for j in range(2)),
            "strict Krawczyk inclusion")
    require(all(product.real > 0 for product in products), "two strict positive real parts")
    return box, offset, determinant, norm, c, inverse, products


def matrix_residual(matrix, cap):
    for j in range(matrix.nrows()):
        for k in range(matrix.ncols()):
            value = matrix[j, k]
            require(value.contains(0) and abs(value) < arb(cap), "direct matrix residual")


def matrix_strings(matrix, digits):
    return [[matrix[j, k].str(digits) for k in range(matrix.ncols())]
            for j in range(matrix.nrows())]


def readout(z, v, factor, phases, products, cap):
    norm = (1 + z.real**2 + z.imag**2).sqrt()
    mixing = acb_mat([[1, z], [-z.conjugate(), 1]]) / norm
    columns = factor * mixing
    amplitudes = [[abs(columns[j, k]) for k in range(2)] for j in CHARACTERS]
    require(all(a > 0 for row in amplitudes for a in row), "all six amplitudes strictly positive")
    q0 = columns[0, 1] * columns[0, 0].conjugate()
    require(abs(q0) > 0, "reference relative phase is defined")
    r = [phases[0]**j * columns[j, 0].conjugate() / amplitudes[j][0] for j in CHARACTERS]
    c2 = q0.conjugate() / abs(q0)
    gauge = acb_mat([[r[j] if j == k else 0 for k in CHARACTERS] for j in CHARACTERS])
    column_phases = acb_mat([[1, 0], [0, c2]])
    prime_columns = acb_mat([[amplitudes[j][k] * phases[k]**j for k in range(2)]
                            for j in CHARACTERS])
    matrix_residual(gauge * columns * column_phases - prime_columns, cap)
    g = factor * factor.conjugate().transpose()
    matrix_residual(columns * columns.conjugate().transpose() - g, cap)
    direct = gauge.conjugate().transpose() * prime_columns * prime_columns.conjugate().transpose() * gauge
    residual = direct - g
    matrix_residual(residual, cap)
    in_mass_basis = v.conjugate().transpose() * direct * v
    diagonal = acb_mat([[0, 0, 0], [0, arb(1)/2500, 0], [0, 0, 1]])
    matrix_residual(in_mass_basis - diagonal, cap)
    jarlskog = (v[0, 0]*v[1, 1]*v[0, 1].conjugate()*v[1, 0].conjugate()).imag
    rho = arb(1) / 2500
    direct_j = (direct[0, 1]*direct[1, 2]*direct[2, 0]).imag / (rho*(1-rho))
    require(jarlskog > 0 and direct_j.overlaps(jarlskog), "signed J from the reconstructed matrix")

    ratios = [row[1]/row[0] for row in amplitudes]
    require(ratios[0] < ratios[1] < ratios[2], "strictly distinct source profile ratios")
    return {
        "amplitudes_p2_p3": [[value.str(22) for value in row] for row in amplitudes],
        "phase_product_real_parts": [value.real.str(22) for value in products],
        "distinct_profiles_B_over_A": [ratio.str(18) for ratio in ratios],
        "abs_ckm_rows_u_c_t_columns_d_s_b": [[abs(v[j, k]).str(22) for k in CHARACTERS]
                                             for j in CHARACTERS],
        "J": jarlskog.str(22),
        "J_from_direct_gram": direct_j.str(22),
        "gram_residual_entrywise_absolute_strict_cap": cap,
        "gram_residual": matrix_strings(residual, 8),
    }


def main():
    ctx.prec, ctx.threads = 192, 1
    eta, phases, evidence = fixed_height()
    v = ckm(tuple(map(arb, ANGLES)))
    factor = gram_factor(v)
    seed = tuple(map(arb, SEED))
    _, offset, det, rate, inverse_point, inverse, _ = certify_box(seed, "2e-6", factor, eta)
    require(all(abs(offset[j, 0]) < arb("9e-9") for j in range(2)), "reported coarse image bound")
    require(arb("4.008e-13") < det < arb("4.010e-13"), "reported coarse determinant bound")
    require(rate < arb("3.63e-5"), "reported coarse contraction bound")

    # Point Newton corrections only pick an exact dyadic center for a second certificate.
    center = seed
    for _ in range(3):
        value, jacobian, _ = equations(acb(*center), factor, eta)
        correction = jacobian.inv() * value
        center = tuple((center[j] - correction[j, 0]).mid() for j in range(2))
    radius = "1e-24"
    tight, tight_offset, tight_det, _, _, _, products = certify_box(center, radius, factor, eta)
    require(all(abs(tight[j] - seed[j]) < arb("2e-6") for j in range(2)), "nested root box")
    root = acb(*tight)

    # This single ball computation covers every tuple in the Cartesian input box.
    angle_radius = "1e-9"
    nearby_v = ckm(tuple(arb(x, angle_radius) for x in ANGLES))
    nearby_factor = gram_factor(nearby_v)
    nearby_box, nearby_offset, nearby_det, nearby_rate, _, _, _ = certify_box(
        seed, "2e-6", nearby_factor, eta
    )
    require(all(abs(nearby_offset[j, 0]) < arb("1.84e-7") for j in range(2)),
            "reported neighborhood image bound")
    require(nearby_rate < arb("3.78e-5"), "reported neighborhood contraction bound")
    nearby_columns = nearby_factor * acb_mat([[1, acb(*nearby_box)],
                                              [-acb(*nearby_box).conjugate(), 1]])
    require(all(abs(nearby_columns[j, k]) > 0 for j in CHARACTERS for k in range(2)),
            "all six numerator moduli positive throughout the CKM input box")

    print(json.dumps({
        "finite_zero": evidence,
        "krawczyk": {
            "center": SEED, "closed_half_width": "2e-6",
            "image_offset": matrix_strings(offset, 12),
            "jacobian_det": det.str(16), "contraction_upper_bound": rate.str(15),
            "point_preconditioner": matrix_strings(inverse_point, 16),
            "center_jacobian_inverse": matrix_strings(inverse, 20),
            "point_preconditioner_dyadic_data_row_major": [
                [str(value) for value in inverse_point[j, k].man_exp()] for j in range(2) for k in range(2)
            ],
            "tight_center": [x.str(36) for x in center],
            "tight_center_dyadic_data": [[str(value) for value in x.man_exp()] for x in center],
            "tight_half_width": radius, "tight_image_offset": matrix_strings(tight_offset, 12),
            "tight_jacobian_det": tight_det.str(16),
            "root_real_imag": [root.real.str(35), root.imag.str(35)],
            "ckm_input_each_closed_half_width_rad": angle_radius,
            "nearby_image_offset": matrix_strings(nearby_offset, 12),
            "nearby_jacobian_det": nearby_det.str(16), "nearby_contraction_upper_bound": nearby_rate.str(15),
        },
        "normalized_readout": readout(root, v, factor, phases, products, "1e-21"),
    }, indent=2))


if __name__ == "__main__":
    main()
