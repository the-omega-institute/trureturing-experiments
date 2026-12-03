"""Certify the local fixed-unit joint acceptance density for the passing root."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

from flint import arb, arb_mat, ctx

ANCHOR = "dddd962e13793d2321c3d68979c9350863ba709d"
ANCHOR_REPLAY = "standalone/ch39-cubic-absolute-gauge-masses/replay.py"
ANCHOR_SHA256 = "034428295026b7db4238e39c7e45c41502af930bc3b766c1bc2e0478b3ff4579"
SOURCE = "https://raw.githubusercontent.com/the-omega-institute/trureturing-experiments"
RESEARCH = "experiments/ch39-omega-research"


def load_anchor(pins):
    if pins is None:
        with urlopen(f"{SOURCE}/{ANCHOR}/{RESEARCH}/{ANCHOR_REPLAY}", timeout=30) as response:
            raw = response.read()
    else:
        raw = (pins / ANCHOR / ANCHOR_REPLAY).read_bytes()
    if sha256(raw).hexdigest() != ANCHOR_SHA256:
        raise ValueError("Absolute-gauge anchor replay digest mismatch")
    anchor = {"__name__": "_pinned_source", "__file__": ANCHOR_REPLAY}
    exec(compile(raw, ANCHOR_REPLAY, "exec"), anchor)
    return anchor


def relative_rows(matrix):
    return arb_mat([[matrix[i, j] for j in range(2)] for i in range(2)])


def row_bounds(matrix, radius):
    return [radius * sum(abs(matrix[i, j]) for j in range(matrix.ncols()))
            for i in range(matrix.nrows())]


def angular_jacobian(indices, values, rates):
    # The mass-log derivative is dF/(3F) on the negative signed-product branch.
    assert all(value < 0 for value in values)
    mass_log_rates = arb_mat([[rate / (3 * value) for rate in row]
                             for value, row in zip(values, rates, strict=True)])
    return -4 * indices * mass_log_rates


def certify(anchor, joint, selector, sources):
    gauge, cubic = joint["Gauge"](sources), joint["Cubic"](sources)
    L, W = joint["L"], joint["W"]
    indices = arb_mat(list(zip(*gauge.indices)))
    project = arb_mat([L, W, [arb(1) / 3] * 3])
    tolerance = cubic.real(anchor["TOLERANCE"])
    unit = arb(anchor["FIXED_UNIT"])

    _, quadratic, linear = anchor["fixed_cubic"](selector, sources["graph"], cubic.shell)
    limit = anchor["matching_inputs"](gauge, gauge.epsilon[1], L, W)
    v, _, delta, reference, ratios, target, split = limit
    center, root, root_values, signed_det, _, _ = anchor["root_box"](joint, cubic, ratios)
    root_angular = angular_jacobian(indices, root_values, cubic.rates(*root))
    root_projected = project * root_angular
    root_relative = relative_rows(root_projected)
    root_determinant = root_relative.det()
    assert root_determinant > 0
    assert (root_determinant - 1072 * signed_det / (root_values[1] * root_values[2])).contains(0)
    root_relative_inverse = root_relative.inv()
    root_common_slopes = (root_projected * root_relative_inverse).tolist()[2]
    root_component_slopes = root_angular * root_relative_inverse
    assert sum(map(abs, root_common_slopes)) < 1
    assert all(bound < 1 for bound in row_bounds(root_component_slopes, 1))
    leading_coefficient = 1 / (arb.pi()**2 * root_determinant)
    exact_unit = v * (-reference[2] - delta[1]/6 - (-root_values[2]).log()/3).exp()

    center_values = cubic.values(*center)
    center_jacobian = angular_jacobian(indices, center_values, cubic.rates(*center))
    approx_inverse = relative_rows(project * center_jacobian).inv()
    chart = arb_mat([[approx_inverse[i, j].mid() for j in range(2)] for i in range(2)])
    assert chart.det() > 0
    chart_radius = 2 * tolerance
    chart_box = arb_mat([[arb(0, chart_radius.upper())]] * 2)
    offsets = (chart * chart_box).entries()
    hull = [x + dx for x, dx in zip(center, offsets, strict=True)]
    assert all(abs(x) < arb.pi() for x in hull)

    # The same chart displacement appears on both angles. Multiply the rates
    # by the chart before taking the mean-value enclosure for the products.
    hull_rates = arb_mat(cubic.rates(*hull))
    product_rates = hull_rates * chart
    product_offsets = (product_rates * chart_box).entries()
    chart_values = [x + dx for x, dx in zip(center_values, product_offsets, strict=True)]
    chart_angular = angular_jacobian(indices, chart_values, product_rates.tolist())
    chart_projected = project * chart_angular
    identity = arb_mat([[1, 0], [0, 1]])
    relative_error_rate = relative_rows(chart_projected) - identity
    contraction = row_bounds(relative_error_rate, 1)
    assert all(bound < 1 for bound in contraction)
    chart_determinant = relative_rows(chart_projected).det()
    assert chart_determinant > 0

    height_floor = anchor["HEIGHT_FLOOR"]
    u_floor = 1 - Fraction(2, 4 * height_floor**2 + 1)
    epsilon_tail = gauge.epsilon_at(u_floor).union(gauge.epsilon[1])
    tail = anchor["matching_inputs"](gauge, epsilon_tail, L, W)
    av, _, ad, ar, _, tail_target, tail_split = tail
    _, _, base_limit = anchor["matched_increments"](gauge, v, unit, center_values, reference, delta)
    _, _, base_tail = anchor["matched_increments"](gauge, av, unit, center_values, ar, ad)
    base_limit = arb_mat([[value] for value in base_limit])
    base_tail = arb_mat([[value] for value in base_tail])
    projected_limit = (project * base_limit).entries()
    direct_tail = (project * base_tail).entries()
    common_shift = (project * (base_tail - base_limit))[2, 0]
    # Apply the two projections before subtracting the height-dependent terms.
    # This eliminates the common offset and the mass logs exactly.
    height_shift = [804 * (tail_target - target), -12 * (tail_split - split), common_shift]
    projected_tail = [direct.intersection(base + shift) for direct, base, shift in
                      zip(direct_tail, projected_limit, height_shift, strict=True)]

    # Across the whole chart, the common and individual cuts are slack for
    # the fixed unit. The height affects the offsets, independent of angles.
    common_bound = abs(projected_tail[2]) + row_bounds(chart_projected, chart_radius)[2]
    component_bounds = [abs(x) + d for x, d in
                        zip(base_tail.entries(), row_bounds(chart_angular, chart_radius), strict=True)]
    assert all(bound < tolerance for bound in [common_bound, *component_bounds])

    # Every relative residual target in [-tolerance,tolerance]^2 has exactly
    # one preimage in the chart by the contraction y -> target - (G(y)-y).
    chart_errors = [abs(x) + chart_radius*d
                    for x, d in zip(projected_tail[:2], contraction, strict=True)]
    assert all(tolerance + error < chart_radius for error in chart_errors)
    angular_density = tolerance**2 * chart.det() / (arb.pi()**2 * chart_determinant)
    assert angular_density > cubic.real("1.3831e-34")

    # An explicit parallelogram works simultaneously for all heights in the
    # tail. The center and both chart columns are exact dyadic values.
    inner_widths = ("9.9993e-7", "9.9999e-7")
    inner_radii = list(map(cubic.real, inner_widths))
    inner_bounds = [
        abs(base) + inner_radii[i] + sum(abs(relative_error_rate[i, j]) * radius
                                        for j, radius in enumerate(inner_radii))
        for i, base in enumerate(projected_tail[:2])
    ]
    assert all(bound < tolerance for bound in inner_bounds)
    accepted_density = inner_radii[0] * inner_radii[1] * chart.det() / arb.pi()**2
    strict_bound = "1.38299e-34"
    assert accepted_density > cubic.real(strict_bound)

    spectra, _ = anchor["check_spectra"](
        cubic, sources["shell"], hull, chart_values, quadratic, linear, anchor["SELECTED_BRACKETS"]
    )
    masses, mass_ratios = anchor["test_mass_window"](av, unit, spectra)

    describe = sources["shell"]["describe"]

    def interval(value, places):
        return [str(x) for x in describe(value, 10**places)]

    def vector(values, places):
        return [interval(x, places) for x in values]

    def matrix(values, places):
        return [vector(row, places) for row in values.tolist()]

    # A midpoint is an exact dyadic number. Report its mantissa and power
    # of two to reconstruct the parallelogram without endpoint rounding.
    def dyadic(value):
        mantissa, exponent = value.man_exp()
        return [str(mantissa), int(exponent)]

    return {
        "anchor_commit": ANCHOR,
        "precision_bits": ctx.prec,
        "tolerance_2pi_alpha_inverse": anchor["TOLERANCE"],
        "root_radians_ticks_1e-23": vector(root, 23),
        "root_exact_matched_unit_GeV_ticks_1e-3": interval(exact_unit, 3),
        "fixed_test_unit_GeV": anchor["FIXED_UNIT"],
        "physical_cubic_coefficients_c2_c1_ticks_1e-25": vector([quadratic, linear], 25),
        "root_L_W_common_angular_jacobian_ticks_1e-2": matrix(root_projected, 2),
        "root_relative_angular_jacobian_det_ticks_1e10": interval(root_determinant / 10**10, 0),
        "root_common_slopes_in_L_W_coords_ticks_1e-8": vector(root_common_slopes, 8),
        "root_component_slopes_in_L_W_coords_ticks_1e-8": matrix(root_component_slopes, 8),
        "exact_matched_unit_small_tolerance_density_coefficient_ticks_1e-34":
            interval(leading_coefficient, 34),
        "minimum_certified_height": height_floor,
        "tail_epsilon_ticks_1e-16": interval(epsilon_tail, 16),
        "tail_v_GeV_ticks_1e-3": interval(av, 3),
        "chart_dyadic_center_mantissa_exponent": [dyadic(x) for x in center],
        "chart_dyadic_matrix_mantissa_exponent": [[dyadic(x) for x in row] for row in chart.tolist()],
        "chart_half_width_in_residual_coordinates": "2e-6",
        "chart_angular_hull_radians_ticks_1e-19": vector(hull, 19),
        "chart_L_W_common_jacobian_ticks_1e-9": matrix(chart_projected, 9),
        "chart_relative_jacobian_det_ticks_1e-10": interval(chart_determinant, 10),
        "limit_center_L_W_common_ticks_1e-15": vector(projected_limit, 15),
        "tail_center_L_W_common_ticks_1e-15": vector(projected_tail, 15),
        "tail_L_W_common_height_shift_ticks_1e-15": vector(height_shift, 15),
        "chart_common_abs_bound_ticks_1e-12": interval(common_bound, 12),
        "chart_component_abs_bounds_ticks_1e-12": vector(component_bounds, 12),
        "chart_masses_GeV": [vector(row, 0) for row in masses],
        "chart_mass_over_v_ticks_1e-6": [vector(row, 6) for row in mass_ratios],
        "inner_parallelogram_L_W_half_widths_in_residual_coordinates": list(inner_widths),
        "inner_parallelogram_L_W_abs_bounds_ticks_1e-14": vector(inner_bounds, 14),
        "inner_parallelogram_density_ticks_1e-44": interval(accepted_density, 44),
        "all_tail_heights_lower_density_strict_bound": strict_bound,
        "local_natural_density_ticks_1e-44": interval(angular_density, 44),
        "original_questions_solved_jointly": 0,
    }


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", type=Path, help="offline inputs at <commit>/<research-relative path>")
    args = parser.parse_args()
    ctx.prec, ctx.threads = 256, 1
    anchor = load_anchor(args.pins)
    load = anchor["load"]
    joint = load(anchor["JOINT"], args.pins)
    selector = load(anchor["SELECTOR"], args.pins)
    sources = {key: load(pin, args.pins) for key, pin in joint["PINS"].items()}
    print(json.dumps(certify(anchor, joint, selector, sources), indent=2))


if __name__ == "__main__":
    main()
