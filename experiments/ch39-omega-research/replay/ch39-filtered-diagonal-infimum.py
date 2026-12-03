"""Rational energy certificate for the original fixed-twist diagonal class."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import zip_longest
import json
from math import comb, factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PIN = "fbe472eed32833ec748b38b681cdede4dc8debe9"
HESSIAN = "ch39-filtered-diagonal-hessian"
HASHES = {
    HESSIAN + ".py": "fe7188fda3710ed789e26d6098b8b150fd68de321e2353040159eb5812cc9bf6",
    HESSIAN + ".json": "ef28852e9c52501afda5d6055229819688023b03309f196a1b96d38305579744",
    HESSIAN + ".md": "b130ef69a4ee6e281b752cad0f4b20ef8e5768e64fa88741541356e469aea92b",
}
AMPLITUDE = F(3, 4)
TAYLOR_ORDER = 14
ZERO = (F(0), F(0))


def constant(value):
    return (F(value), F(value))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(a, b):
    values = [x * y for x in a for y in b]
    return min(values), max(values)


def scale(value, bounds):
    return mul(constant(value), bounds)


def power(bounds, exponent):
    assert 0 <= bounds[0]
    return bounds[0]**exponent, bounds[1]**exponent


def outward(bounds, digits=24):
    unit = 10**digits
    lo, hi = bounds
    return F((lo * unit).__floor__(), unit), F((hi * unit).__ceil__(), unit)


def decimal_bounds(bounds, digits):
    unit = 10**digits
    return [f"{n // unit}.{n % unit:0{digits}d}"
            for n in (int(unit * value) for value in outward(bounds, digits))]


def polynomial_add(a, b):
    return [add(x, y) for x, y in zip_longest(a, b, fillvalue=ZERO)]


def polynomial_product(a, b):
    result = [ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] = add(result[i+j], mul(x, y))
    return result


def cosine_pair_coefficients(j, cosine2, sine2):
    # Coefficients in X = cos(phi)^2 for cos(phi+d)^(2j) + cos(phi-d)^(2j).
    result = [ZERO] * (j + 1)
    for k in range(j + 1):
        coefficient = scale(2 * comb(2*j, 2*k), mul(power(cosine2, j-k), power(sine2, k)))
        for m in range(k + 1):
            index = j - k + m
            result[index] = add(result[index], scale((-1)**m * comb(k, m), coefficient))
    return result


def lower_bound(pi, N, energies, counts):
    # For unit faces, 1-p(2*pi*Tg/N) <= alpha * |Tg|^2.
    alpha = F(329, 100)
    assert scale(F(N*N - 1, 3*N*N), power(pi, 2))[1] < alpha
    kappa = {7: F(19, 5), 3: F(67, 20)}
    lines = []
    separation_coefficient = F(0)
    for q, z in zip(energies, counts):
        if not z:
            lines.append(F(0))
            continue
        k = kappa[z]
        assert k >= alpha and 4*k*(k-alpha) >= F(z, q)*alpha
        # Minimum of 17*r + q*max(0, z-k*r)^2 on r >= 0.
        assert 0 < F(17, 2*q*k) < z
        minimum = F(17*z, k) - F(17**2, 4*q*k*k)
        lines.append(minimum)
        separation_coefficient = max(separation_coefficient, 2*q*z*k - 17)
    base = 17 * sum(energies)
    assert base == 714
    result = base + sum(lines)
    assert result == F(15902029177, 19446348)
    assert separation_coefficient == F(569, 2)
    return result, lines, separation_coefficient


def trial_line_energy(source):
    N, L = source["N"], source["L"]
    pi = source["PI"]  # Machin enclosure checked by the pinned replay.
    delta = scale(F(1, L), pi)
    sinc = outward(source["sinc_interval"](delta))
    sine2 = outward(power(mul(delta, sinc), 2))
    cosine2 = (1 - sine2[1], 1 - sine2[0])
    assert 0 < sinc[0] <= sinc[1] < 1
    argument = scale(2 * AMPLITUDE, pi)
    side = mul(argument, sinc)
    middle = mul(side, sinc)

    # The order-28 Taylor polynomial for the three active Fejer peaks.
    # Finite lag moments use both signs and the k=0 term.
    p_total = [constant(7)]
    for j in range(1, TAYLOR_ORDER + 1):
        moment = F(2 * sum((N-k) * k**(2*j) for k in range(1, N)),
                   N**(2*j + 2) * factorial(2*j))
        pair = cosine_pair_coefficients(j, cosine2, sine2)
        pair = [mul(coefficient, power(side, 2*j)) for coefficient in pair]
        pair[j] = add(pair[j], power(middle, 2*j))
        p_total = polynomial_add(p_total, [scale((-1)**j * moment, coefficient)
                                          for coefficient in pair])

    squared = polynomial_product(p_total, p_total)
    weight = polynomial_add([constant(17)], squared)
    integrand = polynomial_product(weight, [constant(3), constant(3 * AMPLITUDE**2)])
    polynomial_integral = ZERO
    for degree, coefficient in enumerate(integrand):
        haar_moment = F(comb(2*degree, degree), 4**degree)
        polynomial_integral = add(polynomial_integral, scale(haar_moment, coefficient))

    # Taylor's theorem through degree 29, using |cos^(30)| <= 1.
    # Every cosine argument in the lag sum is bounded by 2*pi*AMPLITUDE.
    exponent = 2 * TAYLOR_ORDER + 2
    peak_error = argument[1]**exponent / factorial(exponent)
    C_error = 3 * peak_error
    energy_error = 3 * (1 + AMPLITUDE**2) * C_error * (14 + C_error)
    assert energy_error < F(1, 10**9)
    return add(polynomial_integral, (-energy_error, energy_error)), energy_error


def main():
    for name, digest in HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest
    source = run_path(str(HERE / (HESSIAN + ".py")))
    published = json.loads((HERE / (HESSIAN + ".json")).read_bytes())
    assert json.loads(json.dumps(source["main"]())) == published
    reference = published["reference"]
    energies, counts = reference["Q"], reference["z"]
    assert (reference["index"], reference["E_B"], source["N"], source["L"]) == (3, 1290, 169, 13)
    assert energies == [3, 15, 18, 3, 3] and counts == [7, 3, 0, 7, 7]
    assert all(abs(value) < source["N"] for row in reference["face_fluxes"] for value in row)

    witness = published["witness"]
    k = tuple(witness["frequency"])
    v = tuple(map(F, witness["polarization"]))
    h = source["wedge"](k, v)
    face_flux = source["face_values"](h)
    short_lines = (0, 3, 4)
    for line in short_lines:
        flux = reference["face_fluxes"][line]
        assert all(value * background == 0 for value, background in zip(face_flux, flux))
    assert tuple(source["dot"](k, step) for step in source["STEPS"]) == (0, 0, 1, 0, -1)
    assert witness["lines_one_based"] == [1, 4]
    assert [value for value in face_flux if value] == [1, -1, 1]
    assert witness["support_faces"] == [[3, 4], [3, 5], [4, 5]]
    assert source["inner"](k, v) == 0 and source["norm2"](h) == 3

    lower, line_gaps, separation = lower_bound(source["PI"], source["N"], energies, counts)
    line, numerical_error = trial_line_energy(source)
    reference_line = (17 + 7**2) * 3
    pair = add(constant(1290 - 2*reference_line), scale(2, line))
    trio = add(constant(1290 - 3*reference_line), scale(3, line))
    assert F(1241246584, 10**6) < pair[0] <= pair[1] < F(1241246585, 10**6)
    assert F(1216869876, 10**6) < trio[0] <= trio[1] < F(1216869877, 10**6)
    assert (1290 - trio[1]) / separation > F(1, 4)

    sqrt5 = F(2236067977499789, 10**15), F(2236067977499790, 10**15)
    assert sqrt5[0]**2 < 5 < sqrt5[1]**2
    factor = mul(scale(4, power(source["PI"], 2)), (1/sqrt5[1], 1/sqrt5[0]))
    physical = mul((lower, trio[1]), factor)
    return {
        "source_commit": PIN,
        "checked_source_sha256": {**HASHES, **{name: digest for name, (_, digest) in source["PINS"].items()}},
        "index": reference["index"],
        "path_resolution": source["L"],
        "metric_determinant": "1/5",
        "plain_harmonic_energy": sum(energies),
        "filtered_harmonic_energy": reference["E_B"],
        "normalized_filter_free_floor": 714,
        "line_gap_lower_bounds": list(map(str, line_gaps)),
        "gap_above_714_lower_bound": str(lower - 714),
        "infimum_lower_bound": str(lower),
        "infimum_normalized_bracket_outward": decimal_bounds((lower, trio[1]), 6),
        "physical_action_factor": "(2*pi)^2/sqrt(5)",
        "infimum_physical_bracket_outward": decimal_bounds(physical, 6),
        "trial_curvature_amplitude": str(AMPLITUDE),
        "trial_connection_amplitude": "3/(8*pi)",
        "single_short_line_trial": decimal_bounds(line, 9),
        "two_line_antiphase_trial": decimal_bounds(pair, 9),
        "three_line_third_period_trial": decimal_bounds(trio, 9),
        "taylor_polynomial_degree_per_lag": 2*TAYLOR_ORDER,
        "single_line_uniform_energy_error_upper": str(outward((F(0), numerical_error), 15)[1]),
        "squared_curvature_distance_from_harmonic_for_minima_strictly_above": "1/4",
        "positive_marked_multisets": published["classified_marked_multisets_with_same_negative_witness_bound"]["3"],
        "positive_ordered_curvature_frames": published["ordered_frames_per_sign"],
        "evidence": "rational arithmetic for energy bounds and pinned orbit data; analytic proof for compactness",
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
