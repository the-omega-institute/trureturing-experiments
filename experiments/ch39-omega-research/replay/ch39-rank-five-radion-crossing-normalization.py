#!/usr/bin/env python3
"""Replay the charge normalization and the fixed rank-five crossing comparison."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path


PIN = "ab9ce1fb5ab1465922bf905e537b5f092c0acb4e"
SOURCES = {
    "rank-five-radion-scale-anomaly": "09c9978925d9f9baf136a77b949d124968e98536a5cc1f933cc768a63e9ba49d",
    "radion-rolling-bounds": "17825cde750ab7a077b78689c4d0c91f5ad6e8d87b048ac407cd651833aee91f",
    "weighted-hodge-torus-nec": "3f1817f5e1ec16d94726cb72440c3159185049a800526e881ad9c9a3eacbf0fd",
    "three-chiral-vectorlike-resonance-extension": "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "one-loop-radial-curvature": "5f77016d4bc945fcba1b50bbc9489a998c4456d3b4e257882f49f0d6091ded50",
    "filtered-cartan-gaussian": "7ed5c61de9c6863b18acd0d574a02788e894ef86982992df7fb0f1f7f3e414cb",
    "rank-five-baryon-flavor-anomaly": "cd814bfb945415d85c16e04226143e6ec0045c2deee931ed475602885a8223e5",
}


def check_sources():
    for name, digest in SOURCES.items():
        path = Path(__file__).parent / f"ch39-{name}.md"
        data = path.read_bytes() if path.is_file() else __loader__.get_data(str(path))
        assert sha256(data).hexdigest() == digest, path


def charge_kinetic_check():
    weights = (66, 26, 17, 66, 66)
    inverse_sum = sum(Q(1, weight) for weight in weights)
    dual_norms = []
    for index, weight in enumerate(weights):
        inverse_weight = Q(1, weight)
        dual_norm = inverse_weight - inverse_weight**2 / inverse_sum
        dual_norms.append(dual_norm)
        # Independent check in the integral basis E_ii-E_55, i=1,...,4.
        charge = [int(index == i) - int(index == 4) for i in range(4)]
        action = [Q(value, weights[i]) for i, value in enumerate(charge)]
        common = sum(action) / inverse_sum
        action = [entry - common / weights[i] for i, entry in enumerate(action)]
        for i, value in enumerate(charge):
            assert weights[i] * action[i] + weights[-1] * sum(action) == value
        assert sum(c * a for c, a in zip(charge, action)) == dual_norm
    assert dual_norms == [Q(1861, 137412), Q(39, 1388), Q(12, 347), Q(1861, 137412), Q(1861, 137412)]
    weight_chi = 1 / dual_norms[2]
    normalized = tuple(-Q(1, weight) / (inverse_sum - Q(1, weights[2])) for weight in weights)
    normalized = (*normalized[:2], Q(1), *normalized[3:])
    assert sum(normalized) == 0
    assert sum(weight * entry**2 for weight, entry in zip(weights, normalized)) == weight_chi == Q(347, 12)
    assert dual_norms[2] == max(dual_norms)
    return weight_chi, dual_norms, normalized


def atan_bounds(denominator):
    # Alternating sums through consecutive terms bound arctan(1/denominator).
    terms = [Q((-1)**k, (2*k + 1) * denominator**(2*k + 1)) for k in range(26)]
    return sum(terms), sum(terms[:-1])


def check_bounds(weight_chi):
    a_low, a_high = atan_bounds(5)
    b_low, b_high = atan_bounds(239)
    pi_low, pi_high = 16*a_low - 4*b_high, 16*a_high - 4*b_low
    s_low, s_high = Q("2.23606797749978969640"), Q("2.23606797749978969641")
    assert s_low**2 < 5 < s_high**2
    alpha_low, alpha_high = Q("38.65"), Q("38.68")
    # The Hodge convention has twice the flux energy for the same numerical g_8^2.
    flux_coefficient = 4*sum(w*f for w, f in zip((66, 26, 17, 66, 66), (3, 15, 18, 3, 3)))
    fermion_coefficient = 15*Q(29, 320)
    threshold = flux_coefficient / fermion_coefficient
    assert (flux_coefficient, threshold) == (5160, Q(110080, 29))
    match_low = s_low*threshold*pi_low**5*alpha_low/4
    match_high = s_high*threshold*pi_high**5*alpha_high/4
    bounds = {
        "B_f": (fermion_coefficient/(s_high*pi_high**4), fermion_coefficient/(s_low*pi_low**4), "0.00624100866694", "0.00624100866696"),
        "g8_H_squared_over_R4_threshold": (threshold*pi_low**6, threshold*pi_high**6, "3649300.77", "3649300.78"),
        "g_chi_squared_threshold": (s_low*threshold*pi_low**6/(2*weight_chi), s_high*threshold*pi_high**6/(2*weight_chi), "141096.56", "141096.57"),
        "g_chi_squared_threshold_over_16_pi2": (s_low*threshold*pi_low**4/(32*weight_chi), s_high*threshold*pi_high**4/(32*weight_chi), "893.50", "893.51"),
        "crossing_g_squared": (4*pi_low/alpha_high, 4*pi_high/alpha_low, "0.32488031", "0.32513249"),
        "g_chi_squared_threshold_over_crossing": (match_low/(2*weight_chi), match_high/(2*weight_chi), "433966.36", "434303.21"),
        "g8_H_squared_threshold_over_bulk_crossing_reference": (match_low, match_high, "25097721.48", "25117202.26"),
        "fermion_to_flux_if_equal_bulk_coefficients": (1/match_high, 1/match_low, "0.0000000398133", "0.0000000398443"),
    }
    for name, (lower, upper, left, right) in bounds.items():
        assert Q(left) < lower < upper < Q(right), name
    return {name: [left, right] for name, (_, _, left, right) in bounds.items()}


def check_radial_projection():
    # Each pair encodes x^power times a constant and log(x) coefficient.
    def derivative(power, constant, log_coefficient):
        return power*constant + log_coefficient, power*log_coefficient

    for power, constant, log_coefficient, expected in (
        (-4, 1, 0, (0, 0)), (-8, 1, 0, (-16, 0)),
        (-12, 1, 0, (0, 0)), (-12, 0, -2, (16, 0)), (0, 1, 0, (48, 0)),
    ):
        first, first_log = derivative(power, constant, log_coefficient)
        second, second_log = derivative(power, first, first_log)
        assert (second + 16*first + 48*constant, second_log + 16*first_log + 48*log_coefficient) == expected
    return {"volume": 0, "flux": -16, "quartic": 0, "fermion_log": 16, "Einstein_constant": 48}


if __name__ == "__main__":
    assert __debug__
    check_sources()
    weight, norms, direction = charge_kinetic_check()
    result = {
        "source_commit": PIN,
        "source_sha256": SOURCES,
        "charge_f3_effective_weight": str(weight),
        "fundamental_charge_inverse_kinetic_factors": [str(value) for value in norms],
        "charge_f3_unit_coupling_direction": [str(value) for value in direction],
        "strict_rational_enclosures": check_bounds(weight),
        "log_radius_projection_coefficients": check_radial_projection(),
    }
    print(json.dumps(result, indent=2, sort_keys=True))
