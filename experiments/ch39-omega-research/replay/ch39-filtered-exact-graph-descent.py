"""Rational bounds for exact-graph descent of the original filtered Wilson action."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
HESSIAN = "ch39-filtered-diagonal-hessian"
HESSIAN_PIN = "fbe472eed32833ec748b38b681cdede4dc8debe9"
PINS = {
    f"{HESSIAN}.json": (
        HESSIAN_PIN,
        "ef28852e9c52501afda5d6055229819688023b03309f196a1b96d38305579744",
    ),
    f"{HESSIAN}.md": (
        HESSIAN_PIN,
        "b130ef69a4ee6e281b752cad0f4b20ef8e5768e64fa88741541356e469aea92b",
    ),
    "ch39-off-graph-instanton-derivation.md": (
        "5a8f4d150737c218cdb4cd2407dd8b94e19bb669",
        "2d9c2ef72bf188b27bcc035d223ff0c391891eec2df2f2935b70aaa1a2f8881b",
    ),
}


def certificate():
    for name, (_, digest) in PINS.items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == digest
    hessian = json.loads((ROOT / f"{HESSIAN}.json").read_bytes())
    reference = hessian["reference"]
    witness = hessian["witness"]
    assert (reference["E_B"], reference["index"]) == (1290, 3)
    assert witness["lines_one_based"] == [1, 4] and witness["amplitudes"] == [1, -1]
    assert witness["frequency"] == [0, 0, 1, 0]
    polarization = list(map(Fraction, witness["polarization"]))
    assert polarization == [0, 0, Fraction(-1, 2), 1]
    assert sum(v**2 for v in polarization) + sum(polarization)**2 == Fraction(3, 2)
    assert witness["Q_k_wedge_v"] == 3

    side_denominator = 13
    filter_size = side_denominator**2
    peak = Fraction(filter_size**2 - 1, 6)
    assert peak == -Fraction(witness["p_second_at_zero"])
    # Using pi < 22/7 and sqrt(5) < 9/4 in the geometric upper bounds.
    tau_squared_bound = Fraction(44, 7)**2
    assert tau_squared_bound < 40 and tau_squared_bound < Fraction(13, 2)**2
    assert Fraction(9, 4)**2 > 5
    assert Fraction(9, 4) * Fraction(22, 7)**2 * 4**4 / 2 < 3000
    assert 5 * (4 * Fraction(1, 20))**2 < Fraction(1, 4)

    weights = reference["weights"]
    responses = [z * q for z, q in zip(reference["z"], reference["Q"], strict=True)]
    flux_bound_squared = Fraction(40, filter_size**2)
    all_lines_bound = 2 * max(weights) + 2 * max(responses) * peak * flux_bound_squared
    pair_bound = max(2 * weights[i] + 2 * responses[i] * peak * flux_bound_squared for i in (0, 3))
    assert all_lines_bound < 732 and pair_bound < 412
    assert 3 < 2**2 and 40 * 6 < 16**2 and 40 * 3 < 11**2

    # For B >= 1, B*r is constant and B*r**2 = (B*r)**2/B.
    radius_numerator = Fraction(1, 3_000_000)
    assert radius_numerator < Fraction(1, 20) and 16 * radius_numerator + 4 < 5
    assert 5 + Fraction(40, side_denominator) < 9
    error_squared_bound = 75_000 * (9 * radius_numerator + 45 * radius_numerator**2)
    assert error_squared_bound < Fraction(1, 4)
    assert error_squared_bound * radius_numerator**2 / 25 < Fraction(1, 2)
    hessian_upper = Fraction(witness["E_B_second_derivative"][1])
    assert hessian_upper < -16256
    coarse_hessian_upper = -16256 + 412 * Fraction(1, 2) * (22 + Fraction(1, 2))
    assert coarse_hessian_upper == -11621

    assert Fraction(13, 2) * Fraction(4, side_denominator) * 4 == 8
    assert sum(reference["Q"]) == 42 < 7**2
    assert 11 + Fraction(1, 2) < 12 and 7 + 12 == 19
    derivative_scale = 2 * (filter_size - 1) * 8
    third_bound = 100 * (
        derivative_scale**3 * 19**2
        + 3 * derivative_scale**2 * 2 * 19 * 12
        + 3 * derivative_scale * 2 * 12**2
    )
    assert third_bound < 10**15
    amplitude = Fraction(1, 10**11)
    assert coarse_hessian_upper / 2 + Fraction(10**15, 6) * amplitude < -4000

    examples = {}
    for count in (1, side_denominator**4):
        radius = radius_numerator / count
        examples[str(count)] = {
            "upper_segment_count": 45 * count,
            "strict_upper_total_length": 9 * count,
            "cutoff_radius_parameter": str(radius),
            "exact_agreement_tube_radius": str(radius / 2),
        }

    return {
        "source_pins": {name: {"commit": commit, "sha256": digest}
                        for name, (commit, digest) in PINS.items()},
        "fixed_metric_Haar_reference_action": reference["E_B"],
        "fixed_continuous_index": reference["index"],
        "strict_upper_hessian_operator_bound_all_lines": 732,
        "strict_upper_hessian_operator_bound_lines_1_and_4": 412,
        "strict_upper_curvature_error_squared": str(error_squared_bound),
        "strict_upper_graph_preserving_hessian": int(coarse_hessian_upper),
        "strict_upper_absolute_third_derivative": third_bound,
        "nonzero_amplitude_maximum": str(amplitude),
        "strict_minimum_action_decrease_coefficient_times_t_squared": 4000,
        "strict_minimum_action_decrease_at_maximum_amplitude": str(4000 * amplitude**2),
        "sobolev_infimum_lower_bound": 17 * sum(reference["Q"]),
        "basepoint_examples": examples,
        "evidence": "Written proof with exact rational bounds conditional on the pinned Hessian certificate.",
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
