"""Certify the ten-reading endpoint grid using a slope-dependent timing bound."""

import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb


SLOPE_SCALE = 200000
SLOPE_MIN = -33200
SLOPE_CUT = 23960  # n = 0.1198


def lower_slope_margin(previous, minimum_mismatch):
    """Replay the aligned test on the cells below the monotonicity cutoff."""
    points, weights, responses, magnitudes = (
        previous[key] for key in ("points", "weights", "U", "M")
    )
    inverse_carrier, envelope_error, kernel_error, reference, timing = (
        previous[key] for key in ("iz", "E1", "E2", "center", "rho")
    )
    first, second = magnitudes
    gamma = weights[0] * weights[1].conjugate() / acb(1, (points[1] - points[0]) / 2)
    diagonal = first**2 + second**2
    correction = 12 * first * second * kernel_error
    timing_curvature = abs(responses[1]) + arb(".01") * (second + second**2 / (first - second))
    fixed_loss = (
        16 * inverse_carrier
        + (6 * envelope_error + arb(".002")) * (first + second)
        + timing_curvature * timing**2
    )
    minimum = arb(1)
    for tick in range(SLOPE_MIN, SLOPE_CUT):
        slope = (arb(tick) / SLOPE_SCALE).union(arb(tick + 1) / SLOPE_SCALE)
        q1, q2 = ((minimum_mismatch + slope * (point - reference)) / 2 for point in points)
        bound = -fixed_loss
        for sign in (-1, 1):
            phase1 = sign * (q1 - timing)
            contribution = arb(1)
            for shift in (-timing, timing):
                phase2 = sign * q2 + shift
                signal = sign * (
                    (responses[0] * acb(0, phase1).exp()).imag
                    + (responses[1] * acb(0, phase2).exp()).imag
                )
                norm_squared = diagonal + correction + 2 * (gamma * acb(0, phase1 - phase2).exp()).real
                contribution = contribution.min(signal - arb(".01") * norm_squared.sqrt()).lower()
            bound += contribution
        minimum = minimum.min(bound).lower()
    return minimum


def main():
    companion = Path(__file__).with_name("native-prime-tail-26-readings.py")
    previous = run_path(str(companion))
    previous["main"]()

    inverse_carrier, band, epsilon, envelope_error, reference, timing = (
        previous[key] for key in ("iz", "band", "eps", "E1", "center", "rho")
    )
    points, radii, responses, magnitudes = (
        previous[key] for key in ("points", "radii", "U", "M")
    )
    cutoff = arb(SLOPE_CUT) / SLOPE_SCALE
    kappa = arb("1.000000001")
    gain_gap = arb(".162") * inverse_carrier / arb(".99")
    derivative_error = (
        arb(".01") + 3 * envelope_error
        + (arb("8.002") + arb(".01") * arb(2).sqrt()) * inverse_carrier
    )
    curvature_error = (
        arb(".010000001") + 3 * envelope_error
        + arb("9.004") * inverse_carrier + 3 * inverse_carrier**2
    )
    minimum_mismatch = arb.pi() * band / (1 + band / 2)
    maximum_mismatch = 2 * epsilon + 7 * inverse_carrier
    offsets = [point - reference for point in points]
    phase_spans = [
        maximum_mismatch + arb(".166") * abs(offset) for offset in offsets
    ]
    grid_lengths = [(1 + band + inverse_carrier) * kappa * 2 * radius / count
                    for radius, count in zip(radii, (1, 2), strict=True)]
    timing_curvature = arb(".7972")
    assert 1 / (1 + points[1]**2).sqrt() + curvature_error < timing_curvature

    def interpolation_constants(index, phase_span):
        radius, response, magnitude = radii[index], responses[index], magnitudes[index]
        alpha = phase_span / 2 + arb(".56") * inverse_carrier + timing + 2 * (1 + band) * kappa * radius
        assert 0 < alpha < arb.pi() / 2
        cosine = (abs(response.real) + abs(response.imag) * alpha.sin()) / magnitude
        phase_gap = phase_span + arb("1.12") * inverse_carrier + (1 + band) * gain_gap * 2 * radius + 2 * timing
        quadratic = (phase_gap * cosine + 2 * curvature_error) / 2 + gain_gap * timing_curvature / kappa
        return alpha, quadratic

    alpha1, quadratic1 = interpolation_constants(0, phase_spans[0])
    response1, response2 = responses
    first_derivative = (
        (response1.real * alpha1.cos() - abs(response1.imag) * alpha1.sin()) / magnitudes[0]
        - derivative_error
    )
    assert first_derivative > arb(".82") and quadratic1 < arb(".02436")
    first_loss = magnitudes[0] * arb(".02436") * grid_lengths[0]**2 / 4

    assert offsets[1] > 0
    reduced_span = (minimum_mismatch - arb(".166") * offsets[1]).abs_upper().max(
        maximum_mismatch + cutoff * offsets[1]
    )
    _, low_quadratic = interpolation_constants(1, reduced_span)
    low_loss = first_loss + magnitudes[1] * (
        low_quadratic * grid_lengths[1]**2 + 4 * timing * timing_curvature * grid_lengths[1]
    ) / 4
    low_remainder = lower_slope_margin(previous, minimum_mismatch) - low_loss
    assert low_remainder > arb("6e-8"), low_remainder

    alpha2, high_quadratic = interpolation_constants(1, phase_spans[1])
    phase_lower = (
        (minimum_mismatch + cutoff * offsets[1]) / 2
        - arb(".56") * inverse_carrier - timing - grid_lengths[1]
    )
    assert -alpha2 < phase_lower < alpha2
    assert response2.real > 0 and response2.imag < 0
    second_derivative = (
        (response2.real * alpha2.cos() - response2.imag * phase_lower.sin()) / magnitudes[1]
        - derivative_error
    )
    assert second_derivative > arb("5e-5")
    high_loss = first_loss + magnitudes[1] * (
        high_quadratic * grid_lengths[1]**2 + 2 * timing * timing_curvature * grid_lengths[1]
    ) / 4
    high_remainder = arb("5.50e-5") - high_loss
    assert high_remainder > arb("1.48e-5"), high_remainder
    print(json.dumps({
        "additional_endpoint_readings": 2 * (2 + 3),
        "slope_cut": str(cutoff),
        "lower_slope_remaining_margin": str(low_remainder.lower()),
        "higher_slope_remaining_margin": str(high_remainder.lower()),
        "higher_slope_derivative_over_carrier": str(second_derivative.lower()),
    }, indent=2))
    print("PASS: ten additional endpoint-grid readings at B/z=.008.")


if __name__ == "__main__":
    main()
