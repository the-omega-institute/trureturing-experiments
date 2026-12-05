"""Arb certificate for jointly bounded timing and coefficient errors."""

from pathlib import Path
import runpy

from flint import acb, arb, ctx


def signed_margin(points, weights, center, band):
    inverse_cutoff = arb("1e-8")
    envelope_error = arb("32.2") * inverse_cutoff
    squared_measure_error = arb(53) * inverse_cutoff
    timing = arb(".002")
    coefficient = arb(".01")
    slope_limit = arb(".166")
    minimum_mismatch = arb.pi() * band / (1 + band / 2)
    maximum_mismatch = 2 * arb(".01306") + 7 * inverse_cutoff
    assert minimum_mismatch < maximum_mismatch

    responses = [weight / acb(1, -point) for point, weight in zip(points, weights)]
    magnitudes = list(map(abs, weights))
    offsets = [point - center for point in points]
    angle_bounds = [(maximum_mismatch + slope_limit * abs(offset)) / 2 + timing
                    for offset in offsets]
    assert all(angle < arb.pi() / 2 for angle in angle_bounds)
    real_response_lower = [response.real * angle.cos() - abs(response.imag) * angle.sin()
                           for response, angle in zip(responses, angle_bounds)]
    assert all(response.real > 0 for response in responses)
    assert sum(real_response_lower) > 0
    assert real_response_lower[0] > coefficient * magnitudes[0]

    correlation = weights[0] * weights[1].conjugate() / acb(1, (points[1] - points[0]) / 2)
    norm_correction = 12 * magnitudes[0] * magnitudes[1] * squared_measure_error
    diagonal = sum(magnitude**2 for magnitude in magnitudes)
    norm_lower = magnitudes[0] - magnitudes[1]
    assert norm_lower > 0
    second_derivative = abs(responses[1]) + coefficient * (
        magnitudes[1] + magnitudes[1]**2 / norm_lower
    )
    chord_loss = timing**2 * second_derivative / 2
    weight_sum = sum(magnitudes)
    remaining_error = 16 * inverse_cutoff + (6 * envelope_error + arb(".002")) * weight_sum

    minimum = arb(1)
    for index in range(33200):
        low = -slope_limit + arb(index) / 100000
        slope = low.union(low + arb(1) / 100000)
        half_phases = [(minimum_mismatch + slope * offset) / 2 for offset in offsets]
        bound = -remaining_error - 2 * chord_loss
        for sign in (-1, 1):
            phase1 = sign * (half_phases[0] - timing)
            endpoint_bounds = []
            for theta2 in (-timing, timing):
                phase2 = sign * half_phases[1] + theta2
                signal = sign * ((responses[0] * acb(0, phase1).exp()).imag
                                 + (responses[1] * acb(0, phase2).exp()).imag)
                cross = correlation * acb(0, phase1 - phase2).exp()
                norm = (diagonal + 2 * cross.real + norm_correction).sqrt()
                endpoint_bounds.append((signal - coefficient * norm).lower())
            bound += min(endpoint_bounds)
        minimum = min(minimum, bound.lower())
    return minimum


def main():
    ctx.prec = 192
    previous_replay = Path(__file__).with_name("native-prime-tail-carrier-band-refinement.py")
    check_affine_setup = runpy.run_path(str(previous_replay))["affine_gain_margin"]
    points = (arb(".0101"), arb(".7836"))
    weights = (acb(".539285", ".31133"), acb("-.222589", "-.304647"))
    grid_radii = (arb(".01423"), arb(".0754"))
    inverse_cutoff = arb("1e-8")
    eps = arb(".01306")
    gain_ratio = arb("1.01") / arb(".99")
    cases = (
        (".007968", (84, 157), "6.306e-7", "9e-10"),
        (".00797", (15, 30), "4.0305e-6", "8e-9"),
        (".007974", (7, 14), "1.0830e-5", "2.66e-7"),
        (".00798", (4, 9), "2.1030e-5", "4.85e-7"),
        (".00799", (3, 6), "3.8029e-5", "2e-6"),
        (".008", (2, 5), "5.5028e-5", "2e-6"),
    )
    for band_text, half_counts, aligned_floor, grid_floor in cases:
        band = arb(band_text)
        center, coarse_radius, _ = check_affine_setup(
            points, weights, band, eps, arb(".761"), arb(".069"), arb(".077")
        )
        assert arb(".02425") < center < arb(".02426")
        # Pilot intercept error <= (coarse_radius + .081)/z at |x0|<1.
        # The linked prior supplies h-g <= .01 and h >= -.01.
        assert center - arb(".01") - (coarse_radius + arb(".162")) * inverse_cutoff > arb(".0101")
        assert (center + arb(".01") + (coarse_radius + arb(".081")) * inverse_cutoff) / arb(".99") < arb(".99")
        for point, radius in zip(points, grid_radii):
            target_distance = abs(point - center) + (arb.pi() + coarse_radius) * inverse_cutoff
            pilot_displacement = eps + arb(".081") * target_distance / arb(".99")
            assert pilot_displacement < radius
            displacement = (arb.pi() + gain_ratio * (radius + pilot_displacement)) * inverse_cutoff
            assert point - displacement > arb(".01") and point + displacement < arb(".98")

        margin = signed_margin(points, weights, center, band)
        assert margin > arb(aligned_floor), (band_text, margin)
        loss = arb(0)
        for weight, radius, count in zip(weights, grid_radii, half_counts):
            nominal_gap = (1 + band + inverse_cutoff) * gain_ratio * radius / count
            loss += arb("1.02") * abs(weight) * nominal_gap * (nominal_gap + arb(".008")) / 4
        assert margin - loss > arb(grid_floor), (band_text, margin - loss)
        reads = 2 * sum(2 * count + 1 for count in half_counts)
        print(f"PASS: B/z={band_text}, {reads} extra real reads, aligned margin > {margin}, "
              f"margin after interpolation > {(margin - loss).lower()}")


if __name__ == "__main__":
    main()
