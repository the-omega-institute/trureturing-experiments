"""Certify six Gaussian-tail endpoint-carrier readings at B/z = .008."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def interval(left, right):
    return (arb(left.numerator) / left.denominator).union(
        arb(right.numerator) / right.denominator
    )


def split(box, axis):
    left, right = box[axis]
    middle = (left + right) / 2
    return (
        box[:axis] + ((left, middle),) + box[axis + 1:],
        box[:axis] + ((middle, right),) + box[axis + 1:],
    )


def main():
    companion = Path(__file__).with_name("native-prime-tail-8-readings.py")
    previous = run_path(str(companion))
    ctx.prec = 224
    points, radii, responses, magnitudes = (
        previous[name] for name in ("p", "radii", "U", "M")
    )
    reference, rho, mismatch, gamma, kernel_error, inverse_carrier, envelope_error = (
        previous[name] for name in ("ref", "rho", "delta", "gamma", "E2", "iz", "E1")
    )
    first, second = magnitudes
    first_response, second_response = responses
    t_low, t_high = arb(".999999999"), arb("1.008000002")
    max_displacement = 2 * radii[0] * t_high
    beta_min, beta_max = -max_displacement / 4, 3 * max_displacement / 4
    correction = 12 * first * second * kernel_error
    timing_curvature = previous["H"]
    fixed = (32 * inverse_carrier + (6 * envelope_error + arb(".002")) * sum(magnitudes)
             + rho**2 * timing_curvature)
    assert all(response.real > 0 for response in responses)

    # Concavity of the paired functional in the common first-target displacement.
    # The second-target weighted average is within this disk about one.
    average_error = (2 * radii[1] * t_high)**2 / 8 + rho
    cross_angle = beta_max + rho + arb(".166") * (points[1] - points[0]) / 2
    disk_rectangle = acb(arb(1, average_error), arb(0, average_error))
    cross = gamma * acb(0, arb(0, cross_angle)).exp() * disk_rectangle
    assert cross.real < 0
    norm_lower = (first**2 + second**2 * (1 - average_error)**2 + 2 * cross.real.lower()).sqrt()
    phase_min = (mismatch - arb(".166") * abs(points[0] - reference)) / 2 - rho
    phase_max = (mismatch + arb(".166") * abs(points[0] - reference)) / 2 - rho
    assert 0 < phase_min and phase_max < arb.pi() / 2
    real_lower = first_response.real * beta_max.cos() - abs(first_response.imag) * beta_max.sin()
    assert real_lower > 0
    beta_curvature_bound = (-2 * phase_min.sin() * real_lower
                            + arb(".02") * cross.imag.abs_upper()**2 / norm_lower**3)
    assert beta_curvature_bound < arb("-.0028"), beta_curvature_bound

    timing_signs = list(product((-1, 1), repeat=2))
    imaginary_unit = acb(0, 1)
    sine, cosine = rho.sin(), rho.cos()
    target_margin = arb(".000005")

    def bound(box):
        slope, position, t_fraction = (interval(*axis) for axis in box)
        t = t_low + (t_high - t_low) * t_fraction
        q1, q2 = ((mismatch + slope * (point - reference)) / 2 for point in points)
        displacement = 2 * radii[1] * t
        left = (1 - position) * acb(0, -position * displacement).exp()
        right = position * acb(0, (1 - position) * displacement).exp()
        average = previous["avg"](position, displacement)
        signed_averages = {signs: signs[0] * left + signs[1] * right for signs in timing_signs}
        phase_averages = {signs: cosine * average + imaginary_unit * sine * value
                          for signs, value in signed_averages.items()}
        diagonal = {signs: first**2 + correction + second**2 * (
            1 - 2 * position * (1 - position) * (1 - (displacement + (signs[1] - signs[0]) * rho).cos())
        ) for signs in timing_signs}
        first_factor = 2 * (q1 - rho).sin()
        second_signals = {}
        for minus, plus in product(timing_signs, repeat=2):
            both = second_response * (signed_averages[plus] + signed_averages[minus])
            difference = second_response * (signed_averages[plus] - signed_averages[minus])
            second_signals[minus, plus] = (
                2 * cosine * q2.sin() * (second_response * average).real
                - sine * q2.sin() * both.imag + sine * q2.cos() * difference.real
            )

        result = arb(1)
        for beta in (beta_min, beta_max):
            first_signal = first_factor * (first_response * acb(0, beta).exp()).real
            norms = {}
            for sign, signs in product((-1, 1), timing_signs):
                phase = beta + sign * (q1 - q2 - rho)
                cross_term = gamma * acb(0, phase).exp() * phase_averages[signs].conjugate()
                norm_squared = diagonal[signs] + 2 * cross_term.real
                assert norm_squared > 0
                norms[sign, signs] = arb(".01") * norm_squared.sqrt()
            for (minus, plus), second_signal in second_signals.items():
                pair = first_signal + second_signal - norms[-1, minus] - norms[1, plus] - fixed
                result = result.min(pair.lower()).lower()
        return result

    minimum = arb(1)
    count = refinements = max_depth = 0
    for index in range(-166, 166):
        for position in range(50):
            box = ((Fraction(index, 1000), Fraction(index + 1, 1000)),
                   (Fraction(position, 50), Fraction(position + 1, 50)),
                   (Fraction(0), Fraction(1)))
            pending = [(box, 0)]
            while pending:
                current, depth = pending.pop()
                lower = bound(current)
                count += 1
                if lower > target_margin:
                    minimum = minimum.min(lower).lower()
                    max_depth = max(max_depth, depth)
                    continue
                assert depth < 12, (current, lower)
                refinements += 1
                pending.extend((child, depth + 1) for child in split(current, depth % 3))
        if index % 40 == 0:
            print(f"slope index {index}: {count} boxes tested, bound {minimum}", flush=True)
    assert minimum > target_margin
    print(f"PASS: six readings with margin {minimum}, {count} boxes, {refinements} bisections, "
          f"maximum depth {max_depth}, curvature upper bound {beta_curvature_bound}.")

    # The frozen norm is independent of the common mismatch rotation.
    narrower_band = arb(".007999")
    epsilon = previous["eps"]
    coarse_radius = 2 * epsilon / narrower_band + arb(".162")
    assert coarse_radius < arb("3.5")
    assert arb(".166") * (coarse_radius + arb.pi()) / 2 < arb(".56")
    for point, radius in zip(points, radii):
        midpoint_error = epsilon + arb(".081") / arb(".99") * (
            abs(point - reference) + (arb.pi() + coarse_radius) * inverse_carrier
        )
        assert midpoint_error < radius
        envelope_radius = (2 * arb.pi() + previous["delta_max"] / 2
                           + arb(".166") * (abs(point - reference)
                                             + (arb.pi() + coarse_radius) * inverse_carrier) / 2)
        assert envelope_radius < arb("6.4")
    narrower_mismatch = arb.pi() * narrower_band / (1 + narrower_band / 2)
    narrower_margin = minimum - (mismatch - narrower_mismatch) * sum(map(abs, responses))
    assert narrower_margin > arb(".0000021"), narrower_margin
    print(f"PASS: six readings throughout B/z in [.007999,.008], margin {narrower_margin}.")


if __name__ == "__main__":
    main()
