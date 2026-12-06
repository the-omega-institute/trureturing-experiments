"""Verify four fixed endpoint-carrier settings after the Gaussian pilot."""

import argparse
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx


def interval(left, right):
    return (arb(left.numerator) / left.denominator).union(
        arb(right.numerator) / right.denominator
    )


def min_abs(left, right):
    return min(abs(left), abs(right)) if left * right > 0 else Fraction(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minimum-band", default=".00799")
    options = parser.parse_args()
    lower_band = Fraction(options.minimum_band)
    upper_band = Fraction(".008")
    assert 0 < lower_band <= upper_band
    previous = run_path(str(Path(__file__).with_name("native-prime-tail-8-readings.py")))
    ctx.prec = 224
    band = interval(lower_band, upper_band)
    points, radii, responses, magnitudes = (
        previous[name] for name in ("p", "radii", "U", "M")
    )
    first, second = magnitudes
    reference, gamma, timing, pilot_error = (
        previous[name] for name in ("ref", "gamma", "rho", "eps")
    )
    inverse_carrier = previous["iz"]
    offsets = tuple(point - reference for point in points)
    pilot_cap = Fraction(9, 110)
    midpoint_cap = Fraction(".01306000002")
    cap = arb(pilot_cap.numerator) / pilot_cap.denominator
    midpoint_bound = arb(midpoint_cap.numerator) / midpoint_cap.denominator
    gain_ratio = arb(".999999999").union(arb("1.000000001"))
    mismatch_max = previous["delta_max"]
    mismatch_span = 2 * arb.pi() * band
    low_mismatch_min = (mismatch_span - mismatch_max) / (1 + band)
    mismatch_width = (2 + band) * mismatch_max - mismatch_span
    assert 0 < low_mismatch_min < mismatch_max
    assert mismatch_span - (1 + band) * mismatch_max > 0
    assert Fraction(".081") / Fraction(".99") == pilot_cap
    assert 1 - cap * inverse_carrier > arb(".999999999")
    assert 1 / (1 - cap * inverse_carrier) < arb("1.000000001")
    assert pilot_error * (1 + cap * inverse_carrier) < midpoint_bound

    low_settings = arb("-.29"), arb(".217")
    high_settings = arb(".276"), arb(".219")
    coarse_radius = 2 * pilot_error / band + arb(".162")
    assert coarse_radius < arb("3.5")
    assert (1 + band) * 2 * cap < arb(".166")
    assert arb(".166") * (coarse_radius + arb.pi()) / 2 < arb(".56")
    t_max = (1 + band) * arb("1.000000001")
    for offset, radius, low, high in zip(offsets, radii, low_settings, high_settings):
        location_error = pilot_error + cap * (abs(offset) + (arb.pi() + coarse_radius) * inverse_carrier)
        envelope_radius = (2 * arb.pi() + mismatch_max / 2
                           + arb(".166") * (abs(offset) + (arb.pi() + coarse_radius) * inverse_carrier) / 2)
        common_displacement = cap * abs(offset) + midpoint_bound
        assert location_error < radius and envelope_radius < arb("6.4")
        assert abs(low) < 1 and abs(high) < 1
        assert t_max * (common_displacement + max(abs(low), abs(high)) * radius) < (
            2 * radius * arb("1.008000002")
        )
    substitution = t_max * cap * (arb.pi() + arb("3.5") + pilot_error) * inverse_carrier
    substitution_loss = 2 * (sum(map(abs, responses)) + arb(".01") * sum(magnitudes)) * substitution
    assert substitution_loss < arb("1e-7")

    diagonal = first**2 + second**2 + 12 * first * second * previous["E2"]
    fixed_loss = (32 * inverse_carrier + (6 * previous["E1"] + arb(".002")) * sum(magnitudes)
                  + timing**2 * previous["H"] + arb("1e-7"))
    timing_sine, timing_cosine = timing.sin(), timing.cos()

    def carrier(mismatch, slope, gain, midpoint, scale, settings):
        phases = tuple(scale * (setting * radius - gain * offset + midpoint)
                       for setting, radius, offset in zip(settings, radii, offsets))
        q_first, q_second = ((mismatch + slope * offset) / 2 for offset in offsets)
        first_signal = responses[0] * acb(0, phases[0]).exp()
        second_signal = responses[1] * acb(0, phases[1]).exp()
        signal = (2 * (q_first - timing).sin() * first_signal.real
                  + 2 * timing_cosine * q_second.sin() * second_signal.real)
        offset_difference = points[0] - points[1]
        phase_difference = scale * (settings[0] * radii[0] - settings[1] * radii[1]
                                    - gain * offset_difference)
        phase_split = slope * offset_difference / 2 - timing
        for sign in (-1, 1):
            relative_phase = phase_difference + sign * phase_split
            vertex_signal = sign * timing_sine * (second_signal * acb(0, sign * q_second).exp()).real
            values = []
            for vertex in (-1, 1):
                cross = gamma * acb(0, relative_phase - vertex * timing).exp()
                square = diagonal + 2 * cross.real
                if not square > 0:
                    return None
                values.append((vertex * vertex_signal - arb(".01") * square.sqrt()).lower())
            signal += min(values)
        return (signal - fixed_loss).lower()

    def bound(box):
        slope, gain, midpoint, position = (interval(*axis) for axis in box)
        low_mismatch = low_mismatch_min + mismatch_width * position / (1 + band)
        high_mismatch = mismatch_max - mismatch_width * position
        low = carrier(low_mismatch, slope, gain, midpoint, gain_ratio, low_settings)
        high = carrier(high_mismatch, -(1 + band) * slope, gain, midpoint,
                       (1 + band) * gain_ratio, high_settings)
        return max(low, high) if low is not None and high is not None else arb(-1)

    start = ((-2 * pilot_cap, 2 * pilot_cap), (-pilot_cap, pilot_cap),
             (-midpoint_cap, midpoint_cap), (Fraction(0), Fraction(1)))
    scales = tuple(map(Fraction, (".06", ".035", ".04", ".0011")))
    pending = [(start, 0)]
    tested = accepted = pruned = maximum_depth = 0
    minimum, target = arb(1), arb("5e-6")
    while pending:
        box, depth = pending.pop()
        if min_abs(*box[1]) + min_abs(*box[0]) / 2 > pilot_cap:
            pruned += 1
            continue
        lower = bound(box)
        tested += 1
        if lower > target:
            minimum = min(minimum, lower)
            accepted += 1
            maximum_depth = max(maximum_depth, depth)
            continue
        assert depth < 36, (box, lower)
        widths = [(right - left) * scale for (left, right), scale in zip(box, scales)]
        axis = max(range(len(widths)), key=widths.__getitem__)
        left, right = box[axis]
        middle = (left + right) / 2
        for ends in ((left, middle), (middle, right)):
            pending.append((box[:axis] + (ends,) + box[axis + 1:], depth + 1))
    assert tested + pruned == 2 * (accepted + pruned) - 1
    assert minimum > target
    print(json.dumps({"status": "PASS", "minimum_band": options.minimum_band,
                      "tested": tested, "accepted": accepted, "pruned": pruned,
                      "max_depth": maximum_depth, "lower_bound": str(minimum)}, indent=2))


if __name__ == "__main__":
    main()
