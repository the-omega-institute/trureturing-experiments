"""Certify five Gaussian-tail registration readings for .00799999 <= B/z <= .008."""

import json
from fractions import Fraction
from itertools import product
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
    companion = Path(__file__).with_name("native-prime-tail-8-readings.py")
    previous = run_path(str(companion))
    ctx.prec = 224
    points, radii, responses, magnitudes = (
        previous[name] for name in ("p", "radii", "U", "M")
    )
    first, second = magnitudes
    reference, gamma, rho, pilot_error = (
        previous[name] for name in ("ref", "gamma", "rho", "eps")
    )
    band = arb(".00799999").union(arb(".008"))
    inv_z = previous["iz"]
    pilot_cap = Fraction(9, 110)
    cap = arb(pilot_cap.numerator) / pilot_cap.denominator
    assert Fraction(".081") / Fraction(".99") == pilot_cap
    mismatch_max = previous["delta_max"]
    mismatch_min = (2 * arb.pi() * band - mismatch_max) / (1 + band)
    assert 0 < mismatch_min < mismatch_max
    assert 2 * arb.pi() * band - (1 + band) * mismatch_max > 0
    mean_gain_ratio = arb(".999999999").union(arb("1.000000001"))
    midpoint_cap = Fraction(653000001, 50000000000)
    midpoint_error = arb(midpoint_cap.numerator) / midpoint_cap.denominator
    assert 1 - cap * inv_z > arb(".999999999")
    assert 1 / (1 - cap * inv_z) < arb("1.000000001")
    assert pilot_error * (1 + cap * inv_z) < midpoint_error

    t_max = (1 + band) * arb("1.000000001")
    offsets = [point - reference for point in points]
    coarse_radius = 2 * pilot_error / band + arb(".162")
    assert coarse_radius < arb("3.5")
    assert (1 + band) * 2 * cap < arb(".166")
    assert arb(".166") * (coarse_radius + arb.pi()) / 2 < arb(".56")
    for offset, radius in zip(offsets, radii):
        location_error = pilot_error + cap * (abs(offset) + (arb.pi() + coarse_radius) * inv_z)
        envelope_radius = (2 * arb.pi() + mismatch_max / 2
                           + arb(".166") * (abs(offset) + (arb.pi() + coarse_radius) * inv_z) / 2)
        assert location_error < radius and envelope_radius < arb("6.4")
    displacement_bounds = [cap * abs(offset) + midpoint_error for offset in offsets]
    assert all(bound < radius for bound, radius in zip(displacement_bounds, radii))
    assert t_max * (radii[0] / 2 + displacement_bounds[0]) < 2 * radii[0] * arb("1.008000002")
    assert t_max * (radii[1] + displacement_bounds[1]) < 2 * radii[1] * arb("1.008000002")
    substitution = t_max * cap * (arb.pi() + arb("3.5") + pilot_error) * inv_z
    substitution_loss = 2 * (sum(map(abs, responses)) + arb(".01") * sum(magnitudes)) * substitution
    assert substitution_loss < arb("1e-7")
    correction = 12 * first * second * previous["E2"]
    fixed_loss = (32 * inv_z + (6 * previous["E1"] + arb(".002")) * sum(magnitudes)
                  + rho**2 * previous["H"] + arb("1e-7"))
    cosine, sine = rho.cos(), rho.sin()
    imaginary = acb(0, 1)
    low_weights = (arb(0), arb(".5"), arb(1))

    def carrier(delta, slope, gain, midpoint, t, right_weight):
        offsets_from_center = [gain * offset - midpoint for offset in offsets]
        beta_first = t * (radii[0] / 2 - offsets_from_center[0])
        q_first, q_second = ((delta + slope * offset) / 2 for offset in offsets)
        if right_weight is None:
            phases = [t * (radii[1] / 2 - offsets_from_center[1])]
            weights = [arb(1)]
        else:
            phases = [t * (sign * radii[1] - offsets_from_center[1]) for sign in (-1, 1)]
            weights = [1 - right_weight, right_weight]
        terms = [weight * acb(0, phase).exp() for weight, phase in zip(weights, phases)]
        average = sum(terms)
        vertices = []
        for signs in product((-1, 1), repeat=len(terms)):
            signed_average = sum(sign * term for sign, term in zip(signs, terms))
            timing_average = cosine * average + imaginary * sine * signed_average
            if right_weight is None:
                modulus_squared = arb(1)
            else:
                gap = 2 * radii[1] * t + (signs[1] - signs[0]) * rho
                modulus_squared = 1 - 2 * right_weight * (1 - right_weight) * (1 - gap.cos())
            vertices.append((signed_average, timing_average, modulus_squared))

        first_signal = 2 * (q_first - rho).sin() * (responses[0] * acb(0, beta_first).exp()).real
        second_signal = 2 * cosine * q_second.sin() * (responses[1] * average).real
        result = first_signal + second_signal
        for sign in (-1, 1):
            relative_phase = beta_first + sign * (q_first - q_second - rho)
            cross = gamma * acb(0, relative_phase).exp()
            second_response = responses[1] * acb(0, sign * q_second).exp()
            lower_bounds = []
            for signed_average, timing_average, modulus_squared in vertices:
                norm_squared = (first**2 + second**2 * modulus_squared + correction
                                + 2 * (cross * timing_average.conjugate()).real)
                if not norm_squared > 0:
                    return None
                signal = sign * sine * (second_response * signed_average).real
                lower_bounds.append((signal - arb(".01") * norm_squared.sqrt()).lower())
            result += min(lower_bounds)
        return (result - fixed_loss).lower()

    def bound(box):
        slope, gain, midpoint, position = (interval(*axis) for axis in box)
        low_mismatch = mismatch_min + (mismatch_max - mismatch_min) * position
        high_mismatch = 2 * arb.pi() * band - (1 + band) * low_mismatch
        low = [carrier(low_mismatch, slope, gain, midpoint, mean_gain_ratio, weight)
               for weight in low_weights]
        high = carrier(high_mismatch, -(1 + band) * slope, gain, midpoint,
                       (1 + band) * mean_gain_ratio, None)
        if any(value is None for value in (*low, high)):
            return arb(-1)
        return max(*low, high)

    start = ((-2 * pilot_cap, 2 * pilot_cap), (-pilot_cap, pilot_cap),
             (-midpoint_cap, midpoint_cap), (Fraction(0), Fraction(1)))
    subdivision_scales = tuple(map(Fraction, (".06", ".035", ".04", ".0011")))
    pending = [(start, 0)]
    tested = accepted = pruned = max_depth = 0
    minimum, target = arb(1), arb("1e-6")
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
            max_depth = max(max_depth, depth)
            continue
        assert depth < 48, (box, lower)
        widths = [(right - left) * scale for (left, right), scale in zip(box, subdivision_scales)]
        axis = max(range(len(widths)), key=widths.__getitem__)
        left, right = box[axis]
        middle = (left + right) / 2
        for ends in ((left, middle), (middle, right)):
            pending.append((box[:axis] + (ends,) + box[axis + 1:], depth + 1))
    assert tested + pruned == 2 * (accepted + pruned) - 1
    assert minimum > target
    print(json.dumps({"status": "PASS", "tested": tested, "accepted": accepted,
                      "pruned": pruned, "max_depth": max_depth, "lower_bound": str(minimum)},
                     indent=2))


if __name__ == "__main__":
    main()
