"""Replay the individual-trace perturbations and the aligned descent."""

from pathlib import Path
from runpy import run_path

import mpmath as mp


def check_case(k, lam, panel, optimal_roll):
    r = lam**2 / 4
    g = 2 * lam * r / k
    transverse = ((k + 1) * g / 2, (k - 1) * g / 2)
    axial = (lam - r * g / 2, lam + r * g / 2)
    _, relative, gain = optimal_roll(k, lam, r)
    eta = gain / 2
    bound = 4 * k

    def direction(relative_angle):
        u = mp.sqrt(k**2 - 1) * mp.sin(relative_angle / 2)
        norm_squared = 1 + u**2
        offset = u * mp.sqrt(k**2 - norm_squared) / k

        def gap(difference):
            total = mp.sqrt(2 * norm_squared - difference**2)
            corner = (total - r) * (
                1 + lam + lam * r * (total - difference * offset) / norm_squared
            )
            return total + difference - corner

        difference = mp.findroot(gap, mp.sqrt(2) * lam)
        total = mp.sqrt(2 * norm_squared - difference**2)
        return mp.pi - mp.atan2(total - difference, total + difference), total + difference

    anchor, aligned = direction(0)
    optimum_direction, optimum = direction(relative)
    tolerance = mp.mpf("1e-58")
    assert abs(aligned - optimum - 2 * eta) < tolerance

    def raw_half_traces(route, angle):
        vector = (transverse[route] * mp.cos(angle),
                  transverse[route] * mp.sin(angle), axial[route])
        return [(mp.fdot(c, vector) + 2 * mp.fdot(left, vector) * mp.fdot(right, vector)) / g
                for c, left, right in panel]

    def distance_from_anchor(angle):
        return abs(mp.atan2(mp.sin(angle - anchor), mp.cos(angle - anchor)))

    def bump(angle):
        return max(0, 1 - bound * distance_from_anchor(angle) / eta)

    def measures(first, second, *, channels=False):
        first_raw = raw_half_traces(0, first)
        second_raw = raw_half_traces(1, second)
        signed = [a - b for a, b in zip(first_raw, second_raw)]
        perturbed = signed.copy()
        for angle, multiplier in ((first, 1 - 2 * bump(first)),
                                  (second, 1 - 2 * bump(second))):
            ali1, ali2 = raw_half_traces(0, angle), raw_half_traces(1, angle)
            for index, (a, b) in enumerate(zip(ali1, ali2)):
                sign = min(1, max(-1, 2 * (a - b)))
                perturbed[index] += eta * multiplier * sign / 2
        if channels:
            return list(map(abs, signed))
        return max(map(abs, signed)), max(map(abs, perturbed))

    anchor_true, anchor_noisy = measures(anchor, anchor)
    assert abs(anchor_true - aligned) < tolerance
    assert abs(anchor_noisy - (aligned - eta)) < tolerance
    # The two relative signs yield the two perpendicular mean choices.
    def rolls_for(delta, difference_direction):
        angle = difference_direction - mp.arg(transverse[0] - transverse[1] * mp.expj(delta))
        return angle, angle + delta

    sign = min((1, -1), key=lambda s: measures(*rolls_for(s * relative, optimum_direction))[0])
    first, second = rolls_for(sign * relative, optimum_direction)
    true_best, noisy_best = measures(first, second)
    assert not bump(first) and not bump(second)
    assert abs(true_best - optimum) < tolerance
    assert abs(noisy_best - anchor_noisy) < tolerance

    for delta in (relative / 8, -relative / 8, relative, -relative):
        assert measures(anchor + delta, anchor)[0] > aligned
        assert measures(anchor, anchor + delta)[0] > aligned
    initial_channels = measures(anchor, anchor, channels=True)
    step = relative / 64
    trial_direction, _ = direction(step)
    trial_channels = measures(*rolls_for(sign * step, trial_direction), channels=True)
    for initial, trial in zip(initial_channels, trial_channels):
        if abs(initial - aligned) < tolerance:
            assert trial < initial
        else:
            assert aligned - initial > 2 * eta

    epsilon = eta / 4
    smooth_radius = epsilon / (4 * bound)

    def smooth_sign(value):
        if abs(value) >= 1:
            return mp.sign(value)
        t = (1 + value) / 2
        rising, falling = mp.exp(-1 / t), mp.exp(-1 / (1 - t))
        return (rising - falling) / (rising + falling)

    anchor_traces = [raw_half_traces(route, anchor) for route in (0, 1)]
    anchor_signs = [smooth_sign(2 * (a - b)) for a, b in zip(*anchor_traces)]

    def smooth_traces(route, angle):
        outward = 1 if route == 0 else -1
        scaled_distance = distance_from_anchor(angle) / smooth_radius
        weight = (mp.exp(1 - 1 / (1 - scaled_distance**2))
                  if scaled_distance < 1 else 0)
        readings = raw_half_traces(route, angle)
        ali1, ali2 = raw_half_traces(0, angle), raw_half_traces(1, angle)
        perturbed = []
        for raw, at_anchor, sign_at_anchor, a, b in zip(
                readings, anchor_traces[route], anchor_signs, ali1, ali2):
            far = raw + outward * (eta + epsilon) * smooth_sign(2 * (a - b)) / 2
            near = at_anchor - outward * eta * sign_at_anchor / 2
            value = (1 - weight) * far + weight * near
            assert abs(value - raw) <= (eta + epsilon) / 2 + tolerance
            perturbed.append(value)
        return perturbed

    offsets = (-relative, -eta / (2 * bound), 0, eta / (2 * bound), relative)
    for left in offsets:
        for right in offsets:
            assert measures(anchor + left, anchor + right)[1] >= anchor_noisy - tolerance
    smooth_offsets = (-relative, -smooth_radius / 2, 0, smooth_radius / 2, relative)
    first_smooth = [smooth_traces(0, anchor + offset) for offset in smooth_offsets]
    second_smooth = [smooth_traces(1, anchor + offset) for offset in smooth_offsets]
    for first_trace in first_smooth:
        for second_trace in second_smooth:
            radius = max(abs(a - b) for a, b in zip(first_trace, second_trace))
            assert radius >= anchor_noisy - tolerance
    print(f"k={k}, lambda={lam}, sharp raw error/g={mp.nstr(eta, 10)}, "
          f"relative roll={mp.nstr(relative, 10)}")


if __name__ == "__main__":
    directory = Path(__file__).parent
    observer = run_path(str(directory / "cubic-clock-fibre-off-section.py"))
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    pole = run_path(str(directory / "cubic-clock-fibre-zero-transverse-pole.py"))
    with mp.workdps(75):
        forward = [tuple(tuple(mp.mpf(float(value)) for value in row) for row in channel)
                   for channel in zip(*observer["native_panel"](hamilton))]
        inverse = [(tuple(-value for value in c), left, right) for c, left, right in forward]
        for k in ("1.25", "2", "6"):
            for rows in (forward, forward + inverse):
                check_case(mp.mpf(k), mp.mpf("0.02"), rows, pole["optimal_relative_roll"])
