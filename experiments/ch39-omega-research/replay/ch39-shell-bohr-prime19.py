"""Recheck the shell, the finite-band approximants, and the actual-zero interpolation."""
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path

from flint import acb, arb, ctx

MODEL_PIN = "fcbd199db37a151a0c8f7fc36ef1fcc5e365b7e8"
MODEL_INPUTS = {
    "ch39-six-magnetic-box-frequency.md":
        "de3cc5336eaeef2f8443e80aef6c3f33a46272d40d319ece6e26c9782579cf84",
    "ch39-零点与标准模型规范群积分.md":
        "d304dca7c02bc483b1f39c383d3170f26cc6f595bcdaf7fcc19ea3bd99f3af70",
    "ch39-prime-cubic-flux-selector.md":
        "70734fd9fcf81e3dd3f8f9f3eb4f8667a7b7e17c43cb1ef6d6b8fc14952752f5",
}
RADIUS_SQUARED = 867
CLOCK_CHORDS = (244, 724, 804)


def fixed_point_bounds(value, places):
    scaled = value * 10**places
    return [int(scaled.lower().floor().fmpz()), int(scaled.upper().ceil().fmpz())]


def shell_chords():
    shell = [
        point for point in product(range(isqrt(RADIUS_SQUARED) + 1), repeat=3)
        if sum(x*x for x in point) == RADIUS_SQUARED
    ]
    chords = []
    for left, right in combinations(shell, 2):
        distance = sum((x-y)**2 for x, y in zip(left, right))
        if distance <= 804:
            chords.append(distance)
    assert len(shell) == 19 and len(chords) == 135
    return sorted(set(chords))


def square_free_part(number):
    for base in range(2, isqrt(number) + 1):
        while number % (base * base) == 0:
            number //= base * base
    return number


def clocks(chords):
    assert len(chords) == 23 and set(CLOCK_CHORDS) <= set(chords)
    for d in chords:
        assert 0 < d < RADIUS_SQUARED
    radicands = [d * (4 * RADIUS_SQUARED - d) for d in CLOCK_CHORDS]
    square_classes = [square_free_part(value) for value in radicands]
    assert len(set(square_classes)) == 3
    doubled_radius_squared = 2 * RADIUS_SQUARED
    theta0, theta1, theta2 = [
        (1 - arb(d) / doubled_radius_squared).acos() for d in CLOCK_CHORDS
    ]
    return (theta1-theta0, theta2-theta0), square_classes


def phase(angle):
    return acb(0, angle).exp()


def distance_squared(left, right):
    differences = [x-y for x, y in zip(left, right)]
    return sum(z.real*z.real + z.imag*z.imag for z in differences)


def interpolate(point, nodes, values):
    distances = [distance_squared(point, node) for node in nodes]
    weights = []
    for j in range(len(nodes)):
        weight = arb(1)
        for k, distance in enumerate(distances):
            if k != j:
                weight *= distance
        weights.append(weight)
    denominator = sum(weights)
    assert denominator > 0
    return sum(w * value for w, value in zip(weights, values)) / denominator


def main():
    for name, digest in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == digest, name
    ctx.prec = 192
    chords = shell_chords()
    (a, b), square_classes = clocks(chords)
    target_frequency = arb(19).log()
    local_window = 100
    witnesses = []
    previous_error = arb(1)
    for m, n in [(6, 1), (342, -295), (-9841, 8676)]:
        error = abs(m*a + n*b - target_frequency)
        assert 0 < error < previous_error
        witnesses.append({
            "mode": [m, n],
            "absolute_frequency_error_in_units_of_1e_12": fixed_point_bounds(error, 12),
            "complex_phase_error_bound_on_window_ceiling_in_units_of_1e_12":
                fixed_point_bounds(local_window*error, 12)[1],
        })
        previous_error = error

    zeros = acb.zeta_zeros(1, 5)
    heights = [zero.imag for zero in zeros]
    assert all(zero.real == arb(1)/2 for zero in zeros)
    assert heights[0] > 0 and all(x < y for x, y in zip(heights, heights[1:]))
    assert heights[2] < 30 < heights[3] < 32 < heights[4]
    assert arb(30).zeta_nzeros() == 3 and arb(32).zeta_nzeros() == 4
    points = [(phase(a*height), phase(b*height)) for height in heights[:4]]
    node_distances = [distance_squared(x, y) for x, y in combinations(points[:3], 2)]
    assert all(distance > 0 for distance in node_distances)
    held_out_errors = {}
    for harmonic in (1, 3):
        targets = [phase(harmonic * target_frequency * height) for height in heights[:4]]
        for point, expected in zip(points[:3], targets[:3]):
            assert abs(interpolate(point, points[:3], targets[:3]) - expected) < arb("1e-40")
        error = abs(interpolate(points[3], points[:3], targets[:3]) - targets[3])
        assert error > 0
        held_out_errors[str(harmonic)] = fixed_point_bounds(error, 9)

    return {
        "model_pin": MODEL_PIN,
        "arb_precision_bits": ctx.prec,
        "shell_vertices": 19,
        "shell_edges": 135,
        "shell_squared_chords": chords,
        "two_clock_input_squared_chords": CLOCK_CHORDS,
        "two_clock_input_square_free_radicands": square_classes,
        "local_window": [-local_window, local_window],
        "near_frequency_witnesses": witnesses,
        "actual_zero_interpolation": {
            "training_indices": [1, 2, 3],
            "held_out_index": 4,
            "positive_ordinate_intervals_in_units_of_1e_9": [
                fixed_point_bounds(height, 9) for height in heights[:4]
            ],
            "node_squared_distance_intervals_in_units_of_1e_9": [
                fixed_point_bounds(distance, 9) for distance in node_distances
            ],
            "training_absolute_error_strict_upper_bound": "1e-40",
            "held_out_absolute_errors_in_units_of_1e_9": held_out_errors,
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(main(), indent=2))
