"""Exact checks of central sign demodulation and antithetic calibration."""

from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from math import comb, prod
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    native = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))
_, i, j, k = native["BASIS"]


def multiply(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def squared_norm(z):
    return sum(value * value for value in z)


def ratio_at_floor(vector, floor):
    signal, gain = vector[:2], vector[2:]
    radius = (squared_norm(signal) + squared_norm(gain)) / 2
    support = radius + floor * max(1 - radius / floor, 0) ** 3
    numerator = multiply((gain[0], -gain[1]), signal)
    calibrated = tuple(value / support for value in numerator)
    assert squared_norm(calibrated) <= 1
    return calibrated


def ratio(vector, lower_bound):
    return ratio_at_floor(vector, lower_bound ** 2)


def demodulated_mean(plus, minus, offset):
    mean = [Q(0), Q(0)]
    for axis, setting, outcome in product(range(2), (-1, 1), (-1, 1)):
        expectation = offset[axis] + (plus if setting == 1 else minus)[axis]
        probability = (1 + outcome * expectation) / 2
        assert 0 <= probability <= 1
        mean[axis] += probability * 2 * setting * outcome / 4
    return tuple(mean)


phases = ((1, 0), (-1, 0), (0, 1), (0, -1), (Q(3, 5), Q(4, 5)), (Q(5, 13), -Q(12, 13)))
gains = ((Q(1, 4), Q(0)), (Q(0), -Q(1, 4)), (Q(3, 20), Q(1, 5)))
offsets = ((Q(0), Q(0)), (Q(1, 8), -Q(1, 8)), (-Q(1, 4), Q(1, 8)))
calibrations = 0
for phase, gain, signal_offset, baseline_offset in product(phases, gains, offsets, offsets):
    signal = multiply(gain, phase)
    measured_signal = demodulated_mean(signal, tuple(-k for k in signal), signal_offset)
    measured_gain = demodulated_mean(gain, tuple(-k for k in gain), baseline_offset)
    assert measured_signal == signal and measured_gain == gain
    assert ratio((*measured_signal, *measured_gain), Q(1, 4)) == phase
    calibrations += 1
print(f"PASS: {calibrations} exact central-setting calibrations with arbitrary common offsets.")


programs = {}
constant_overlaps = {}
for address in range(64):
    left, right = native["gate"](address)
    register = prod(p for p, sign in zip((2, 3, 5, 7, 11, 13), (*left[1:], *right[1:]))
                    if sign > 0)
    from_one = native["action"](left, right, i)
    from_zero = native["action"](left, right, j)
    programs[register] = (from_one, from_zero)
    if from_one[2] == from_zero[1] == 0:
        constant_overlaps[register] = (from_one[1] + from_zero[2]) / 2
assert len(constant_overlaps) == 16 and set(constant_overlaps.values()) == {Q(1, 2)}
assert programs[30030] == (j, k) and programs[3003] == (tuple(-entry for entry in k), j)
for phase, register in product(phases, (3003, 30030)):
    from_one, from_zero = programs[register]
    constant = (from_one[1] + from_zero[2]) / 2
    forward = from_one[2] / 2
    backward = from_zero[1] / 2
    overlap = (constant + (forward + backward) * phase[0], (forward - backward) * phase[1])
    expected = (Q(1, 2), 0) if register == 3003 else tuple(value / 2 for value in phase)
    assert overlap == expected
print("PASS: address 30030 reads z/2 and address 3003 reads 1/2 on the same marked copy.")

imperfect_plus = (Q(1, 2), Q(1, 4))
imperfect_minus = (-Q(1, 4), -Q(1, 8))
for phase in phases:
    a = demodulated_mean(multiply(imperfect_plus, phase), multiply(imperfect_minus, phase),
                         offsets[1])
    g = demodulated_mean(imperfect_plus, imperfect_minus, offsets[2])
    assert a == multiply(g, phase) and ratio((*a, *g), Q(1, 4)) == phase
print("PASS: shared imperfect central settings cancel in all six phase ratios.")


def block_mean(upper, lower, upper_count, samples):
    return tuple((upper_count * u + (samples - upper_count) * v) / samples
                 for u, v in zip(upper, lower))


def count_probability(upper_count, samples, chance):
    return comb(samples, upper_count) * chance ** upper_count * (1 - chance) ** (
        samples - upper_count
    )


def block_expectation(upper, lower, samples, chance, floor):
    result = [Q(0), Q(0)]
    for count in range(samples + 1):
        mean = block_mean(upper, lower, count, samples)
        probability = count_probability(count, samples, chance)
        for axis, value in enumerate(ratio_at_floor(mean, floor)):
            result[axis] += probability * value
    return tuple(result)


laws = (
    ((Q(2), Q(0), Q(0), Q(2)), (Q(-2), Q(0), Q(0), Q(-2)), Q(3, 5)),
    ((Q(0), Q(-2), Q(2), Q(0)), (Q(0), Q(2), Q(-2), Q(0)), Q(7, 12)),
    ((Q(2), Q(0), Q(0), Q(2)), (Q(0), Q(-2), Q(-2), Q(0)), Q(4, 7)),
)
levels = 0
for (upper, lower, chance), samples, calibrated in product(laws, (1, 2, 4, 8), (True, False)):
    half_floor = Q(1, 16) if calibrated else Q(1, samples)
    full_floor = half_floor if calibrated else Q(1, 2 * samples)
    antithetic_mean = [Q(0), Q(0)]
    for count_u, count_v in product(range(samples + 1), repeat=2):
        u = block_mean(upper, lower, count_u, samples)
        v = block_mean(upper, lower, count_v, samples)
        mid = tuple((x + y) / 2 for x, y in zip(u, v))
        products = zip(ratio_at_floor(mid, full_floor), ratio_at_floor(u, half_floor),
                       ratio_at_floor(v, half_floor))
        probability = count_probability(count_u, samples, chance) * count_probability(
            count_v, samples, chance
        )
        for axis, (mid_ratio, u_ratio, v_ratio) in enumerate(products):
            antithetic_mean[axis] += probability * (mid_ratio - (u_ratio + v_ratio) / 2)
    lower_expectation = block_expectation(upper, lower, samples, chance, half_floor)
    upper_expectation = block_expectation(upper, lower, 2 * samples, chance, full_floor)
    assert tuple(antithetic_mean) == tuple(u - v for u, v in zip(
        upper_expectation, lower_expectation
    ))
    levels += 1
rho = Q(3, 8)
assert (1 - rho) / (1 - 2 * rho) == Q(5, 2) and 1 / (4 * rho) < 1
for cap in range(20):
    accepted_cost = sum(Q(1, 2 * (j + 1) * (j + 2)) for j in range(cap + 1))
    assert accepted_cost == (1 - Q(1, cap + 2)) / 2
print(f"PASS: {levels} exact antithetic expectations and both level cost identities.")
