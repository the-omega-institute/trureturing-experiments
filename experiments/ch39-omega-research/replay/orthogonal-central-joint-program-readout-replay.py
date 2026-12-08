"""Verify the joint path and program statistics in exact rational arithmetic."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


with redirect_stdout(StringIO()):
    native = run_path(str(Path(__file__).with_name(
        "orthogonal-state-independent-echo-replay.py"
    )))
basis, gate, action, conjugate = (
    native[name] for name in ("BASIS", "gate", "action", "conjugate")
)


def register_address(left, right):
    return prod(p for p, sign in zip((2, 3, 5, 7, 11, 13), (*left[1:], *right[1:]))
                if sign > 0)


def complex_multiply(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def cross_coefficients(vector):
    _, i, j, k = vector
    return j * (i + k) / 2, j * j / 2, i * k / 2


orthogonal_analyzers = {}
coordinate_analyzers = 0
for address in range(64):
    left, right = gate(address)
    analysis_basis = [action(conjugate(left), conjugate(right), vector) for vector in basis]
    coefficients = [cross_coefficients(vector) for vector in analysis_basis]
    assert tuple(map(sum, zip(*coefficients))) == (0, F(1, 2), 0)
    if any(value == 0 for vector in analysis_basis for value in vector):
        assert all(constant == backward == 0 for constant, _, backward in coefficients)
        coordinate_analyzers += 1
        continue
    assert all(abs(value) == F(1, 2) for vector in analysis_basis for value in vector)
    weights = [int(2 * vector[2] * (vector[1] + vector[3])) for vector in analysis_basis]
    assert sorted(weights) == [-1, 0, 0, 1]
    weighted = tuple(sum(weight * value for weight, value in zip(weights, column))
                     for column in zip(*coefficients))
    assert weighted == (F(1, 2), 0, 0)
    orthogonal_analyzers[register_address(left, right)] = (weights, coefficients)
assert len(orthogonal_analyzers) == coordinate_analyzers == 32
assert orthogonal_analyzers[2310][0] == [0, 1, 0, -1]
print("PASS: all 32 half-unit native analyzers give the joint signal and calibration weights.")


phases = ((1, 0), (-1, 0), (0, 1), (0, -1), (F(3, 5), F(4, 5)), (-F(12, 13), F(5, 13)))
contexts = (
    {1: (F(1, 2), 0), -1: (-F(1, 2), 0)},
    {1: (F(1, 4), F(1, 2)), -1: (-F(1, 8), F(1, 7))},
    {1: (F(1, 4), F(1, 8)), -1: (F(1, 7), -F(1, 5))},
)
weights, coefficients = orthogonal_analyzers[2310]
cases = 0
for z, context, has_offset in product(phases, contexts, (False, True)):
    signal, calibration = [F(0), F(0)], [F(0), F(0)]
    signal_second, calibration_second = F(0), F(0)
    total_probability = F(0)
    for axis, central_sign, index, binary_sign in product(range(2), (-1, 1), range(4), (-1, 1)):
        weight = weights[index]
        constant, forward, backward = coefficients[index]
        marginal = (1 + weight * F(z[0])) / 4
        block = (constant + (forward + backward) * z[0], (forward - backward) * z[1])
        moment = complex_multiply(context[central_sign], block)[axis]
        if has_offset:
            moment = moment * F(3, 4) + marginal * F(weight, 8)
        probability = (marginal + binary_sign * moment) / 8
        assert 0 <= probability <= 1
        total_probability += probability
        score = 2 * central_sign * binary_sign
        signal[axis] += probability * score
        calibration[axis] += probability * weight * score
        signal_second += probability * score ** 2
        calibration_second += probability * (score * weight) ** 2
    expected_gain = tuple(F(plus - minus) / 4 for plus, minus in zip(context[1], context[-1]))
    if has_offset:
        expected_gain = tuple(F(3, 4) * value for value in expected_gain)
    assert total_probability == 1
    assert tuple(calibration) == expected_gain and tuple(signal) == complex_multiply(expected_gain, z)
    assert signal_second == 4 and calibration_second == 2
    cases += 1
print(f"PASS: {cases} exact joint laws recover both means from the same data.")


one, imaginary_i, _, _ = basis
words = (
    ((1, 52, 26), one),
    ((1, 1, 1), tuple(-entry for entry in one)),
    ((1, 1, 47), imaginary_i),
    ((1, 52, 52), tuple(-entry for entry in imaginary_i)),
)
multiply, dot = native["multiply"], native["dot"]


def native_projection(address, point):
    left, right = gate(address)
    a = (0, *(2 * entry for entry in left[1:]))
    b = (0, *(2 * entry for entry in right[1:]))
    ax, xb = multiply(a, point), multiply(point, b)
    coefficients = (point, tuple(u - v for u, v in zip(ax, xb)),
                    tuple(-entry for entry in multiply(ax, b)))
    projection = tuple(entry for column in coefficients for entry in column[:2])
    return min(projection, tuple(-entry for entry in projection))


profiles = []
for word, expected in words:
    x, accum_left, accum_right = one, one, one
    profile = []
    for address in word:
        left, right = gate(address)
        profile.append(native_projection(address, x))
        successor = action(left, right, x)
        assert dot(x, successor) == F(1, 2)
        assert abs(successor[1]) != 1
        accum_left = multiply(left, accum_left)
        accum_right = multiply(right, accum_right)
        x = successor
    assert x == one and accum_left == accum_right == expected
    profiles.append(profile)
assert profiles[1:] == profiles[:-1]
print("PASS: three ordinary pulses give each of the four signed phases with the same clock profiles.")

quarter_phases = ((1, 0), (-1, 0), (0, 1), (0, -1))
near_phases = ((F(1, 10), F(1, 20)), (0, 0), (F(1, 20), 0), (0, -F(1, 10)))
gain = (F(1, 4), F(1, 3))
for z, imperfect in product(phases, (False, True)):
    observations = [(F(0), F(0)), (F(0), F(0))]
    alpha = beta = (F(0), F(0))
    for phase, perturbation in zip(quarter_phases, near_phases):
        overlap = complex_multiply(phase, gain)
        if imperfect:
            overlap = tuple(a + b for a, b in zip(overlap, perturbation))
        conjugate_phase = (phase[0], -phase[1])
        alpha = tuple(a + b / 4 for a, b in zip(
            alpha, complex_multiply(conjugate_phase, overlap)
        ))
        beta = tuple(a + b / 4 for a, b in zip(
            beta, complex_multiply(conjugate_phase, (overlap[0], -overlap[1]))
        ))
        for weight, (constant, forward, backward) in zip(weights, coefficients):
            block = (constant + (forward + backward) * z[0], (forward - backward) * z[1])
            marginal = (1 + weight * F(z[0])) / 4
            moment = (complex_multiply(overlap, block)[0] + marginal * F(weight, 8))
            for sign in (-1, 1):
                probability = (marginal + sign * moment) / 8
                assert 0 <= probability <= 1
                score = tuple(2 * sign * entry for entry in conjugate_phase)
                for slot, multiplier in enumerate((1, weight)):
                    observations[slot] = tuple(a + probability * multiplier * b
                                               for a, b in zip(observations[slot], score))
    expected_a = tuple((a + b) / 2 for a, b in zip(complex_multiply(alpha, z),
                       complex_multiply(beta, (z[0], -z[1]))))
    expected_g = tuple((a + b) / 2 for a, b in zip(alpha, beta))
    assert observations == [expected_a, expected_g]
    if not imperfect:
        assert beta == (0, 0)
        assert expected_a == complex_multiply(expected_g, z)
print("PASS: one X detector recovers the same complex pair in all 12 phased law checks.")
