"""Exact joint laws and polarization identities for the full native phase slots."""

from fractions import Fraction as F
from itertools import product
from math import ceil


def multiply(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def conjugate(a):
    return a[0], -a[1]


def scale(a, factor):
    return tuple(factor * entry for entry in a)


weights = (0, 1, 0, -1)
phase_samples = ((1, 0), (-1, 0), (0, 1), (0, -1), (F(3, 5), F(4, 5)),
                 (F(5, 13), -F(12, 13)))
carrier_overlaps = ((F(3, 7), 0), (0, -F(1, 3)), (F(1, 4), -F(1, 2)),
                    (-F(1, 7), F(5, 7)))
polarizations = (F(1), F(2, 3), F(1, 4), F(1, 19))


def joint_law(phase, overlap, polarization, setting, central_sign):
    i_times_p = (0, polarization)
    frame_factor = (1, 0)
    for _ in range(setting):
        frame_factor = multiply(i_times_p, frame_factor)
    phased_overlap = scale(multiply(frame_factor, overlap), central_sign)
    law = {}
    for index, (weight, result) in enumerate(zip(weights, (False, True, False, True))):
        # The nonzero program weights have p_i p_k = +1 in the half-unit basis.
        block = (F(phase[0] + weight, 4), 0) if result else (0, F(phase[1], 4))
        marginal = F(1 + weight * phase[0], 4)
        moment = multiply(phased_overlap, block)[0]
        for sign in (-1, 1):
            law[index, sign] = (marginal + sign * moment) / 2
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    return law


def joint_means(phase, overlap, polarization, setting):
    signal = calibration = F(0)
    for central_sign in (-1, 1):
        law = joint_law(phase, overlap, polarization, setting, central_sign)
        reflected = joint_law(conjugate(phase), conjugate(overlap), -polarization,
                              setting, central_sign)
        assert law == reflected
        for (index, sign), probability in law.items():
            contribution = probability * central_sign * sign / 2
            signal += contribution
            calibration += weights[index] * contribution
    return signal, calibration


examples = 0
for phase, overlap, polarization in product(phase_samples, carrier_overlaps, polarizations):
    signal, gain = zip(*(joint_means(phase, overlap, polarization, k) for k in range(4)))
    a = (signal[0], -signal[1])
    b = (gain[0], -gain[1])
    h = (-gain[2], gain[3])
    norm_b_squared = sum(value ** 2 for value in b)
    recovered_square = sum(x * y for x, y in zip(b, h)) / norm_b_squared
    assert recovered_square == polarization ** 2

    u = (a[0], a[1] / polarization)
    w = (b[0], b[1] / polarization)
    assert u == scale(multiply(overlap, phase), F(1, 2))
    assert w == scale(overlap, F(1, 2))
    denominator = sum(x ** 2 for x in (*u, *w))
    assert scale(multiply(conjugate(w), u), 2 / denominator) == phase
    determinant = b[0] * a[1] - b[1] * a[0]
    assert determinant == polarization * sum(value ** 2 for value in overlap) * phase[1] / 4
    law = joint_law(phase, overlap, polarization, 1, 1)
    plus = sum(probability for (index, _), probability in law.items() if weights[index] == 1)
    minus = sum(probability for (index, _), probability in law.items() if weights[index] == -1)
    assert 2 * (plus - minus) == phase[0]
    assert 16 * plus * minus == phase[1] ** 2
    examples += 1

print(f"PASS: {examples} exact joint laws identify p squared and recover z with known orientation.")
print("PASS: reversing the polarization, carrier phase and marked phase preserves every outcome probability.")
print(f"PASS: {examples} one-slot cases recover the signed imaginary part from the determinant and the program marginal.")

for parameter, polarization, visibility in product(
    (F(1, 3), F(1, 10), F(1, 100)), polarizations, (F(1, 4), F(1, 19))
):
    denominator = 1 + parameter ** 2
    phase = ((1 - parameter ** 2) / denominator, 2 * parameter / denominator)
    for k in (0, 1):
        positive = joint_law(phase, (visibility, 0), polarization, k, 1)
        negative = joint_law(conjugate(phase), (visibility, 0), polarization, k, 1)
        for key, probability in positive.items():
            index, _ = key
            if k == 0 or weights[index]:
                assert probability == negative[key]
            else:
                assert abs(probability - negative[key]) == polarization * visibility * phase[1] / 4
print("PASS: conjugate phases differ only in the zero-weight outcomes of the imaginary settings.")


coefficient = F(1)
for k in range(1, 129):
    coefficient *= F(2 * k - 1, 2 * k)
    assert coefficient ** 2 <= F(1, k + 1)
    assert (2 * k - 1) ** 2 * (k + 1) <= (2 * k) ** 2 * k
for q, x in product((F(1, 16), F(1, 25), F(1, 49)), (F(1, 2), F(2, 3), F(5, 7))):
    geometric_laplace = (q * x / (1 - (1 - q) * x)) ** 2
    assert geometric_laplace == (q / (1 / x - 1 + q)) ** 2
print("PASS: the rare-event reciprocal coefficient and two-success Laplace identities.")


def unbiased_one_slot(read, randbelow, p_bound, v_bound):
    """Return an exact rational pair, using read(setting, central_sign) on a fixed mark."""
    def program_success():
        first, _ = read(0, 1)
        second, _ = read(0, 1)
        return first == 1 and second == -1

    first, _ = read(0, 1)
    second, _ = read(0, 1)
    if first != 1 or second != -1:
        return 2 * first, F(0)

    coefficient = reciprocal = F(1)
    failures = 0
    while not program_success():
        failures += 1
        coefficient *= F(2 * failures - 1, 2 * failures)
        reciprocal += coefficient

    successes = trials = 0
    while successes < 2:
        successes += program_success()
        trials += 1
    base_length = ceil(trials / (F(p_bound) * F(v_bound)) ** 2)
    level = 0
    while randbelow(8) < 3:
        level += 1
    lower_length = 0 if level == 0 else base_length * 2 ** (level - 1)
    signal, gain = [0, 0], [0, 0]
    lower_sign = 0
    for shot in range(1, base_length * 2 ** level + 1):
        coordinate = randbelow(2)
        central_sign = 2 * randbelow(2) - 1
        weight, outcome = read(coordinate, central_sign)
        score = (1 - 2 * coordinate) * central_sign * outcome
        signal[coordinate] += score
        gain[coordinate] += score * weight
        if shot == lower_length:
            lower_sign = 1 if gain[0] * signal[1] >= gain[1] * signal[0] else -1
    upper_sign = 1 if gain[0] * signal[1] >= gain[1] * signal[0] else -1
    probability = F(5, 8) * F(3, 8) ** level
    return 2 * first, 4 * reciprocal * (upper_sign - lower_sign) / probability


program_outcomes = [(1, 1), (-1, 1)] * 4 + [(1, 1), (0, -1)]
scripted_reads = iter(program_outcomes)
scripted_draws = iter((7, 0, 1, 1, 1))
assert unbiased_one_slot(lambda *_: next(scripted_reads), lambda _: next(scripted_draws),
                         F(1), F(1)) == (2, F(32, 5))
assert next(scripted_reads, None) is None

pole_reads = iter(((1, 1), (0, 1)))
assert unbiased_one_slot(lambda *_: next(pole_reads), lambda _: None, F(1), F(1)) == (2, 0)
assert next(pole_reads, None) is None
print("PASS: the one-slot estimator executes the heralded branch and stops at a real pole.")
