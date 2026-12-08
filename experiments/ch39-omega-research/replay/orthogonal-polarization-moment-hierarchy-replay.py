"""Exact two-slot threshold and finite odd-polarization filter checks."""

from fractions import Fraction as F
from itertools import product
from math import comb


def cossin(t):
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def carrier_moment(atoms, order):
    return tuple(sum(weight * p ** order * v[component] for weight, p, v in atoms)
                 for component in range(2))


def joint_probabilities(z, moment, setting, central_sign):
    x, y = z
    result = []
    for weight in (0, 1, 0, -1):
        marginal = (1 + weight * x) / 4
        real, imag = ((x + weight) / 4, 0) if weight else (0, y / 4)
        u, v = moment
        coefficient = u * real - v * imag if setting % 2 == 0 else -v * real - u * imag
        signed = central_sign * (-1) ** (setting // 2) * coefficient
        result.extend(((marginal - signed) / 2, (marginal + signed) / 2))
    assert min(result) >= 0 and sum(result) == 1
    return result


phases = ((F(0), F(1)), (F(3, 5), -F(4, 5)), (F(1), F(0)))
sharp_cases = 0
for root_ratio, a_parameter, relative_width in product(
    (F(2), F(3), F(5)), (F(1, 5), F(1, 3)), (F(1), F(6, 5))
):
    p_0, p_1 = 1 / root_ratio ** 2, F(1)
    middle = 1 / root_ratio
    k_two = (p_0 + p_1) / (2 * middle)
    cos_a, sin_a = cossin(a_parameter)
    tan_a = sin_a / cos_a
    tan_b = relative_width / (k_two * tan_a)
    required_ratio = 1 / (tan_a * tan_b)
    assert 1 < required_ratio <= k_two
    # Rescaling each edge keeps both magnitudes below one without altering the angles.
    lower = (F(1, 1 + tan_a), -tan_a / (1 + tan_a))
    upper = (-tan_b / (1 + tan_b), F(1, 1 + tan_b))
    mass_upper = -lower[1] / (upper[1] - lower[1])
    mass_p1 = (p_0 * p_1 - p_0 ** 2) / (p_1 ** 2 - p_0 ** 2)
    endpoint_law = ((1 - mass_p1, p_0), (mass_p1, p_1))
    mean_lower = sum(weight * p for weight, p in endpoint_law)
    assert middle / mean_lower == k_two
    mix = (required_ratio - 1) / (k_two - 1)
    atoms = tuple(((1 - mass_upper) * w, p, lower) for w, p in endpoint_law)
    atoms += tuple((mass_upper * (1 - mix) * w, p, upper) for w, p in endpoint_law)
    atoms += ((mass_upper * mix, middle, upper),)
    moments = [carrier_moment(atoms, r) for r in range(3)]
    assert moments[0][1] == moments[2][1] == moments[1][0] == 0
    for (x, y), r, sign in product(phases, range(3), (-1, 1)):
        assert joint_probabilities((x, y), moments[r], r, sign) == joint_probabilities(
            (x, -y), moments[r], r, sign
        )
    sharp_cases += 1
print(f"PASS: {sharp_cases} two-slot edge laws erase the marked sign at and beyond the threshold.")


for root_ratio in (F(2), F(3), F(5)):
    p_0, p_1 = 1 / root_ratio ** 2, F(1)
    midpoint = 1 / root_ratio
    k_two = (p_0 + p_1) / (2 * midpoint)
    slope_product = (1 / k_two + 1 / root_ratio ** 2) / 2
    assert k_two * slope_product < 1 < root_ratio ** 2 * slope_product
    tan_a, tan_b = F(1, 2), 2 * slope_product
    max_l = 2 * midpoint / tan_b
    min_l = (p_0 + p_1) * tan_a
    l_value = (min_l + max_l) / 2
    for fraction in (F(0), F(1, 7), F(1, 2), F(6, 7), F(1)):
        p = p_0 + (p_1 - p_0) * fraction
        ratio = (p * p + p_0 * p_1) / (l_value * p)
        assert tan_b < ratio < 1 / tan_a
print("PASS: the two-slot separating score remains positive in exact one-slot failure examples.")


def odd_filter(p, order):
    return p * sum(F(comb(2 * j, j), 4 ** j) * (1 - p * p) ** j
                   for j in range(order + 1))


checked = 0
for p, order in product((F(1, 9), F(1, 4), F(1, 2), F(4, 5), F(1)), range(20)):
    value = odd_filter(p, order)
    assert 0 <= 1 - value <= (1 - p * p) ** (order + 1)
    checked += 1

# An earlier determinant-reversing carrier law is corrected at sufficiently high odd order.
atoms = ((F(2, 3), F(1, 4), (F(7, 25), F(24, 25))),
         (F(1, 3), F(1), (F(7, 25), F(-24, 25))))
mu = carrier_moment(atoms, 0)
nu = carrier_moment(atoms, 1)
assert sum(x * y for x, y in zip(mu, nu)) < 0
filtered = tuple(sum(w * odd_filter(p, 30) * v[j] for w, p, v in atoms) for j in range(2))
assert (1 - F(1, 16)) ** 31 < F(7, 25)
assert sum(x * y for x, y in zip(mu, filtered)) > 0
print(f"PASS: {checked} exact odd-filter bounds and restoration of a reversed determinant.")


def three_slot_bracket(root_ratio):
    def polynomial(x):
        return root_ratio * x ** 4 + 2 * x ** 3 - 2 * root_ratio ** 2 * x - root_ratio

    lower, upper = F(1), root_ratio
    for _ in range(45):
        middle = (lower + upper) / 2
        if polynomial(middle) < 0:
            lower = middle
        else:
            upper = middle
    assert polynomial(lower) < 0 <= polynomial(upper)
    return lower, upper


for root_ratio in (F(3, 2), F(2), F(3), F(5)):
    lo, hi = three_slot_bracket(root_ratio)
    lower_k = (root_ratio / hi ** 2) ** 2
    upper_k = (root_ratio / lo ** 2) ** 2
    k_two = (root_ratio + 1 / root_ratio) / 2
    assert 1 < lower_k <= upper_k < k_two
    assert upper_k - lower_k < F(1, 10 ** 10)
    assert 0 < lo ** 2 / (1 + 2 * root_ratio * lo)
    assert hi ** 2 / (1 + 2 * root_ratio * hi) < F(1, 3)
print("PASS: four exact rational brackets certify the three-slot alternation threshold.")


binomial_cases = 0
p_0, p_1, s = F(1, 16), F(1), F(1, 4)
q = (p_1 - s) / (p_1 + s)
for n, p in product(range(1, 10), (p_0, F(1, 5), s, F(4, 5), p_1)):
    coefficients = [comb(n, r) * s ** (n - r) for r in range(n + 1)]
    probabilities = [coefficient / (s + 1) ** n for coefficient in coefficients]
    assert sum(probabilities) == 1 and min(probabilities) > 0
    even = sum(coefficients[r] * p ** r for r in range(0, n + 1, 2))
    odd = sum(coefficients[r] * p ** r for r in range(1, n + 1, 2))
    assert even + odd == (s + p) ** n
    assert even - odd == (s - p) ** n
    assert abs(even - odd) <= q ** n * (even + odd)
    binomial_cases += 1

atom_phase = (F(3, 5), F(4, 5))
module_count = 3
coefficients = [comb(module_count, r) * s ** (module_count - r)
                for r in range(module_count + 1)]
mu_even, mu_odd = ([F(0), F(0)] for _ in range(2))
program_moments = [F(0), F(0)]
calibration_moments = [F(0), F(0)]
for r, coefficient in enumerate(coefficients):
    moment = carrier_moment(atoms, r)
    parity = r % 2
    weighted_mean = mu_odd if parity else mu_even
    for component in range(2):
        weighted_mean[component] += coefficient * moment[component]
    for central_sign in (-1, 1):
        law = joint_probabilities(atom_phase, moment, r, central_sign)
        for index, weight in enumerate((0, 1, 0, -1)):
            for sign in (-1, 1):
                probability = (coefficient / (1 + s) ** module_count
                               * law[2 * index + int(sign == 1)] / 2)
                score = (-1) ** (r // 2 + parity) * central_sign * sign
                program_moments[parity] += probability * score
                calibration_moments[parity] += probability * score * weight
normalizer = 2 * (1 + s) ** module_count
assert tuple(program_moments) == (
    (mu_even[0] * atom_phase[0] - mu_even[1] * atom_phase[1]) / normalizer,
    (mu_odd[0] * atom_phase[1] + mu_odd[1] * atom_phase[0]) / normalizer,
)
assert tuple(calibration_moments) == (mu_even[0] / normalizer, mu_odd[1] / normalizer)
assert sum(a * b for a, b in zip(mu_even, mu_odd)) > 0
print(f"PASS: {binomial_cases} exact binomial balances and the bounded-score joint means.")
