"""Replay the joint energy and trace variations on exact radiation."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


DIGESTS = (
    '88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62',
    '14bfa21ff41c8c75846302c7f9157130d84249f37ff48b4a1a2d341a9ea5cd05',
    'e349ad67e78af6e31b496d2002f7ac745272ba281497e57e9b0512c1d70d42f9',
    'a2b6b9fce28cb7149f3e5a65819c0f64e79862e3f2cb588b50c6893cf9909ed7',
)


def require(condition, label):
    if not condition:
        raise ValueError(label)


def product(left, right):
    result = defaultdict(Q)
    for first_power, first_coefficient in left.items():
        for second_power, second_coefficient in right.items():
            result[first_power + second_power] += first_coefficient * second_coefficient
    return dict(result)


def derivative(polynomial):
    return {power - 1: power * coefficient for power, coefficient in polynomial.items() if power}


def integral(polynomial, a, b):
    return sum(coefficient * (b**(power + 1) - a**(power + 1)) / (power + 1)
               for power, coefficient in polynomial.items())


def rows(a, b, slope, gamma, lag_constant):
    window = product({0: -a, 1: Q(1)}, {0: b, 1: Q(-1)})
    window = product(window, window)
    window = product(window, window)
    pulse = product(window, {5: Q(1)})
    first = derivative(pulse)
    varied_potential = derivative(first)
    for power, coefficient in first.items():
        varied_potential[power - 1] = varied_potential.get(power - 1, 0) + 2 * coefficient
    from_energy_work = integral(product(varied_potential, {0: slope / 2, -3: gamma}), a, b)
    from_cauchy_limit = integral(product(varied_potential, {0: 2 * lag_constant, -1: -2 * gamma}), a, b)
    from_energy_weight = integral(product(window, {3: slope, 0: 20 * gamma}), a, b)
    from_trace_weight = integral(product(window, {3: 4 * lag_constant, 2: -12 * gamma}), a, b)
    require(from_energy_work == from_energy_weight, 'energy first variation')
    require(from_cauchy_limit == from_trace_weight, 'trace first variation')
    return from_energy_weight, from_trace_weight


def interference_and_scaling():
    s_a, c_a, s_b, c_b = Q(3, 5), Q(4, 5), Q(5, 13), Q(12, 13)
    radius, a1, a2 = Q(5, 7), Q(4, 3), Q(-11, 6)
    sin_sum, sin_diff = s_a * c_b + c_a * s_b, s_a * c_b - c_a * s_b
    cos_sum, cos_diff = c_a * c_b - s_a * s_b, c_a * c_b + s_a * s_b
    direct = 2 * s_a / radius * (c_b * a1 + s_b * a2 / radius)
    factored = a1 * (sin_sum + sin_diff) / radius + a2 * (cos_diff - cos_sum) / radius**2
    require(direct == factored, 'mode interference')

    t, z, dz, ddz, outgoing = Q(7), Q(2, 3), Q(-1, 4), Q(11, 7), Q(19, 5)
    physical_wick_first = dz / t**2 - 2 * z / t**3
    physical_wick_second = ddz / t**2 - 4 * dz / t**3 + 6 * z / t**4
    scaled_trace = (t**4 * physical_wick_second + 2 * t**3 * physical_wick_first) / 2
    require(scaled_trace == (t**2 * ddz - 2 * t * dz + 2 * z) / 2, 'scaled trace')
    energy = outgoing - dz / (2 * t) + z / (2 * t**2)
    require(t**2 * (energy - outgoing) == (z - t * dz) / 2, 'scaled energy tail')


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ('background', 'linear_trace', 'vacuum_trace', 'exact_energy'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    for path, digest in zip(vars(args).values(), DIGESTS):
        require(sha256(path.read_bytes()).hexdigest() == digest, f'pinned input: {path}')

    interference_and_scaling()
    slope, gamma, lag_constant = Q(7, 3), Q(11, 5), Q(3, 4)
    energy1, trace1 = rows(Q(2), Q(3), slope, gamma, lag_constant)
    energy2, trace2 = rows(Q(4), Q(5), slope, gamma, lag_constant)
    determinant = energy1 * trace2 - energy2 * trace1
    require(determinant != 0, 'two independent transverse variations')
    print(f'Exact transverse determinant: {determinant}')


if __name__ == '__main__':
    main()
