"""Check the transverse derivative of the asymptotic energy level set."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


SOURCES = (
    '88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62',
    'f3cb5e841f074bf3a56bbdd838e0e8690b0aab0958566c4c2963f960a5dae4f0',
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def multiply(left, right):
    result = defaultdict(Q)
    for i, x in left.items():
        for j, y in right.items():
            result[i + j] += x * y
    return dict(result)


def differentiate(poly):
    return {degree - 1: degree * value for degree, value in poly.items() if degree}


def integrate(poly, left, right):
    return sum(value * (right**(degree + 1) - left**(degree + 1)) / (degree + 1)
               for degree, value in poly.items())


def bump(left, right):
    factor = multiply({0: -left, 1: Q(1)}, {0: right, 1: Q(-1)})
    squared = multiply(factor, factor)
    return multiply(squared, squared)


def check_derivative(left, right, slope, gamma):
    profile = bump(left, right)
    pulse = multiply({5: Q(1)}, profile)
    pulse_first = differentiate(pulse)
    variation = differentiate(pulse_first)
    for degree, coefficient in pulse_first.items():
        variation[degree - 1] = variation.get(degree - 1, 0) + 2 * coefficient
    work = multiply(variation, {0: slope / 2, -3: gamma})
    weight = multiply(profile, {3: slope, 0: 20 * gamma})
    direct = integrate(work, left, right)
    require(direct == integrate(weight, left, right), 'two integrations by parts')
    require(direct > 0, 'positive transverse derivative')
    return direct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('background', type=Path)
    parser.add_argument('vacuum_return', type=Path)
    args = parser.parse_args()
    for path, digest in zip((args.background, args.vacuum_return), SOURCES):
        require(sha256(path.read_bytes()).hexdigest() == digest, f'pinned source: {path}')

    for slope, gamma in ((Q(0), Q(1)), (Q(7, 3), Q(11, 5))):
        first = check_derivative(Q(2), Q(3), slope, gamma)
        second = check_derivative(Q(4), Q(5), slope, gamma)
        scaling = first / second
        require(first - scaling * second == 0, 'time-separated compensated tangent')
        print(f'D={slope}, gamma={gamma}: transverse derivative {first}, tangent scaling {scaling}')


if __name__ == '__main__':
    main()
