"""Verify the integrated trace scaling and its radial pairing decay."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path


SOURCES = (
    'f3cb5e841f074bf3a56bbdd838e0e8690b0aab0958566c4c2963f960a5dae4f0',
    '43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2',
)


def require(condition, description):
    if not condition:
        raise ValueError(description)


def trace_from_physical_wick(t, z, dz, ddz):
    # After factoring out the common radiation normalization, f = Z/t².
    f_first = dz / t**2 - 2 * z / t**3
    f_second = ddz / t**2 - 4 * dz / t**3 + 6 * z / t**4
    return (t**4 * f_second + 2 * t**3 * f_first) / 2


def pairing_derivative(t, order):
    # G(r) = (1+i) exp(-r). Evaluate the half-line transform of r^order G.
    integral = (1 + 1j) * factorial(order) / (1 + 2j*t)**(order + 1)
    return ((-2j)**order * integral).real


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('vacuum_energy', type=Path)
    parser.add_argument('linear_stress', type=Path)
    args = parser.parse_args()
    for path, digest in zip((args.vacuum_energy, args.linear_stress), SOURCES):
        require(sha256(path.read_bytes()).hexdigest() == digest, f'pinned source: {path}')

    t, z, dz, ddz = Q(3, 2), Q(2, 7), Q(-8, 3), Q(1, 5)
    require(trace_from_physical_wick(t, z, dz, ddz) == (t*t*ddz - 2*t*dz + 2*z)/2,
            'two time derivatives in the rescaled trace')

    normal = 7 / 3
    for t in (16, 64, 256, 1024):
        tail, dz, ddz = (pairing_derivative(t, order) for order in range(3))
        for order, value in enumerate((tail, dz, ddz)):
            bound = abs(1 + 1j) * factorial(order) / (2 * t**(order + 1))
            require(abs(value) <= bound, f'half-line pairing decay, derivative {order}')
        scaled_trace = trace_from_physical_wick(t, normal + tail, dz, ddz)
        require(abs(scaled_trace - normal) <= 3 / t, 'rescaled positive normal limit')
        print(f't={t:4d}: rescaled trace {scaled_trace:.9f}, limit {normal:.9f}')


if __name__ == '__main__':
    main()
