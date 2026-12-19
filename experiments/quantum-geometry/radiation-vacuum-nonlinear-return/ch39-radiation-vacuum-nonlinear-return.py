"""Replay the integrated free-field terms and a conformal pair coefficient."""

import argparse
from cmath import exp as complex_exp
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, fsum
from pathlib import Path


VACUUM = '43365ca38619fce1dc33727c96e34023aa82dcca4fdbc8b02e359502675dace2'


def require(condition, description):
    if not condition:
        raise ValueError(description)


def check_energy():
    t, field, velocity = Q(7, 2), Q(8, 3), Q(-11, 5)
    gradient = (Q(1, 2), Q(-2, 3), Q(3, 4))
    gradient_sq = sum(value**2 for value in gradient)
    from_stress = ((velocity - field / t)**2 + gradient_sq) / 2
    normal_energy = (velocity**2 + gradient_sq) / 2
    wick_square, wick_derivative = field**2, 2 * field * velocity
    require(from_stress == normal_energy - wick_derivative / (2*t) + wick_square / (2*t*t),
            'comoving integrated Wick terms')
    for momentum, norm in (((Q(1), Q(2), Q(2)), Q(3)),
                           ((Q(3, 5), Q(4, 5), Q(0)), Q(1))):
        opposite = tuple(-component for component in momentum)
        dot = sum(first * second for first, second in zip(momentum, opposite))
        require(-norm**2 - dot == 0, 'opposite momenta in the free pair energy')


def temporal_bump(t):
    g = (t-2) * (3-t)
    first_g = 5 - 2*t
    f = exp(-1/g)
    first_log = first_g / g**2
    second_log = -2/g**2 - 2*first_g**2/g**3
    return f, f*first_log, f*(first_log**2 + second_log)


def coefficient(steps):
    # Opposite spatial momenta with |p|=|k|=1/8 give a temporal sum of 1/4.
    frequency = 0.25
    initial_terms = []
    integrated_terms = []
    for j in range(steps):
        t = 2 + (j + 0.5) / steps
        f, first, second = temporal_bump(t)
        phase = complex_exp(-1j * frequency * t)
        initial_terms.append(phase * (second + 2*first/t))
        integrated_terms.append(phase * (-frequency**2 + 2j*frequency/t + 2/t**2) * f)
    sums = [complex(fsum(v.real for v in values), fsum(v.imag for v in values)) / steps
            for values in (initial_terms, integrated_terms)]
    return sums


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vacuum', type=Path)
    args = parser.parse_args()
    require(sha256(args.vacuum.read_bytes()).hexdigest() == VACUUM, 'pinned vacuum kernel')
    check_energy()
    rough, _ = coefficient(512)
    direct, by_parts = coefficient(1024)
    require(abs(direct - by_parts) < 1e-10, 'pair coefficient from the two integrals')
    require(abs(direct - rough) < 1e-10, 'pair coefficient under quadrature refinement')
    require(abs(direct) > 1e-4, 'nonzero compact pair coefficient')
    print(f'Pair derivative apart from the free normalization: {direct.real:+.9f}{direct.imag:+.9f}i')


if __name__ == '__main__':
    main()
