"""Replay time averaging of the actual standing-mode Wick occupation sections."""

from argparse import ArgumentParser
from math import sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.polynomial import polymul, polypow, polyroots
from scipy.linalg import solve_banded


OMEGA = 1 / sqrt(3)
ROWS = -np.array(((0, 46656, 149202, -35640),
                  (0, 0, 99792, 16632),
                  (0, -75168, -3240, -2160),
                  (0, -6912, -1728, 48),
                  (2592, -288, 144, 16))) / (16 * 93312)
SHIFTS = 2 - np.arange(5)


def wick_coefficients(t):
    """N_wave=1 and positive overall quartic factor K=1/2."""
    b = 1 / (OMEGA * t)
    # A and W in the annihilation and creation variables, respectively.
    a = np.array([-2*b-1j, -2*b+1j]) / sqrt(2)
    w = 3 * np.array([b+1j, b-1j]) / sqrt(2)
    x = t*t
    raw = ROWS @ np.array([1, x, x*x, x*x*x])
    # The coefficient of the l-th power of the creation variable.
    coefficients = sum(raw[l] * polymul(polypow(a, 4-l), polypow(w, l))
                       for l in range(5))
    assert np.max(np.abs(coefficients - coefficients[::-1].conj())) < 1e-12
    return coefficients


def roots(coefficients):
    characteristic_roots = polyroots(coefficients[::-1])
    unit = [r for r in characteristic_roots if abs(abs(r)-1) < 1e-7]
    assert len(unit) == 2

    def velocity(r):
        return (1j * sum(SHIFTS * coefficients * r**SHIFTS)).real

    outgoing = max(unit, key=velocity)
    incoming = min(unit, key=velocity)
    assert velocity(outgoing) > 0 > velocity(incoming)
    decaying = min(characteristic_roots, key=abs)
    assert abs(decaying) < 1
    return outgoing, decaying


def outgoing_extrapolation(coefficients, parity, cutoff):
    """Use the outgoing and evanescent leading asymptotic branches."""
    outgoing, decaying = roots(coefficients)
    offsets = np.array([sum([4-2*l-j for j in range(4-l)] +
                            [-l+j for j in range(1, l+1)]) for l in range(5)])
    alpha = 4 * coefficients
    beta = coefficients * (offsets + 4*parity)
    beta[2] += 2 * OMEGA

    def branch(root):
        exponent = -sum(beta * root**SHIFTS) / sum(SHIFTS * alpha * root**SHIFTS)
        return np.array([root**j * ((cutoff+j)/cutoff)**exponent
                         for j in (-1, 0, 1, 2)])

    basis = np.array([branch(outgoing), branch(decaying)]).T
    # Map the last two retained entries to the first two omitted entries.
    return np.linalg.solve(basis[:2].T, basis[2:].T).T


def vacuum_resolvent(t, cutoff, parity, z, absorbing=False):
    coefficients = wick_coefficients(t)
    size = cutoff + 1
    n = 2 * np.arange(size, dtype=float) + parity
    bands = np.zeros((5, size), complex)
    boundary_entries = []
    if absorbing:
        extrapolation = outgoing_extrapolation(coefficients, parity, cutoff)
    for l, shift in enumerate(SHIFTS):
        # Input occupation n+2*shift, followed by 4-l annihilations and l creations.
        source = n + 2*shift
        intermediate = source - (4-l)
        factor = np.ones(size)
        for j in range(4-l):
            factor *= np.maximum(source-j, 0)
        for j in range(1, l+1):
            factor *= np.maximum(intermediate+j, 0)
        entries = coefficients[l] * np.sqrt(factor)
        if shift >= 0:
            bands[2-shift, shift:] = entries[:size-shift]
        else:
            bands[2-shift, :size+shift] = entries[-shift:]
        if absorbing and shift > 0:
            for row in range(size-shift, size):
                column = row + shift
                for index, weight in zip((size-2, size-1), extrapolation[column-size]):
                    boundary_entries.append((2+row-index, index, entries[row]*weight))
    for band, index, value in boundary_entries:
        bands[band, index] += value
    bands[2] += OMEGA * (n + .5) - z
    source = np.zeros(size, complex)
    source[0] = 1
    solution = solve_banded((2, 2), bands, source)
    return solution[0]


def averaged_resolvent(cutoff, parity, nodes, weights, absorbing=False):
    values = [vacuum_resolvent(.3335 + .001*x, cutoff, parity, 10j, absorbing)
              for x in nodes]
    return np.dot(weights, values) / 2


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--nodes', type=int, default=256,
                        help='Gauss-Legendre nodes (512 for quadrature refinement)')
    args = parser.parse_args()
    nodes, weights = leggauss(args.nodes)
    for parity in (0, 1):
        reference_small = averaged_resolvent(60000, parity, nodes, weights, True)
        reference = averaged_resolvent(100000, parity, nodes, weights, True)
        reference_change = abs(reference-reference_small)
        assert reference_change < 2e-5
        print(f'parity={parity}: outgoing average={reference}, reference change={reference_change:.3g}')
        errors = []
        for cutoff in (512, 2048, 8192, 32768, 65536):
            average = averaged_resolvent(cutoff, parity, nodes, weights)
            errors.append(abs(average-reference))
            print(f'  K={cutoff}: average={average}, error={errors[-1]:.3g}')
        assert errors[-1] < 2e-4 and errors[-1] < .06*errors[0]
    print('actual radiation occupation resolvent averaging replay passed')


if __name__ == '__main__':
    main()
