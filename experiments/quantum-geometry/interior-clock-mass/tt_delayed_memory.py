"""Translated quadrupole writes and reads as a finite-memory dimension test."""
from fractions import Fraction
from math import comb, exp, factorial, pi, sin, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn

from tt_retarded_tidal import angular


STEPS = 32
LIGHT_TIME = 2*STEPS  # in units of one pulse width


def derivative_norm(order):
    # Integral of (f^(order))^2 for f=[4s(1-s)]^4 on [0,1].
    terms = [(4+j-order, 256*(-1)**j*comb(4, j)*factorial(4+j)//factorial(4+j-order))
             for j in range(5)]
    return sum(Fraction(a*b, i+j+1) for i, a in terms for j, b in terms)


def spectral_response(edge, order):
    # Composite Gauss integration resolves the two displaced angular endpoints.
    nodes, weights = leggauss(order)
    panels = 8*edge
    x = ((np.arange(panels)[:, None]+(nodes+1)/2)/8).ravel()
    dx = np.tile(weights/16, panels)
    spectrum = x**5*(384*spherical_jn(4, x/2)/(x/2)**4)**2*dx
    transfer = 2*spectrum*angular(x*LIGHT_TIME)
    indices = [0, STEPS-2, STEPS-1, STEPS, 2*STEPS-2]
    return spectrum.sum(), np.array([transfer @ np.sin(x*2*(n+1)) for n in indices])


def quantum_delay(arrival):
    # Reference level plus a ladder with a trace-preserving erasure at its last site.
    size = STEPS+1
    shift = np.zeros((size, size))
    shift[0, 0] = 1
    shift[np.arange(2, size), np.arange(1, size-1)] = 1
    erase = np.zeros_like(shift)
    erase[0, -1] = 1
    np.testing.assert_equal(shift.T @ shift+erase.T @ erase, np.eye(size))
    data = np.zeros((2*STEPS-1, 2, 2))
    for write, phase in enumerate((1., 1j)):
        states = []
        for sign in (1, -1):
            v = np.zeros(size, complex)
            v[:2] = np.array([1, sign*phase])/sqrt(2)
            states.append(np.outer(v, v.conj()))
        difference = states[0]-states[1]
        for n in range(len(data)):
            for read, axis in enumerate((1., 1j)):
                data[n, read, write] = arrival*(axis.conjugate()*difference[-1, 0]).real
            difference = shift @ difference @ shift.T+erase @ difference @ erase.T
    return data


def reversible_delay(arrival):
    # Track the two quadratures of a coherence under disjoint five- and seven-cycles.
    permutation = np.array([1, 2, 3, 4, 0, 6, 7, 8, 9, 10, 11, 5])
    unitary = np.eye(12)[:, permutation]
    np.testing.assert_equal(unitary.T @ unitary, np.eye(12))
    terminals = ((STEPS-1) % 5, 5+(STEPS-1) % 7)
    data = np.zeros((STEPS+35, 2, 2))
    for write, phase in enumerate((1., 1j)):
        difference = np.zeros((12, 12), complex)
        difference[5, 0], difference[0, 5] = phase, phase.conjugate()
        for n in range(len(data)):
            coherence = difference[terminals[1], terminals[0]]
            data[n, :, write] = arrival*np.array([coherence.real, coherence.imag])
            difference = unitary @ difference @ unitary.T
    return data


def main():
    number, phases = spectral_response(640, 22)
    coarse_number, coarse_phases = spectral_response(320, 18)
    # Time-domain overlap at alignment and rigorous lower bound using I5 <= pi ||f''|| ||f'''||.
    tau = Fraction(LIGHT_TIME)
    b = derivative_norm(2)-3*derivative_norm(1)/tau**2+3*derivative_norm(0)/tau**4
    aligned = float(5*pi*b/(2*tau))
    kappa = aligned/number
    analytic_lower = aligned/(pi*sqrt(derivative_norm(2)*derivative_norm(3)))
    assert kappa > analytic_lower > 0
    np.testing.assert_allclose(phases, [0, 0, aligned, 0, 0], atol=3e-7, rtol=0)
    np.testing.assert_allclose(coarse_phases, phases, atol=5e-7, rtol=0)
    assert abs(number-coarse_number)/number < 5e-7
    peak = exp(-.5)*sin(kappa)  # one write number and one read number, on each signed trial
    data = quantum_delay(peak)
    expected = np.zeros_like(data)
    expected[STEPS-1] = np.eye(2)*peak
    np.testing.assert_allclose(data, expected, atol=1e-16)
    cyclic = reversible_delay(peak)
    np.testing.assert_allclose(cyclic[:len(data)], data, atol=1e-16)
    np.testing.assert_allclose(cyclic[2*STEPS-1:-1], 0, atol=1e-16)
    np.testing.assert_allclose(cyclic[-1], expected[STEPS-1], atol=1e-16)
    hankel = np.block([[data[i+j] for j in range(STEPS)] for i in range(STEPS)])
    singular = np.linalg.svd(hankel, compute_uv=False)
    np.testing.assert_allclose(singular, peak, rtol=1e-13)
    print(f"I5 {number:.7f}; phase / sqrt(N_A N_B) {kappa:.9f}, analytic lower {analytic_lower:.9f}")
    print(f"five causal-measurement phase ratios {phases/number}")
    print(f"probability-difference peak {peak:.9f}, singular values [{singular.min():.9f}, {singular.max():.9f}]")
    print(f"64 dimensions required in the traceless space; ideal entrywise tolerance {peak/64:.9e}")
    print(f"explicit {STEPS+1}-level CPTP memory reproduces {len(data)} translated settings")
    print(f"12-level reversible memory reproduces the settings and recurs at n={len(cyclic)-1}")


if __name__ == "__main__":
    main()
