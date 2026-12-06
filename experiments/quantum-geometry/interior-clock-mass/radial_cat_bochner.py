"""Four clock fringes after a radial herald. Run with NumPy and SciPy."""

import math

import numpy as np
from scipy.optimize import brentq


G = A = 0.5
TURN = 2 * math.pi
D = math.sqrt(3)
SETTINGS = np.array([D, 1j * D, D * (1 + 1j), D * (1 - 1j)])
WEIGHTS = np.array([1, 1, 0.5, 0.5])
OVERLAP = math.exp(-2 * A**2)


def characteristic(z, parity, transmission=1.0):
    """Symmetric characteristic function after mixing with vacuum."""
    scaled = math.sqrt(transmission) * z
    return np.exp(-abs(z)**2 / 2) * (
        np.cos(2 * A * scaled.imag) + parity * OVERLAP * np.cosh(2 * A * scaled.real)
    ) / (1 + parity * OVERLAP)


def witness(values):
    return 1 + WEIGHTS @ np.real(values)


def coherent(alpha, size):
    state = np.empty(size, complex)
    state[0] = math.exp(-abs(alpha)**2 / 2)
    for n in range(1, size):
        state[n] = state[n - 1] * alpha / math.sqrt(n)
    return state


def fock_replay(size):
    levels = np.arange(size)
    lower = np.diag(np.sqrt(levels[1:]), 1)
    energies, modes = np.linalg.eigh(np.diag(levels) + G * (lower + lower.T))

    def loaded(t):
        return (modes * np.exp(-1j * t * energies)) @ modes.T

    def free(t):
        return np.diag(np.exp(-1j * t * levels))

    vacuum = coherent(0, size)
    initial = free(math.pi / 3) @ loaded(math.pi / 3) @ vacuum
    unchanged = free(math.pi) @ initial
    shifted = np.exp(-1j * math.pi * G**2) * loaded(math.pi) @ initial
    odd = (unchanged - shifted) / 2
    even = (unchanged + shifted) / 2
    herald = np.vdot(odd, odd).real
    odd /= math.sqrt(herald)
    even /= math.sqrt(1 - herald)
    np.testing.assert_allclose(herald, (1 - OVERLAP) / 2, atol=2e-12)
    probe_amplitude = 0.21 + 0.37j
    probe = coherent(probe_amplitude, size)
    measured = []
    for z in SETTINGS:
        cycles = math.ceil(abs(z) / (4 * G))
        theta = 2 * math.asin(abs(z) / (4 * G * cycles))
        wait = (np.angle(z) + math.pi / 2 - theta / 2) % TURN
        left = loaded(TURN - theta) @ free(theta)
        right = free(TURN - theta) @ loaded(theta)
        left = np.linalg.matrix_power(left, cycles) @ free(wait)
        right = np.linalg.matrix_power(right, cycles) @ free(wait)
        relative = left.conj().T @ right
        reference = np.vdot(vacuum, relative @ vacuum)
        relative *= reference.conjugate() / abs(reference)
        values = np.array([np.vdot(v, relative @ v) for v in (odd, even, vacuum, probe)])
        gaussian = math.exp(-abs(z)**2 / 2)
        expected = [characteristic(z, -1), characteristic(z, 1), gaussian,
                    gaussian * np.exp(2j * (z * probe_amplitude.conjugate()).imag)]
        np.testing.assert_allclose(values, expected, atol=3e-11, rtol=0)
        measured.append(values)
    stats = [witness(col) for col in np.array(measured).T]
    print(f"cutoff={size}  herald={herald:.10f}  odd/even/vacuum W={stats[:3]}")
    return herald, *stats[:3]


if __name__ == "__main__":
    fock_replay(36)
    herald, odd, even, vacuum = fock_replay(54)
    ignored = herald * odd + (1 - herald) * even
    crossing = brentq(lambda t: witness(characteristic(SETTINGS, -1, t)), 0, 1)
    purity = even / (even - odd)
    n = math.ceil(5 * math.log(100) / odd**2)
    print("odd Re chi", np.round(characteristic(SETTINGS, -1), 10))
    print(f"unsorted W={ignored:.9f}  vacuum-loss crossing={crossing:.9f}")
    print(f"minimum Ramsey contrast={1/(1-odd):.9f}  minimum true fraction among flags={purity:.9f}")
    print(f"one-sided 99% width <= |ideal W| with {n} accepted trials per setting")
    assert odd < -0.11439 < 0 < min(even, ignored, vacuum)
