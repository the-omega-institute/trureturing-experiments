"""Trace-scalar and Einstein endpoint readouts with common Newtonian calibration."""
from itertools import product
from math import factorial

import numpy as np
from numpy.polynomial.legendre import leggauss

from tt_five_quadrupoles import basis, direct_pt, transfer

# Entries are six times the coefficients of 1, mu^2, mu^4.
SCALAR_WEIGHTS = ((1, -6, 9), (0, 6, -6), (1.5, -3, 1.5))


def scalar(m, y):
    coeff = SCALAR_WEIGHTS[m]
    derivatives = [sum(a * factorial(2 * j) / factorial(2 * j - k)
                       for j, a in enumerate(coeff) if 2 * j >= k) / 6 for k in range(5)]
    return 1.25 * np.exp(1j * y) / y * sum(a * (1j / y) ** k for k, a in enumerate(derivatives))


def fourth_stencil(e, f, y, step):
    # Approximate (e:grad grad)(f:grad grad) of the outgoing Helmholtz potential.
    ev, axes = np.linalg.eigh(e)
    fv, directions = np.linalg.eigh(f)
    result = 0j
    center = np.array([0, 0, y])
    diff = ((-1, 1), (0, -2), (1, 1))
    for i, j in product(range(3), repeat=2):
        for (a, ca), (b, cb) in product(diff, repeat=2):
            r = np.linalg.norm(center + step * (a * axes[:, i] + b * directions[:, j]))
            result += ev[i] * fv[j] * ca * cb * np.exp(1j * r) / r
    return 1.25 * result / step ** 4


def independent_checks():
    mu, w = leggauss(32)
    phi = 2 * np.pi * np.arange(16) / 16
    radial = np.sqrt(1 - mu ** 2)[:, None]
    n = np.stack(np.broadcast_arrays(radial * np.cos(phi), radial * np.sin(phi), mu[:, None]), axis=-1)
    sectors = [basis()[i] for i in (0, 1, 3)]
    largest = 0
    for i, e in enumerate(sectors):
        for j, f in enumerate(sectors):
            sky = np.sum((n @ e) * n, axis=-1) * np.sum((n @ f) * n, axis=-1)
            number = (5 / 8) * w @ sky.mean(axis=1)
            assert abs(number - (1 / 6 if i == j else 0)) < 3e-15
            for y in (0.8, 1.25, 3):
                expected = scalar(i, y) if i == j else 0j
                direct = (4 * fourth_stencil(e, f, y, .012) - fourth_stencil(e, f, y, .024)) / 3
                error = abs(direct - expected) / max(1, abs(expected))
                largest = max(largest, error)
                covariance = (5 / 8) * (w * np.cos(y * mu)) @ sky.mean(axis=1)
                assert abs(covariance - expected.imag) < 2e-13
    assert largest < 3e-5
    print(f"Cartesian scalar retarded stencil: max normalized error {largest:.3g}")


def local_score(na, nb, cross, rotation):
    bits = list(product((0, 1), repeat=2))
    rho = np.empty((4, 4), dtype=complex)
    for i, (a, b) in enumerate(bits):
        for j, (r, s) in enumerate(bits):
            da, db = a-r, b-s
            loss = na * da**2 + nb * db**2 + 2 * cross.imag * da * db
            phase = cross.real * (a*b-r*s) - rotation * (da+db)/2
            rho[i, j] = np.exp(-loss/2 + 1j * phase) / 4
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    return np.trace(rho @ (np.kron(x, x) + np.kron(y, z))).real


def readout(n=0.2, gain=1):
    x, w = leggauss(64)
    y = 1 + .01 * x
    p = w * np.cos(np.pi * x / 2) ** 2
    p /= p.sum()
    factors = np.array([-3 * np.ones_like(y), -3 * np.ones_like(y), 6 - (gain * y) ** 2]) / 11
    nb = n * (p @ ((6 + (6 - (gain * y) ** 2) ** 2 / 5) / 11))
    tensor = sum(factors[j] * transfer(j, y) for j in range(3))
    scalar_signal = sum(factors[j] * scalar(j, y) for j in range(3))
    if gain == 1:
        assert max(abs(scalar_signal)) < 9e-14
        expected = (1.25 / 11) * np.exp(1j * y) / y * (
            18 - 2 * y ** 2 - 42 / y ** 2 + 1j * (42 / y - 4 * y))
        np.testing.assert_allclose(tensor, expected, atol=2e-14)
    else:
        np.testing.assert_allclose(scalar_signal, -(gain ** 2 - 1) * y ** 2 * scalar(2, y) / 11, atol=2e-14)
    tensor_cross = n * (p @ tensor)
    scalar_cross = n * (p @ scalar_signal)
    tensor_pt = direct_pt(n, nb, tensor_cross.imag, tensor_cross.real)[0]
    scalar_pt = direct_pt(n, nb, scalar_cross.imag, scalar_cross.real)[0]
    assert tensor_pt < -0.1 and scalar_pt > 0
    rotation = -1.046070  # Same prespecified local analysis frame for both models.
    scores = [local_score(n, nb, cross, rotation) for cross in (tensor_cross, scalar_cross)]
    assert scores[0] > 1.26 and abs(scores[1]) < 1
    if gain == 1:
        print(f"two-setting score: tensor {scores[0]:.9f}, scalar plus local baths {scores[1]:.9f}")
        print(f"tensor fraction for weak-drive entanglement: {np.sqrt(n*nb)/abs(tensor_cross):.7f}")
    print(f"delay scale={gain:.2f}, N_B={nb:.9f}, tensor phase={tensor_cross.real:.9f}, "
          f"tensor covariance={tensor_cross.imag:.9f}, PT: tensor {tensor_pt:.9f}, scalar {scalar_pt:.9f}")


if __name__ == '__main__':
    independent_checks()
    for gain in (.99, 1, 1.01):
        readout(gain=gain)
