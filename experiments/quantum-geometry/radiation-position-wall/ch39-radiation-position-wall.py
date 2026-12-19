"""Replay two clamped wall phase subsequences of a critical normal form.

Requires NumPy and SciPy. Use cubic Hermite elements to impose both homogeneous
wall values by omitting the endpoint value and derivative degrees of freedom.
"""

from math import ceil, pi

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def shape_functions(t, step):
    # The two slope coordinates are scaled by the common element width.
    value = np.array((1 - 3*t*t + 2*t**3, t - 2*t*t + t**3,
                      3*t*t - 2*t**3, -t*t + t**3))
    derivative = np.array((-6*t + 6*t*t, 1 - 4*t + 3*t*t,
                           6*t - 6*t*t, -2*t + 3*t*t)) / step
    second = np.array((-6 + 12*t, -4 + 6*t,
                       6 - 12*t, -2 + 6*t)) / step**2
    return value, derivative, second


def wall_observable(length, mesh):
    # P4 = -q^2 xi^2 - xi^4, free frequency 1.
    # Its Wick Hamiltonian is -D^4 - D q^2 D + q^2 + 4 D^2 - 1/2.
    cells = ceil(2 * length / mesh)
    step = 2 * length / cells
    left_ends = -length + step * np.arange(cells)
    local_form = np.zeros((cells, 4, 4), dtype=complex)
    local_source = np.zeros((cells, 4))
    nodes, weights = leggauss(8)
    for t, weight in zip((nodes + 1) / 2, weights * step / 2):
        value, derivative, second = shape_functions(t, step)
        q = left_ends + t * step
        position = q[:, None, None]**2
        local_form += weight * (
            -np.outer(second, second)
            + (4 - position) * np.outer(derivative, derivative)
            + (position - 0.5 - 1j) * np.outer(value, value)
        )
        # A compact source with two continuous derivatives.
        source = np.maximum(1 - q*q, 0)**3
        local_source += weight * source[:, None] * value

    dofs = 2 * np.arange(cells)[:, None] + np.arange(4)
    rows = np.broadcast_to(dofs[:, :, None], local_form.shape)
    cols = np.broadcast_to(dofs[:, None, :], local_form.shape)
    size = 2 * (cells + 1)
    assembled = coo_matrix((local_form.ravel(), (rows.ravel(), cols.ravel())), shape=(size, size))
    matrix = assembled.tocsc()[2:-2, 2:-2]
    source = np.bincount(dofs.ravel(), weights=local_source.ravel(), minlength=size)[2:-2]
    return np.vdot(source, spsolve(matrix, source))


def main():
    for j in (2, 3, 5, 8, 12):
        entries = []
        for phase, offset in (("+1", 0), ("-1", pi / 2)):
            length = j * pi + offset
            baseline = wall_observable(length, 0.025)
            refined = wall_observable(length, 0.0125)
            entries.append(refined)
            print(f"L={length:8.3f} phase={phase} value={refined:.9f} "
                  f"mesh delta={abs(baseline - refined):.2e}")
        print(f"phase separation at j={j}: {abs(entries[0] - entries[1]):.6f}")


if __name__ == "__main__":
    main()
