"""Orthogonal, finite-band inputs and complete exit counts for a local shell model."""

from cmath import exp, phase
from math import isclose, log, pi, sqrt

from null_shell_scattering import action, fringes_from_counts, mixed_derivative


BAND = (1.0, 5.0)
WIDTH = BAND[1] - BAND[0]
SPACING = 2 * pi / WIDTH
INPUTS = (0, 1)
EXITS = (2, 3)


def amplitude(index, exponent, panels=4096):
    """Composite Simpson integration of the normalized finite-band amplitude."""
    def sample(j):
        xi = BAND[0] + WIDTH * j / panels
        return exp(1j * (index * SPACING * xi - exponent * log(xi)))

    assert panels % 2 == 0
    odd = sum(sample(j) for j in range(1, panels, 2))
    even = sum(sample(j) for j in range(2, panels, 2))
    return (sample(0) + 4 * odd + 2 * even + sample(panels)) / (3 * panels)


def complete_grid(exponent, size=512):
    """All outgoing Fourier modes of a finite unitary midpoint discretization."""
    points = [BAND[0] + WIDTH * (j + 0.5) / size for j in range(size)]
    propagated = [exp(-1j * exponent * log(xi)) for xi in points]
    # A shifted input changes only the integer difference of the two mode indices.
    return {k: sum(v * exp(1j * k * SPACING * xi) for xi, v in zip(points, propagated)) / size
            for k in range(-1, size)}


def readout(exponent):
    rows = [[amplitude(y - x, exponent) for x in INPUTS] for y in EXITS]
    effects = [(abs(a)**2, abs(b)**2, a.conjugate() * b) for a, b in rows]
    losses = [1 - sum(row[i] for row in effects) for i in INPUTS]
    effects.append((*losses, -sum(row[2] for row in effects)))
    fringes = fringes_from_counts(effects)
    loop = phase(fringes[1] * fringes[0].conjugate())
    margin = losses[0] * losses[1] - abs(sum(fringes[:2]))**2
    assert margin >= 0

    grid = complete_grid(exponent)
    size = len(grid) - 1
    counts = [[], [], []]
    for offset in (0, pi / 2, pi, 3 * pi / 2):
        probs = [abs((grid[y] + exp(1j * offset) * grid[y - 1]) / sqrt(2))**2
                 for y in range(size)]
        assert isclose(sum(probs), 1, abs_tol=1e-12)
        for b, y in enumerate(EXITS):
            counts[b].append(probs[y])
        counts[2].append(sum(p for y, p in enumerate(probs) if y not in EXITS))
    for b, (c0, c1, c2, c3) in enumerate(counts):
        observed = ((c0 - c2) + 1j * (c3 - c1)) / 2
        assert abs(observed - fringes[b]) < 6e-5
    for i in INPUTS:
        missing = sum(abs(grid[y - i])**2 for y in range(size) if y not in EXITS)
        assert abs(missing - losses[i]) < 6e-5
    print(f"exponent {exponent:.1f}  exit 2 {effects[0][0]:.8f} {effects[0][1]:.8f}"
          f"  exit 3 {effects[1][0]:.8f} {effects[1][1]:.8f}"
          f"  complement {losses[0]:.8f} {losses[1]:.8f}")
    print(f"phase {loop:.8f} rad  |z2| {abs(fringes[0]):.8f}  |z3| {abs(fringes[1]):.8f}"
          f"  inclusive determinant margin {margin:.8f}")
    return loop, effects


def scaling():
    d0, u0 = 0.4, 0.6
    coefficient = 4 * d0 * u0
    differences = [y - x for x, y in ((0, 2), (0, 3), (1, 2), (1, 3))]
    limit = coefficient * log(differences[3] * differences[0] /
                              (differences[1] * differences[2]))
    for epsilon in (1e-3, 1e-4, 1e-5):
        def corner(x, y):
            return action(d0 - epsilon * x, u0 + epsilon * y)
        actual = corner(1, 3) + corner(0, 2) - corner(0, 3) - corner(1, 2)
        d, u = d0 - epsilon, u0 + 2 * epsilon
        derivative = -epsilon**2 * mixed_derivative(d, u)
        assert isclose(derivative, 4 * d * u, rel_tol=2e-10)
        assert abs(actual - limit) < 3 * epsilon
    print(f"classical action loop limit {limit:.8f}  last scaled loop {actual:.8f}")


if __name__ == "__main__":
    scaling()
    bare_phase, bare = readout(6.0)
    shifted_phase, shifted = readout(6.5)
    assert abs(phase(exp(1j * (shifted_phase - bare_phase)))) > 0.03
    assert abs(shifted[0][0] - bare[0][0]) > 0.01
