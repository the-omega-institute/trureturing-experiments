"""Exact path fringes from a clock with rational phases and energy populations."""

from fractions import Fraction as F
from itertools import combinations


def multiply(a, b):
    x, y = a
    u, v = b
    return x*u - y*v, x*v + y*u


def squared_norm(z):
    return z[0]**2 + z[1]**2


def clock_rows(steps, count):
    """One row per equally spaced proper time, one column per clock energy."""
    rows = [[(1, 0)] * len(steps)]
    assert all(squared_norm(z) == 1 for z in steps)
    for _ in range(1, count):
        rows.append([multiply(z, step) for z, step in zip(rows[-1], steps)])
    return rows


def measured_coherence(rows, weights, i, j):
    # Project the equal-weight path state onto (|i> + exp(-i phi)|j>)/sqrt(2).
    # Summing the output probabilities over unobserved energies traces out the clock.
    ports = []
    for phase in ((1, 0), (0, 1), (-1, 0), (0, -1)):
        probability = F(0)
        for left, right, weight in zip(rows[i], rows[j], weights):
            phased = multiply(phase, right)
            probability += weight * squared_norm((left[0]+phased[0], left[1]+phased[1]))
        ports.append(probability / (2 * len(rows)))
    baseline = ports[0] + ports[2]
    assert baseline == ports[1] + ports[3] == F(2, len(rows))
    return (ports[0] - ports[2]) / baseline, (ports[1] - ports[3]) / baseline


def main():
    rows = clock_rows([(1, 0), (F(3, 5), -F(4, 5))], 3)
    weights = [F(1, 2), F(1, 2)]
    g01, g12, g20 = [measured_coherence(rows, weights, i, j)
                     for i, j in ((0, 1), (1, 2), (2, 0))]
    squares = tuple(map(squared_norm, (g01, g12, g20)))
    assert squares == (F(4, 5), F(4, 5), F(9, 25))
    loop = multiply(multiply(g01, g12), g20)
    determinant = 1 - sum(squares) + 2 * loop[0]
    assert determinant == 0
    print("Three paths: V01^2=%s, V12^2=%s, V20^2=%s, det(G)=%s" % (*squares, determinant))

    # Four occupied paths in an eight-slot register. A four-energy clock
    # saturates the support bound; the step phases are fourth roots of unity.
    four_paths = clock_rows([(1, 0), (0, -1), (-1, 0), (0, 1)], 4)
    for eta in (F(0), F(1, 2), F(1)):
        populations = [1 - eta + eta/4] + [eta/4] * 3
        assert sum(populations) == 1
        for i, j in combinations(range(4), 2):
            assert measured_coherence(four_paths, populations, i, j) == (1-eta, 0)
        print(f"Four paths: eta={eta}, all six complex coherences={1-eta}")

    # Equal fringe magnitudes can hide a loop phase. Omit the unit step from
    # the four-root clock and redistribute its weight over the other energies.
    negative = clock_rows([(0, -1), (-1, 0), (0, 1)], 4)
    negative_weights = [F(1, 3)] * 3
    for i, j in combinations(range(4), 2):
        assert measured_coherence(negative, negative_weights, i, j) == (-F(1, 3), 0)
    cycle = [measured_coherence(negative, negative_weights, i, j)
             for i, j in ((0, 1), (1, 2), (2, 0))]
    assert multiply(multiply(cycle[0], cycle[1]), cycle[2]) == (-F(1, 27), 0)
    print("Four paths, three energies: all visibilities=1/3, loop product=-1/27")

    coincident = clock_rows([(1, 0), (1, 0)], 3)
    for i, j in combinations(range(3), 2):
        assert measured_coherence(coincident, weights, i, j) == (1, 0)


if __name__ == "__main__":
    main()
