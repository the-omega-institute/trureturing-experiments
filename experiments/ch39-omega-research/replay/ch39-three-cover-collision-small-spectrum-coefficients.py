"""Replay the mass-weighted graphs and the normalized collar resistance."""

from fractions import Fraction
from itertools import product
from math import acos, isclose, pi, sqrt

SHEETS = range(3)


def collision_graph(a, b):
    # The unbranched elliptic-side components are the orbits of the shifts.
    shifts = {(a * i + b * j) % 3 for i, j in product(SHEETS, repeat=2)}
    orbits = []
    for sheet in SHEETS:
        orbit = {(sheet + shift) % 3 for shift in shifts}
        if sheet == min(orbit):
            orbits.append(orbit)
    assert sorted(sheet for orbit in orbits for sheet in orbit) == list(SHEETS)

    # Lift the twice-punctured disk, then fill both fully ramified punctures.
    branch_indices = (1, 2)
    assert sum(branch_indices) % 3 == 0
    tail_euler = 3 * (1 - len(branch_indices))
    for shift in branch_indices:
        assert len({(shift * i) % 3 for i in SHEETS}) == 3
        tail_euler += 1

    # Each elliptic-side orbit covers a one-holed torus of Euler number -1.
    eulers = (tail_euler, *(-len(orbit) for orbit in orbits))
    edges = [
        (0, next(vertex for vertex, orbit in enumerate(orbits, 1) if sheet in orbit))
        for sheet in SHEETS
    ]
    assert sum(eulers) == -4
    return tuple(-euler for euler in eulers), edges


def graph_laplacian(edges, values):
    result = [0] * len(values)
    for left, right in edges:
        difference = values[left] - values[right]
        result[left] += difference
        result[right] -= difference
    return tuple(result)


def check_basis(masses, edges, basis):
    assert len(basis) == len(masses)
    for index, (rho, vector) in enumerate(basis):
        mass_vector = tuple(mass * value for mass, value in zip(masses, vector))
        assert graph_laplacian(edges, vector) == tuple(rho * value for value in mass_vector)
        assert sum(weighted * value for weighted, value in zip(mass_vector, vector)) > 0
        for _, previous in basis[:index]:
            assert sum(weighted * value for weighted, value in zip(mass_vector, previous)) == 0


def check_graphs():
    star_count = 0
    parallel_count = 0
    for a, b in product(SHEETS, repeat=2):
        masses, edges = collision_graph(a, b)
        if (a, b) == (0, 0):
            assert masses == (1, 1, 1, 1)
            assert edges == [(0, 1), (0, 2), (0, 3)]
            basis = (
                (0, (1, 1, 1, 1)),
                (1, (0, 1, -1, 0)),
                (1, (0, 1, 1, -2)),
                (4, (-3, 1, 1, 1)),
            )
            star_count += 1
        else:
            assert masses == (1, 3)
            assert edges == [(0, 1)] * 3
            basis = ((0, (1, 1)), (4, (-3, 1)))
            parallel_count += 1
        check_basis(masses, edges, basis)
        coefficients = ", ".join(f"({Fraction(rho, 2)})/pi^2" for rho, _ in basis[1:])
        print(f"T=({a},{b}) area/(2pi)={masses} positive limits=[{coefficients}]")
    assert (star_count, parallel_count) == (1, 8)


def collar_resistance_quadrature(ratio):
    # For u = tanh(r/2), ell * R is 4 times the integral of 1/(1+u^2)
    # from zero to tanh(w/2). Composite Simpson quadrature checks the formula.
    panels = 512
    end = sqrt((1 - ratio) / (1 + ratio))
    step = end / panels
    total = 1 + 1 / (1 + end * end)
    for index in range(1, panels):
        u = index * step
        weight = 4 if index % 2 else 2
        total += weight / (1 + u * u)
    return 4 * step * total / 3


def check_collar():
    previous = 0
    for ratio in (0.5, 0.1, 0.01, 0.0001, 0.000001):
        formula = 2 * acos(ratio)
        measured = collar_resistance_quadrature(ratio)
        assert isclose(formula, measured, rel_tol=0, abs_tol=1e-10)
        assert previous < formula < pi
        previous = formula
        print(f"ell/eta={ratio:g} ell*R={formula:.12f}")
    assert 0 < pi - previous < 3e-6


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the replay checks are enabled.")
    check_graphs()
    check_collar()
