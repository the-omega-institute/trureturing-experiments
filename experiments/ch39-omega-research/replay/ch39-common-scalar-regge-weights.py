"""Exact checks for the scalar stiffness, Voronoi conductance and dispersion."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from json import dumps
from math import factorial, isqrt


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def determinant(matrix):
    return sum(
        (-1) ** sum(i > j for i, j in combinations(order, 2))
        * product_entries(matrix[row][col] for row, col in enumerate(order))
        for order in permutations(range(len(matrix)))
    )


def product_entries(entries):
    result = 1
    for entry in entries:
        result *= entry
    return result


def p1_assembly():
    """Assemble the row at the origin in the four chain coordinates."""
    basis = [tuple(int(j == i) for j in range(5)) for i in range(5)]
    stiffness = Counter()
    mass = Counter()
    for order in permutations(range(4)):
        cycle = (4, *order, 4)
        gradients = [
            tuple(a - b for a, b in zip(basis[i], basis[j]))
            for i, j in zip(cycle, cycle[1:])
        ]
        vertices = [
            tuple(int(i in order[:j]) for i in range(4)) for j in range(5)
        ]
        for row, start in enumerate(vertices):
            for col, end in enumerate(vertices):
                gram = dot(gradients[row], gradients[col])
                assert gram == (2 if row == col else -int((row - col) % 5 in (1, 4)))
                step = tuple(b - a for a, b in zip(start, end))
                stiffness[step] += Q(gram, factorial(4))
                mass[step] += Q(1 + (row == col), 30 * factorial(4))
    assert stiffness[(0,) * 4] == 10
    assert mass[(0,) * 4] == Q(1, 3)
    assert sum(stiffness.values()) == 0 and sum(mass.values()) == 1
    assert len(stiffness) == 31
    for step in stiffness.keys() - {(0,) * 4}:
        short = sum(map(abs, step)) in (1, 4)
        assert stiffness[step] == -int(short)
        assert mass[step] == Q(1, 30 if short else 60)
    return [-stiffness[(1, 0, 0, 0)], -stiffness[(1, 1, 0, 0)]]


def permutohedron_volume_factor(size):
    """Volume divided by sqrt(size), by all minors in the integral root basis."""
    roots = [
        tuple(int(row == i) - int(row == j) for row in range(size - 1))
        for i, j in combinations(range(size), 2)
    ]
    return sum(abs(determinant(rows)) for rows in combinations(roots, size - 1))


def voronoi_geometry():
    gram = [[Q(int(i == j)) - Q(1, 5) for j in range(4)] for i in range(4)]
    assert determinant(gram) == Q(1, 5)
    cuts = [subset for k in range(1, 5) for subset in combinations(range(5), k)]
    bounds = {s: Q(len(s) * (5 - len(s)), 10) for s in cuts}
    centers = list(permutations(Q(i, 5) for i in (2, 1, 0, -1, -2)))
    facet_vertices = Counter()
    for center in centers:
        order = sorted(range(5), key=center.__getitem__, reverse=True)
        active = {tuple(sorted(order[:k])) for k in range(1, 5)}
        assert all(sum(center[i] for i in s) <= bounds[s] for s in cuts)
        assert {s for s in cuts if sum(center[i] for i in s) == bounds[s]} == active
        facet_vertices.update(active)
    for s in cuts:
        k = len(s)
        assert facet_vertices[s] == factorial(k) * factorial(5 - k)

    # Conductance in units a²/sqrt(5), after cancellation of sqrt(k*(5-k)).
    weights = [
        Q(permutohedron_volume_factor(k) * permutohedron_volume_factor(5 - k), 25)
        for k in (1, 2)
    ]
    assert weights == [Q(16, 25), Q(3, 25)]
    # Cell as disjoint pyramids of height |edge|/2 to the facets.
    assert sum(
        2 * count * weight * Q(k * (5 - k), 5) / 8
        for k, count, weight in zip((1, 2), (5, 10), weights)
    ) == 1
    return weights


def polynomial_power(linear_form, degree):
    terms = Counter()
    for indices in product(range(4), repeat=degree):
        terms[tuple(sorted(indices))] += product_entries(linear_form[i] for i in indices)
    return {
        monomial: coefficient for monomial, coefficient in terms.items() if coefficient
    }


def orbit_moments(forms, degree):
    result = Counter()
    for form in forms:
        result.update(polynomial_power(form, degree))
    return result


def check_moment_identities():
    short = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    short.append((-1,) * 4)
    long = [tuple(a + b for a, b in zip(u, v)) for u, v in combinations(short, 2)]
    second = orbit_moments(short, 2)
    second_long = orbit_moments(long, 2)
    fourth = orbit_moments(short, 4)
    fourth_long = orbit_moments(long, 4)
    square = Counter()
    for left, a in second.items():
        for right, b in second.items():
            square[tuple(sorted(left + right))] += a * b
    assert all(second_long[key] == 3 * second[key] for key in second_long.keys() | second.keys())
    assert all(
        fourth_long[key] == 3 * (square[key] - fourth[key])
        for key in fourth_long.keys() | square.keys() | fourth.keys()
    )
    # Consistent P1 mass symbol at a=1.
    for key in square.keys() | fourth.keys() | fourth_long.keys():
        assert Q(fourth[key], 360) + Q(fourth_long[key], 720) == (
            Q(square[key], 240) - Q(fourth[key], 720)
        )


def dispersion_table(p1, voronoi):
    directions = [(2, -2, 0, 0, 0), (2, 1, -1, -1, -1)]
    assert all(sum(p) == 0 and dot(p, p) == 8 for p in directions)
    table = {}
    for name, weights in (
        ("P1", p1),
        ("Voronoi", voronoi),
        ("quartic_isotropic", (Q(1, 2), Q(1, 6))),
    ):
        short, long = weights
        assert short + 3 * long == 1
        coefficients = []
        for degree in (2, 4, 6):
            left, right = (
                short * sum(x**degree for x in p)
                + long * sum((x + y)**degree for x, y in combinations(p, 2))
                for p in directions
            )
            coefficients.append(Q(2 * (-1)**(degree // 2 + 1), factorial(degree)) * (left - right))
        table[name] = [str(value) for value in coefficients]
    assert table == {
        "P1": ["0", "-1", "1/6"],
        "Voronoi": ["0", "-7/25", "-11/150"],
        "quartic_isotropic": ["0", "0", "-1/6"],
    }
    return table


def solve(matrix, vector):
    rows = [list(map(Q, row)) + [Q(value)] for row, value in zip(matrix, vector)]
    for col, pivot in enumerate(rows):
        pivot[:] = [value / pivot[col] for value in pivot]
        for pos, row in enumerate(rows):
            if pos != col:
                factor = row[col]
                row[:] = [a - factor * b for a, b in zip(row, pivot)]
    return [row[-1] for row in rows]


def shell_resolvent():
    radius_squared = 867
    shell = [
        p for p in product(range(isqrt(radius_squared) + 1), repeat=3)
        if dot(p, p) == radius_squared
    ]
    assert len(shell) == 19
    mass = [[int(i == j) for j in range(len(shell))] for i in range(len(shell))]
    edges = 0
    for (i, p), (j, q) in combinations(enumerate(shell), 2):
        if sum((a - b)**2 for a, b in zip(p, q)) <= 804:
            mass[i][i] += 1
            mass[j][j] += 1
            mass[i][j] -= 1
            mass[j][i] -= 1
            edges += 1
    assert edges == 135
    pole = shell.index((17, 17, 17))
    source = [int(i == pole) for i in range(len(shell))]
    response = solve(mass, source)
    assert [dot(row, response) for row in mass] == source
    inverse_mass = response[pole]
    inverse_mass_squared = dot(response, response)
    assert inverse_mass == Q(1, 10) and inverse_mass_squared == Q(11, 200)
    # Site resolvent F'(0) times the normalized ray gap, and consistent-mass
    # resolvent at unit lattice spacing with the two prescribed P1 readings.
    return {
        "site_source_F0": str(inverse_mass),
        "site_source_F_prime_0": str(-inverse_mass_squared),
        "site_source_ray_gap_quartic_a2": {
            "P1": str(inverse_mass_squared),
            "Voronoi": str(Q(7, 25) * inverse_mass_squared),
        },
        "P1_consistent_mass_ray_gap_quartic_at_a1": {
            "point_source": str(inverse_mass_squared + inverse_mass/60),
            "interpolated_source": str(inverse_mass_squared - inverse_mass/60),
        },
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to execute exact checks.")
    p1 = p1_assembly()
    voronoi = voronoi_geometry()
    check_moment_identities()
    print(dumps({
        "conductance_in_units_a2_over_sqrt5": {
            "P1": [str(value) for value in p1],
            "Voronoi": [str(value) for value in voronoi],
            "quartic_isotropic": ["1/2", "1/6"],
        },
        "consistent_P1_mass_in_units_a4_over_sqrt5": ["1/3", "1/30", "1/60"],
        "directional_dispersion_gap_t2_a2t4_a4t6": dispersion_table(p1, voronoi),
        "positive_Behrend_shell": shell_resolvent(),
    }, indent=2))


if __name__ == "__main__":
    main()
