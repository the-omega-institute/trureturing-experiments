"""Enumerate complete norm spheres using doubled integer coordinates."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt

from flint import arb

from certification import Records, ball


MAX_NORM = 24
LIMIT = isqrt(4 * MAX_NORM)


def squared_norm(point):
    return sum(x*x for x in point)


def on_spheres(parity):
    coordinates = [x for x in range(-LIMIT, LIMIT + 1) if x % 2 == parity]
    spheres = {n: Counter() for n in range(1, MAX_NORM + 1)}
    for point in product(coordinates, repeat=4):
        norm4 = squared_norm(point)
        if parity:
            assert norm4 % 8 == 4
        if 0 < norm4 <= 4 * MAX_NORM:
            assert norm4 % 4 == 0
            spheres[norm4 // 4][point[0]] += 1
    return spheres


def closest(center, parity):
    # All returned distances are <= 1. A coordinate outside this box alone
    # contributes > 1, so it cannot match or improve any of the minima.
    results = []
    for point in product(range(-2, 3), repeat=4):
        if all(x % 2 == parity for x in point):
            distance4 = squared_norm(tuple(x-y for x, y in zip(center, point, strict=True)))
            results.append((distance4, point))
    minimum = min(distance for distance, _ in results)
    assert minimum <= 4
    return minimum, [point for distance, point in results if distance == minimum]


def main():
    records = Records("suite1")
    lipschitz, shifted = on_spheres(0), on_spheres(1)
    assert [lipschitz[n].total() for n in range(1, 5)] == [8, 24, 32, 24]
    assert dict(lipschitz[1]) == {-2: 1, 0: 6, 2: 1}
    assert dict(lipschitz[1] + shifted[1]) == {-2: 1, -1: 8, 0: 6, 1: 8, 2: 1}
    for n in range(1, MAX_NORM + 1):
        divisors = [d for d in range(1, n + 1) if n % d == 0]
        jacobi = 8 * sum(d for d in divisors if d % 4)
        hurwitz_formula = 24 * sum(d for d in divisors if d % 2)
        hurwitz = lipschitz[n] + shifted[n]
        ratio = 3 if n % 2 else 1
        assert lipschitz[n].total() == jacobi
        assert hurwitz.total() == hurwitz_formula == ratio * jacobi
        assert n % 2 or shifted[n].total() == 0
        records.exact(f"sphere/n={n:02}", {
            "lipschitz": jacobi, "strictly_half_integer": shifted[n].total(),
            "hurwitz": hurwitz_formula, "hurwitz_over_lipschitz": ratio,
        })
        if n <= 4:
            records.exact(f"traces/n={n}", {
                "lipschitz": sorted(lipschitz[n].items()),
                "hurwitz": sorted(hurwitz.items()),
            })

    residues = (1, 3, 5, 7)
    assert {squared_norm(xs) % 8 for xs in product(residues, repeat=4)} == {4}
    records.exact("odd_square_residues_mod_8", {"quadruples": 4**4, "sum_residue": 4})

    min_l, near_l = closest((1, 1, 1, 1), 0)
    min_h_even, near_h_even = closest((1, 1, 0, 0), 0)
    min_h_odd, near_h_odd = closest((1, 1, 0, 0), 1)
    assert min_l == 4 and len(near_l) == 16
    assert min_h_even == min_h_odd == 2
    assert set(near_h_even) == set(product((0, 2), (0, 2), (0,), (0,)))
    assert set(near_h_odd) == set(product((1,), (1,), (-1, 1), (-1, 1)))

    volumes = {"lipschitz": Fraction(1), "hurwitz": Fraction(1, 2)}
    packing_radius = Fraction(1, 2)
    density_factors = {}
    for lattice, radius2, near in (
        ("lipschitz", Fraction(min_l, 4), near_l),
        ("hurwitz", Fraction(min_h_even, 4), near_h_even + near_h_odd),
    ):
        factor = packing_radius**4 / (2 * volumes[lattice])
        density_factors[lattice] = factor
        records.exact(f"geometry/{lattice}", {
            "covering_radius_squared": radius2,
            "closest_points_doubled": near,
            "covolume": volumes[lattice], "packing_radius": packing_radius,
            "packing_density_times_pi_to_minus_2": factor,
        })
        records.interval(f"covering_radius/{lattice}", ball(radius2).sqrt())
        records.interval(f"packing_density/{lattice}", arb.pi()**2 * ball(factor))
    assert density_factors == {"lipschitz": Fraction(1, 32), "hurwitz": Fraction(1, 16)}
    records.exact("packing_density_ratio_hurwitz_over_lipschitz", 2)
    records.write()


if __name__ == "__main__":
    main()
