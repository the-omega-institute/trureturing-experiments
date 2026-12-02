"""Independent five-coordinate checks for the exact Wilson certificate."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from unittest import TestCase, main

replay = run_path(str(Path(__file__).with_name("ch39-ten-short-curvatures.py")))
sites = range(1, 6)
unit = tuple(tuple(int(i == j) for i in sites) for j in sites)


def flux(triangle, a, b):
    i, j, k = (t - 1 for t in triangle)
    return (a[i] - a[k]) * (b[j] - b[k]) - (a[j] - a[k]) * (b[i] - b[k])


def independent_rows():
    for triangle in combinations(sites, 3):
        charges = [flux(triangle, a, b) for a, b in combinations(unit[:4], 2)]
        for t in sites:
            if t not in triangle:
                factors = [-1] * 4 if t == 5 else unit[t-1][:4]
                yield tuple(c * n for c in charges for n in factors)


class ShortCurvaturesTest(TestCase):
    def test_five_coordinate_wedge_and_kernel(self):
        self.assertEqual(tuple(independent_rows()), replay["readout"]())
        for triangle in combinations(sites, 3):
            p, q = (t - 1 for t in sites if t not in triangle)
            for v in unit:
                self.assertEqual((flux(triangle, unit[p], v), flux(triangle, unit[q], v)), (0, 0))
            x, y = (unit[t-1] for t in triangle[:2])
            self.assertEqual(flux(triangle, x, y), 1)

    def test_common_base_connection(self):
        for i, j in combinations(range(4), 2):
            def character(n):
                return (-1) ** ((n[i] * n[j] + n[j]) % 2)

            samples = tuple(product((-1, 0, 1), repeat=4))
            for n, m in product(samples, repeat=2):
                nm = tuple(a + b for a, b in zip(n, m))
                wedge_parity = (n[i] * m[j] - n[j] * m[i]) % 2
                self.assertEqual(character(nm), character(n) * character(m) * (-1)**wedge_parity)
            self.assertEqual(character((-1, -1, -1, -1)), 1)

        for (_, t), row in zip(replay["READOUTS"], independent_rows()):
            if t < 5:
                self.assertTrue(all(not c or t not in edge
                                    for (edge, k), c in zip(replay["COLUMNS"], row) if k == t))

    def test_every_spin_and_a_corrupted_assignment(self):
        rows = tuple(independent_rows())
        expected = (Fraction(1, 2),) * 20
        for spin in product((0, Fraction(1, 2)), repeat=4):
            shifted = tuple(v + spin[k % 4] for k, v in enumerate(replay["half_turn"](spin)))
            self.assertEqual(replay["projected"](shifted, rows), expected)
        angles = list(replay["half_turn"]())
        angles[2] += Fraction(1, 7)
        self.assertIn(Fraction(9, 14), replay["projected"](angles, rows))

    def test_primitive_rank_and_translation(self):
        rows = tuple(independent_rows())
        submatrix = replay["minor"](rows)
        # Count the binary span independently of rational elimination.
        masks = [sum((x & 1) << j for j, x in enumerate(row)) for row in submatrix]
        span = {0}
        for mask in masks:
            span |= {value ^ mask for value in span}
        self.assertEqual(len(span), 1 << 15)
        doubled = tuple(tuple(2 * x for x in row) for row in rows)
        self.assertEqual(replay["determinant"](replay["minor"](doubled)), 2**15)
        with self.assertRaisesRegex(ArithmeticError, "unimodular"):
            replay["check_angles"](doubled)
        moved = replay["translated"]((Fraction(1, 7), Fraction(2, 7), Fraction(3, 7), Fraction(4, 7)))
        self.assertEqual(replay["projected"](moved, rows), (0,) * 20)

    def test_energy_in_five_coordinates_and_unequal_weights(self):
        self.assertEqual(30, sum(flux(triangle, a, b)**2
                                 for triangle in combinations(sites, 3)
                                 for a, b in combinations(unit, 2)))
        # Exact squared stretch eigenvalues on the four-dimensional zero-sum plane.
        # The two basis vectors in the first two disjoint contrast lines are orthogonal.
        # Use unnormalized contrasts and divide by squared norms, all integers.
        contrasts = ((1, -1, 0, 0, 0), (0, 0, 1, -1, 0),
                     (1, 1, -1, -1, 0), (1, 1, 1, 1, -4))
        squares = (2, Fraction(1, 2), 1, 1)
        energies = []
        for triangle in combinations(sites, 3):
            values = (Fraction(flux(triangle, contrasts[i], contrasts[j])**2,
                               sum(x*x for x in contrasts[i]) * sum(x*x for x in contrasts[j]))
                      * squares[i] * squares[j] for i, j in combinations(range(4), 2))
            energies.append(sum(values))
        self.assertEqual(sum(energies), 35)
        self.assertNotEqual(energies[0], 3)
        # Give one triangle a larger weight. Its first-order stress is a proper plane projector.
        stresses = [sum(Fraction(flux((1, 2, 3), contrasts[i], contrasts[j])**2,
                                 sum(x*x for x in contrasts[i]) * sum(x*x for x in contrasts[j]))
                        for j in range(4) if j != i) for i in range(4)]
        self.assertNotEqual(stresses[0], stresses[1])


if __name__ == "__main__":
    main()
