"""Compare the smooth-layer bracket with every admissible ray in two small layers."""

from pathlib import Path
from runpy import run_path
import unittest
from fractions import Fraction

from flint import arb, ctx, fmpz


readers = run_path(str(Path(__file__).with_name("robin-cover-seeds.py")))
bracket = readers["smooth_layer_bracket"]
marginal = readers["marginal_layer_bracket"]


def exhaustive_minimum(cap):
    first = 64**3
    numbers = [1]
    for p in range(2, cap + 1):
        if fmpz(p).is_prime():
            for base in numbers.copy():
                value = base * p
                while value < 2*first:
                    numbers.append(value)
                    value *= p
    parents = [n for n in numbers if n >= first]
    constant = arb.const_euler().exp()
    best = best_endpoint = None
    for parent in parents:
        odd = fmpz(parent // (parent & -parent))
        ceiling = 2 * arb(odd.divisor_sigma(1)) / odd
        n = fmpz(parent)
        while True:
            ruler = constant * arb(n).log().log()
            if best is not None and ruler - ceiling > best:
                break
            value = ruler - arb(n.divisor_sigma(1)) / n
            if best is None or value < best:
                best, best_endpoint = value, n
            elif best_endpoint != n and not (value > best):
                raise ArithmeticError("unseparated endpoint margins")
            n *= 64
    return len(parents), best_endpoint, best


class SmoothLayerTest(unittest.TestCase):
    def test_two_complete_layers(self):
        with ctx.workprec(160):
            for cap, expected_count, endpoint in ((7, 178, 302400), (17, 1120, 332640)):
                with self.subTest(cap=cap):
                    count, n, minimum = exhaustive_minimum(cap)
                    self.assertEqual((count, n), (expected_count, endpoint))
                    p_min, p_max, parent, low, high = bracket(3, cap, 1)
                    self.assertEqual((p_min, p_max, parent), (5, cap, 491520))
                    self.assertEqual(low > 0, cap == 7)
                    self.assertTrue(arb(low.numerator) / low.denominator < minimum)
                    self.assertTrue(minimum < arb(high.numerator) / high.denominator)

    def test_marginal_encloses_every_small_ray(self):
        with ctx.workprec(160):
            for cap in (3, 7, 17):
                with self.subTest(cap=cap):
                    _, _, minimum = exhaustive_minimum(cap)
                    seed, parent, low, high = marginal(3, cap, 1)
                    self.assertEqual(parent % seed, 0)
                    actual = (arb.const_euler().exp() * arb(parent).log().log()
                              - arb(fmpz(parent).divisor_sigma(1)) / parent)
                    self.assertTrue(arb(low.numerator) / low.denominator < minimum)
                    self.assertTrue(actual <= arb(str(high)) or actual.overlaps(arb(str(high))))
                    self.assertTrue(minimum < arb(str(high)))

    def test_marginal_all_primes_and_ordered_prefix(self):
        for depth, lower, upper in ((60, "0.03040", "0.15242"), (600, "0.02298", "0.03707")):
            seed, parent, lo, hi = marginal(depth, None, 1)
            self.assertLess(Fraction(lower), lo)
            self.assertLess(lo, hi)
            self.assertLess(hi, Fraction(upper))
            self.assertEqual((parent // seed).bit_count(), 1)
        _, parent, lo, hi = marginal(6, 131, 65)
        self.assertTrue(65 * 64**5 <= parent < 66 * 64**5)
        self.assertLess(lo, hi)

    def test_prefix_and_narrow_cell(self):
        _, _, parent, low, high = bracket(6, 131, 65)
        self.assertLessEqual(65 * 64**5, parent)
        self.assertLess(parent, 66 * 64**5)
        self.assertLess(low, high)
        for depth, cap, prefix in ((3, 7, 2), (6, 130, 65), (2, 7, 1), (3, 8321, 4160)):
            with self.subTest(depth=depth, cap=cap, prefix=prefix):
                with self.assertRaises(ValueError):
                    bracket(depth, cap, prefix)


if __name__ == "__main__":
    unittest.main()
