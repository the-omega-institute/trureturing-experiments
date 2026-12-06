"""Compare integer-weight coverage and strict thresholds with all small integers."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import unittest


reader = run_path(str(Path(__file__).with_name("robin-cover-seeds.py")))
weighted_seed = reader["weighted_seed"]


class CoverageTests(unittest.TestCase):
    def test_every_small_record_threshold(self):
        for depth in (1, 2):
            cap = 64**depth
            sigma = [0] * (cap + 1)
            for d in range(1, cap + 1):
                for n in range(d, cap + 1, d):
                    sigma[n] += d
            ratios = [Fraction(sigma[n], n) for n in range(1, cap + 1)]
            thresholds = [Fraction(0)]
            for ratio in ratios:
                if ratio > thresholds[-1]:
                    thresholds.append(ratio)
            # Testing at each record treats equality as a failure and reaches
            # every possible smallest seed in this integer interval.
            for threshold in thresholds:
                with self.subTest(depth=depth, threshold=threshold):
                    least = next((n for n, value in enumerate(ratios, 1) if value > threshold), None)
                    expected = depth - ((least - 1).bit_length() + 5) // 6 if least else 0
                    _, witness, low, high = weighted_seed(depth, threshold)
                    self.assertLessEqual(low, expected)
                    self.assertLessEqual(expected, high)
                    self.assertLessEqual(high - low, 1)
                    if witness is None:
                        self.assertEqual(low, 0)
                    else:
                        self.assertLessEqual(witness, cap)
                        self.assertGreater(ratios[witness - 1], threshold)
                        self.assertEqual(low, depth - ((witness - 1).bit_length() + 5) // 6)

    def test_witness_and_truncation(self):
        self.assertEqual(weighted_seed(3, Fraction(2)), (24, 12, 2, 2))
        self.assertEqual(weighted_seed(3, Fraction(3)), (49, 180, 1, 2))
        self.assertEqual(weighted_seed(1, Fraction(14, 5)), (19, None, 0, 0))
        _, upper = reader["ruler_enclosure"](19, 3)
        self.assertEqual(weighted_seed(3, upper), (None, None, 0, 0))
        for threshold in (Fraction(0), Fraction(1, 2)):
            self.assertEqual(weighted_seed(3, threshold), (0, 1, 3, 3))


if __name__ == "__main__":
    unittest.main()
