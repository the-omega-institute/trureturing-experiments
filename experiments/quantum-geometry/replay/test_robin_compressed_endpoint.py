"""Replay the compressed Robin endpoint against direct and factored references."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import unittest


two = run_path(str(Path(__file__).with_name("robin-two-frame-test.py")))
three = two["reader"]
endpoint_margin = two["endpoint_margin"]


class EndpointTests(unittest.TestCase):
    def check_enclosure(self, n, k, bits, reference):
        low, high = endpoint_margin(n, k, bits)
        self.assertLessEqual(high - low, Fraction(1, 1 << bits))
        self.assertLessEqual(low, reference[0])
        self.assertLessEqual(reference[1], high)

    def test_small_endpoints_and_four_gate_calibration(self):
        q = 1
        for digit in (0, 15, 43, 40):
            q = 64*q + digit
        self.assertEqual(q, 16841448)
        for n, k in ((5041, 0), (5040, 1), (1, 3), (q, 0), (q, 21), (1 << 97, 0)):
            with self.subTest(n=n, k=k):
                expanded = n << (6*k)
                ratio = three["divisor_ratios"](expanded)[0]
                lo, hi = three["ruler_bounds"](expanded, 56)[0]
                self.check_enclosure(n, k, 22, (lo - ratio, hi - ratio))
        low, high = endpoint_margin(q, 0, 22)
        self.assertGreater(low, Fraction("1.93454"))
        self.assertLess(high, Fraction("1.93456"))

    def test_cofactor_beyond_trial_limit(self):
        p, q = 1000003, 1000033
        n = p*q
        bits = 1
        lo, hi = two["odd_ratio_bounds"](n, (n.bit_length() + 2)**2 << (bits + 5))
        ratio = Fraction((p+1)*(q+1), n)
        self.assertLess(lo, ratio)
        self.assertLess(ratio, hi)
        ruler_lo, ruler_hi = three["ruler_bounds"](n, 56)[0]
        self.check_enclosure(n, 0, bits, (ruler_lo - ratio, ruler_hi - ratio))

    def test_large_binary_frame(self):
        # log(log(64**(2**s))) = s*log(2) + log(log(64)).
        s = 16384
        log = two["log_bounds"]
        h_lo, h_hi = log(Fraction(64), 64)
        two_lo, two_hi = log(Fraction(2), 64)
        c_lo, c_hi = two["robin_constant"](64)
        lo = c_lo * (s*two_lo + log(h_lo, 64)[0]) - 2
        hi = c_hi * (s*two_hi + log(h_hi, 64)[1]) - 2 + Fraction(1, 1 << 80)
        self.check_enclosure(1, 1 << s, 30, (lo, hi))

    def test_domain_and_precision(self):
        for n, k, bits in ((1, 2, 0), (5040, 0, 0), (0, 3, 0), (5041, -1, 0), (5041, 0, -1)):
            with self.subTest(n=n, k=k, bits=bits), self.assertRaises(ValueError):
                endpoint_margin(n, k, bits)
        lo, hi = endpoint_margin(5041, 0, 0)
        self.assertLessEqual(hi - lo, 1)


if __name__ == "__main__":
    unittest.main()
