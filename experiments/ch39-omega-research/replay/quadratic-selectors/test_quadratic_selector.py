"""Bounded independent arithmetic checks; run with Python 3.12+ and -B.

The behavioral oracle factors only test moduli and enumerates Hensel digits.
It does not use the production gcd saturation, powers, or CRT construction.
"""

import json
import math
from pathlib import Path
import random
import subprocess
import sys
import time
import unittest

from quadratic_selector import selectors


COUNTS = {"oracle_queries": 0, "prime_power_checks": 0,
          "hensel_digits": 0, "refinement_pairs": 0,
          "ring_elements": 0, "max_M_bits": 0, "max_q_bits": 0}


def factors(n):
    """Trial division is confined to bounded, mostly smooth test inputs."""
    ans = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            k, pk = 0, 1
            while n % p == 0:
                k, pk, n = k + 1, pk * p, n // p
            ans.append((p, k, pk))
        p = 3 if p == 2 else p + 2
    if n > 1:
        ans.append((n, 1, n))
    return ans


def root_zero(M, p, k):
    """Unique root congruent to zero mod p, by exhaustive next-digit search."""
    assert M % p == 0
    r, modulus = 0, p
    for _ in range(1, k):
        next_modulus = modulus * p
        candidates = [r + j * modulus for j in range(p)
                      if ((r + j * modulus) ** 2 - (r + j * modulus) + M)
                      % next_modulus == 0]
        assert len(candidates) == 1
        r, modulus = candidates[0], next_modulus
        COUNTS["hensel_digits"] += 1
    assert (r * r - r + M) % modulus == 0
    return r


def poly_product(x, y, M, modulus):
    """General polynomial convolution then monic division, independent of SUT."""
    coeffs = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            coeffs[i + j] += a * b
    for i in range(len(coeffs) - 1, 1, -1):
        a = coeffs[i]
        coeffs[i] = 0
        coeffs[i - 1] += a
        coeffs[i - 2] -= M * a
    coeffs += [0] * max(0, 2 - len(coeffs))
    return tuple(a % modulus for a in coeffs[:2])


def independent_check(case, M, q):
    case.assertEqual(set(Mq := selectors(M, q)),
                     {"schema", "M", "q", "e", "f", "certificate"})
    case.assertEqual(Mq["schema"], "quadratic-selectors-v1")
    case.assertEqual((Mq["M"], Mq["q"]), (M, q))
    e, f, cert = Mq["e"], Mq["f"], Mq["certificate"]
    for x in (e, f):
        case.assertEqual(len(x), 2)
        case.assertTrue(all(type(a) is int and 0 <= a < q for a in x))
    COUNTS["oracle_queries"] += 1
    COUNTS["max_M_bits"] = max(COUNTS["max_M_bits"], M.bit_length())
    COUNTS["max_q_bits"] = max(COUNTS["max_q_bits"], q.bit_length())

    # Full prime powers are used even when the polynomial is ramified mod p.
    for p, k, pk in factors(q):
        COUNTS["prime_power_checks"] += 1
        if M % p:
            case.assertEqual(tuple(a % pk for a in e), (0, 0))
            case.assertEqual(tuple(a % pk for a in f), (0, 0))
        else:
            r0 = root_zero(M, p, k)
            r1 = (1 - r0) % pk
            case.assertEqual((r1 * r1 - r1 + M) % pk, 0)
            case.assertEqual(math.gcd(r1 - r0, pk), 1)
            case.assertEqual(((e[0] + e[1] * r0) % pk,
                              (e[0] + e[1] * r1) % pk), (1, 0))
            case.assertEqual(((f[0] + f[1] * r0) % pk,
                              (f[0] + f[1] * r1) % pk), (0, 1))

    case.assertEqual(poly_product(e, e, M, q), tuple(e))
    case.assertEqual(poly_product(f, f, M, q), tuple(f))
    case.assertEqual(poly_product(e, f, M, q), (0, 0))
    case.assertEqual(((e[0] + e[1]) % q, -e[1] % q), tuple(f))

    # Certificate validation uses linear monomial multiplication, not powering.
    case.assertEqual(set(cert), {"B", "R", "a", "c_power_mod_B",
                                "D_mod_B", "D_inverse_mod_B",
                                "support_crt_weight"})
    B, R, a = cert["B"], cert["R"], cert["a"]
    case.assertEqual(B * R, q)
    case.assertEqual(math.gcd(B, R), 1)
    case.assertEqual(math.gcd(M, R), 1)
    for p, _, _ in factors(B):
        case.assertEqual(M % p, 0)
    w = cert["support_crt_weight"]
    case.assertTrue(0 <= w < q)
    case.assertEqual(((e[0] + f[0]) % q, (e[1] + f[1]) % q), (w, 0))
    if B == 1:
        case.assertEqual((a, cert["c_power_mod_B"], cert["D_mod_B"],
                          cert["D_inverse_mod_B"], w), (0, [0, 0], 0, 0, 0))
    else:
        case.assertEqual(a, B.bit_length())
        case.assertEqual(pow(M, a, B), 0)
        cpow = (1, 0)
        for _ in range(a):
            cpow = poly_product(cpow, (0, 1), M, B)
        case.assertEqual(tuple(cert["c_power_mod_B"]), cpow)
        D, h = cert["D_mod_B"], cert["D_inverse_mod_B"]
        case.assertTrue(0 <= D < B and 0 <= h < B)
        case.assertEqual(D, (2 * cpow[0] + cpow[1]) % B)
        case.assertEqual(D * h % B, 1)
        case.assertEqual(w % B, 1)
        case.assertEqual(w % R, 0)
        case.assertEqual(tuple(x % B for x in e),
                         (h * (cpow[0] + cpow[1]) % B, -h * cpow[1] % B))
        case.assertEqual(tuple(x % B for x in f), tuple(h * x % B for x in cpow))
        case.assertEqual(tuple(x % R for x in e + f), (0, 0, 0, 0))
    return Mq


class QuadraticSelectorTests(unittest.TestCase):
    def test_dyadic_orientation(self):
        result = selectors(2, 8)
        # Roots are 6 and 3 mod 8; orientation is the c-divisible branch first.
        self.assertEqual(result["e"], [7, 3])
        self.assertEqual(result["f"], [2, 5])
        independent_check(self, 2, 8)

    def test_exhaustive_small(self):
        for M in range(1, 81):
            for q in range(1, 161):
                independent_check(self, M, q)

    def test_high_powers_and_tails(self):
        cases = [(2, 2**256), (4, 2**257), (3, 3**120 * 5**6),
                 (6, 2**161 * 3**99 * 5**8),
                 (2**20 * 3**5 * 5**2, 2**140 * 3**80 * 7**6),
                 (1, 2**128 * 3**64), (1, 3**100), (7, 3**40 * 31**10),
                 (2, 7**30), (10, 5**110 * 11**12),
                 (2**300 + 2, 2**129 * 7**4), (2**521 - 1, 72),
                 (2**128 * 3**90, 1), (30, 2**80 * 3**61 * 5**43 * 7**7)]
        for M, q in cases:
            independent_check(self, M, q)

    def test_deterministic_smooth_moduli(self):
        rng = random.Random(549)
        for _ in range(1000):
            q, M = 1, rng.randrange(1, 2**64)
            for p in (2, 3, 5, 7, 11):
                q *= p ** rng.randrange(13)
                if rng.randrange(2):
                    M *= p ** rng.randrange(1, 5)
            independent_check(self, M, q)

    def test_refinement(self):
        for M in range(1, 37):
            for q in range(1, 41):
                low = selectors(M, q)
                for multiplier in range(1, 10):
                    high = selectors(M, q * multiplier)
                    for label in ("e", "f"):
                        self.assertEqual([a % q for a in high[label]], low[label])
                    COUNTS["refinement_pairs"] += 1
        for M in (1, 2, 6, 30):
            for q in (2**90, 3**61, 2**40 * 3**30 * 7**6):
                low = selectors(M, q)
                high = selectors(M, q * 2**40 * 3**20 * 5**9)
                for label in ("e", "f"):
                    self.assertEqual([a % q for a in high[label]], low[label])
                COUNTS["refinement_pairs"] += 1

    def test_action_on_all_small_ring_elements(self):
        for M in range(1, 13):
            for q in range(1, 17):
                ans = selectors(M, q)
                local = [(pk, root_zero(M, p, k)) for p, k, pk in factors(q)
                         if M % p == 0]
                for a in range(q):
                    for b in range(q):
                        x = (a, b)
                        ex = poly_product(ans["e"], x, M, q)
                        fx = poly_product(ans["f"], x, M, q)
                        self.assertEqual(poly_product(ans["e"], ex, M, q), ex)
                        self.assertEqual(poly_product(ans["f"], fx, M, q), fx)
                        self.assertEqual(poly_product(ans["f"], ex, M, q), (0, 0))
                        for pk, r0 in local:
                            r1 = (1 - r0) % pk
                            self.assertEqual((ex[0] + ex[1] * r0) % pk, (a + b * r0) % pk)
                            self.assertEqual((ex[0] + ex[1] * r1) % pk, 0)
                            self.assertEqual((fx[0] + fx[1] * r1) % pk, (a + b * r1) % pk)
                            self.assertEqual((fx[0] + fx[1] * r0) % pk, 0)
                        COUNTS["ring_elements"] += 1

    def test_invalid_library_inputs(self):
        for M, q in ((0, 1), (1, 0), (-1, 1), (1, -3)):
            with self.assertRaises(ValueError):
                selectors(M, q)
        for M, q in ((True, 1), (1, False), (1.0, 1), (1, "2"), (None, 1)):
            with self.assertRaises(TypeError):
                selectors(M, q)

    def test_cli(self):
        script = str(Path(__file__).with_name("quadratic_selector.py"))
        for M, q in ((2, 8), (6, 2**100 * 3**51 * 5**7), (1, 1)):
            run = subprocess.run([sys.executable, "-B", script, str(M), str(q)],
                                 text=True, capture_output=True, check=False, timeout=15)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(json.loads(run.stdout), independent_check(self, M, q))
        run = subprocess.run([sys.executable, "-B", script, "0", "1"],
                             text=True, capture_output=True, check=False, timeout=15)
        self.assertEqual(run.returncode, 2)
        self.assertEqual(run.stdout, "")


if __name__ == "__main__":
    assert sys.version_info >= (3, 12)
    start = time.perf_counter()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(QuadraticSelectorTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    print(json.dumps({"successful": result.wasSuccessful(), "tests": result.testsRun,
                      "failures": len(result.failures), "errors": len(result.errors),
                      "elapsed_seconds": time.perf_counter() - start,
                      "scope": COUNTS}, sort_keys=True))
    sys.exit(0 if result.wasSuccessful() else 1)
