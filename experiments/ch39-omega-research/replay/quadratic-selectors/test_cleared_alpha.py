"""Independent bounded oracles for cleared_alpha; Python 3.12+, no dependencies.

Expected Phi uses Mobius formal series, expected U uses rational Euclid,
and local comparisons retain the FULL cyclotomic quotient modulo p^k.
Run: python3 -B test_cleared_alpha.py
"""

from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
import subprocess
import sys
import time
import unittest

import cleared_alpha as sut


COUNTS = {"queries": 0, "prime_powers": 0, "branch_evaluations": 0,
          "tail_vectors": 0, "p_divides_N": 0, "ramified_quadratic_tails": 0,
          "refinement_pairs": 0, "max_N": 0, "max_degree": 0,
          "max_M_bits": 0, "max_q_bits": 0, "mutant_exits": {}}
VECTORS = ("A", "B", "A_star", "B_star")
MUTANTS = ("wrong_label", "omit_X", "derivative_unit", "annihilator_U",
           "swap_selector", "radical_q", "wrong_star_z", "tail_complement",
           "reverse_blocks")


def trim(a):
    a = list(a)
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def convolution(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)


def subtract(a, b):
    return trim([(a[i] if i < len(a) else 0)
                 - (b[i] if i < len(b) else 0)
                 for i in range(max(len(a), len(b)))])


def rational_divide(a, b):
    a, b = list(map(Fraction, trim(a))), list(map(Fraction, trim(b)))
    quotient = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while a != [0] and len(a) >= len(b):
        k, lead = len(a) - len(b), a[-1] / b[-1]
        quotient[k] += lead
        for j, x in enumerate(b):
            a[k + j] -= lead * x
        a = trim(a)
    return trim(quotient), a


def factors(n):
    result, p = [], 2
    while p * p <= n:
        if n % p == 0:
            power, k = 1, 0
            while n % p == 0:
                n, power, k = n // p, power * p, k + 1
            result.append((p, k, power))
        p = 3 if p == 2 else p + 2
    if n > 1:
        result.append((n, 1, n))
    return result


def mobius(n):
    fs = factors(n)
    return 0 if any(k > 1 for _, k, _ in fs) else (-1) ** len(fs)


@lru_cache(None)
def oracle_phi(N):
    if N == 1:
        return (-1, 1)
    m = sum(math.gcd(j, N) == 1 for j in range(1, N + 1))
    a = [1] + [0] * m
    for d in range(1, N + 1):
        if N % d:
            continue
        mu = mobius(N // d)
        if mu == 1:
            for j in range(m, d - 1, -1):
                a[j] -= a[j - d]
        elif mu == -1:
            for j in range(d, m + 1):
                a[j] += a[j - d]
    return tuple(a)


def remainder(poly, phi, modulus):
    """Convolution reduction preserves all coefficients, not root values."""
    a = list(poly) + [0] * max(0, len(phi) - 1 - len(poly))
    m = len(phi) - 1
    for j in range(len(a) - 1, m - 1, -1):
        for i in range(m):
            a[j - m + i] -= a[j] * phi[i]
    return [x % modulus for x in a[:m]]


@lru_cache(None)
def oracle_data(N):
    phi = oracle_phi(N)
    G = [i * a for i, a in enumerate(phi)][1:]
    # Extended Euclid over Q[Z], independent of X*complement construction.
    r0, r1, t0, t1 = list(phi), G, [0], [1]
    while trim(r1) != [0]:
        quotient, new_r = rational_divide(r0, r1)
        r0, r1 = r1, new_r
        t0, t1 = t1, subtract(t0, convolution(quotient, t1))
    assert len(r0) == 1 and r0[0] != 0
    U = [Fraction(N) * x / r0[0] for x in t0]
    assert all(x.denominator == 1 for x in U)
    U = [int(x) for x in U] + [0] * (len(G) - len(U))
    return phi, tuple(G), tuple(U)


def reverse_exponents(poly, N, phi, q):
    a = [0] * N
    for i, x in enumerate(poly):
        a[(-i) % N] += x
    return remainder(a, phi, q)


def root_zero(M, p, k):
    r, power = 0, p
    for _ in range(1, k):
        candidates = [r + j * power for j in range(p)
                      if ((r + j * power) ** 2 - (r + j * power) + M)
                      % (power * p) == 0]
        assert len(candidates) == 1
        r, power = candidates[0], power * p
    return r


def check(case, N, M, q, result=None):
    result = sut.cleared_alpha(N, M, q) if result is None else result
    phi, G, U = oracle_data(N)
    m = len(phi) - 1
    case.assertEqual(set(result), {"schema", "N", "M", "q", "degree", "phi",
                                   "selector", *VECTORS})
    case.assertEqual(result["schema"], "cleared-alpha-v1")
    case.assertEqual((result["N"], result["M"], result["q"]), (N, M, q))
    case.assertEqual(result["degree"], m)
    case.assertEqual(result["phi"], list(phi))
    for name in VECTORS:
        case.assertEqual(len(result[name]), 2 * m)
        case.assertTrue(all(type(x) is int and 0 <= x < q for x in result[name]))
    COUNTS["queries"] += 1
    for key, value in (("max_N", N), ("max_degree", m),
                       ("max_M_bits", M.bit_length()), ("max_q_bits", q.bit_length())):
        COUNTS[key] = max(COUNTS[key], value)
    if q == 1:
        for name in VECTORS:
            case.assertEqual(result[name], [0] * (2 * m))
    for p, k, pk in factors(q):
        COUNTS["prime_powers"] += 1
        COUNTS["p_divides_N"] += int(N % p == 0)
        scalar = lambda x: [x % pk] + [0] * (m - 1)
        if M % p:
            COUNTS["tail_vectors"] += 1
            COUNTS["ramified_quadratic_tails"] += int((1 - 4 * M) % p == 0)
            for name, x in (("A", N), ("B", 1), ("A_star", N), ("B_star", 1)):
                case.assertEqual([a % pk for a in result[name]], scalar(x) + [0] * m)
        else:
            r0 = root_zero(M, p, k)
            expected = {"A": (list(U), scalar(N)), "B": (list(G), scalar(1)),
                        "A_star": (scalar(N), reverse_exponents(U, N, phi, pk)),
                        "B_star": (scalar(1), reverse_exponents(G, N, phi, pk))}
            for name, values in expected.items():
                a, b = result[name][:m], result[name][m:]
                for r, wanted in zip((r0, (1 - r0) % pk), values):
                    case.assertEqual([(x + r * y) % pk for x, y in zip(a, b)],
                                     [x % pk for x in wanted])
                    COUNTS["branch_evaluations"] += 1
    return result


def product(a, b, phi, M, q):
    m = len(phi) - 1
    aa, ab, ba, bb = (convolution(a[:m], b[:m]), convolution(a[:m], b[m:]),
                      convolution(a[m:], b[:m]), convolution(a[m:], b[m:]))
    first = subtract(aa, [M * x for x in bb])
    second = subtract(subtract(ab, [-x for x in ba]), [-x for x in bb])
    return remainder(first, phi, q) + remainder(second, phi, q)


def star_vector(a, N, phi, q):
    m = len(phi) - 1
    x = reverse_exponents(a[:m], N, phi, q)
    y = reverse_exponents(a[m:], N, phi, q)
    return [(u + v) % q for u, v in zip(x, y)] + [-v % q for v in y]


class ClearedAlphaTests(unittest.TestCase):
    def test_setup_labels_and_integer_inverse(self):
        for N in (*range(1, 65), 105, 210):
            data = sut.cyclotomic_data(N)
            phi, G, U = oracle_data(N)
            expected_Q = [1]
            for d in range(1, N):
                if N % d == 0:
                    expected_Q = convolution(expected_Q, oracle_phi(d))
            self.assertEqual(data, {"phi": list(phi), "complement": expected_Q,
                                    "G": list(G), "U": list(U)})
            self.assertEqual(convolution(data["phi"], data["complement"]),
                             [-1] + [0] * (N - 1) + [1])

    def test_small_explicit_fixtures(self):
        fixtures = {1: ([-1, 1], [1], [1]), 2: ([1, 1], [1], [2]),
                    3: ([1, 1, 1], [1, 2], [-1, -2]),
                    4: ([1, 0, 1], [0, 2], [0, -2]),
                    6: ([1, -1, 1], [-1, 2], [2, -4])}
        for N, (phi, G, U) in fixtures.items():
            data = sut.cyclotomic_data(N)
            self.assertEqual((data["phi"], data["G"], data["U"]), (phi, G, U))

    def test_independent_local_oracle_grid(self):
        for N in range(1, 25):
            for M in range(1, 13):
                for q in (1, 2, 4, 8, 9, 25, 27, 49, 72, 125, 360):
                    check(self, N, M, q)

    def test_full_thickness_nonreduced(self):
        for N in (4, 8, 9, 12, 18, 24, 27, 32, 60, 105):
            for M in (2, 3, 6, 10, 11, 30):
                check(self, N, M, 2**24 * 3**12 * 5**4 * 7**2)
        for N, M, q in ((4, 2**521 - 1, 72), (1, 2**300 + 2, 2**129 * 7**4),
                        (9, 6, 2**140 * 3**99 * 5**8), (4, 2, 2**257)):
            check(self, N, M, q)
        # At N=4,q=2, Z+1 is nonzero and has square zero in the quotient.
        self.assertEqual(remainder([1, 1], (1, 0, 1), 2), [1, 1])
        self.assertEqual(remainder([1, 2, 1], (1, 0, 1), 2), [0, 0])

    def test_products_and_star_all_coordinates(self):
        for N in range(1, 19):
            phi = oracle_phi(N)
            m = len(phi) - 1
            for M in (1, 2, 6, 11):
                for q in (1, 4, 9, 35, 72):
                    x = sut.cleared_alpha(N, M, q)
                    scalar = [N % q] + [0] * (2 * m - 1)
                    self.assertEqual(product(x["A"], x["B"], phi, M, q), scalar)
                    for name in ("A", "B"):
                        starred = star_vector(x[name], N, phi, q)
                        self.assertEqual(starred, x[name + "_star"])
                        self.assertEqual(star_vector(starred, N, phi, q), x[name])

    def test_refinement(self):
        for N in range(1, 17):
            for M in (1, 2, 6, 10):
                for q in (1, 4, 9, 35):
                    low = sut.cleared_alpha(N, M, q)
                    for multiplier in (2, 3, 5):
                        high = sut.cleared_alpha(N, M, q * multiplier)
                        for name in VECTORS:
                            self.assertEqual([x % q for x in high[name]], low[name])
                        COUNTS["refinement_pairs"] += 1

    def test_semantic_risk_probe(self):
        x = check(self, 4, 2, 8)
        self.assertEqual({k: x[k] for k in VECTORS},
                         {"A": [0, 2, 4, 2], "B": [2, 6, 5, 6],
                          "A_star": [4, 4, 4, 2], "B_star": [7, 4, 3, 6]})
        for triple in ((6, 6, 72), (4, 2, 4), (3, 6, 125), (8, 2, 32)):
            check(self, *triple)

    def test_unscaled_precision_boundary(self):
        low = sut.cleared_alpha(4, 2, 1)
        high = sut.cleared_alpha(4, 2, 4)
        self.assertEqual(low["A"], [0] * 4)
        self.assertEqual(high["A"], [0, 2, 0, 2])
        self.assertNotEqual(high["A"], [0] * 4)
        # A_q alone cannot be divided by N at q=1; numerator modulo Nq matters.
        x = sut.cleared_alpha(4, 2, 8)
        self.assertNotEqual(product(x["A"], x["B"], oracle_phi(4), 2, 8),
                            [1, 0, 0, 0])

    def test_api_and_cli(self):
        for triple in ((0, 1, 1), (1, -1, 1), (1, 1, 0)):
            with self.assertRaises(ValueError):
                sut.cleared_alpha(*triple)
        for triple in ((True, 1, 1), (1, 2.0, 1), (1, 1, "2"), (None, 1, 1)):
            with self.assertRaises(TypeError):
                sut.cleared_alpha(*triple)
        with self.assertRaises(TypeError):
            sut.cyclotomic_data(False)
        script = str(Path(__file__).with_name("cleared_alpha.py"))
        for triple in ((4, 2, 8), (1, 1, 1), (9, 6, 2**70 * 3**41 * 5**6)):
            run = subprocess.run([sys.executable, "-B", script, *map(str, triple)],
                                 capture_output=True, text=True, timeout=20)
            self.assertEqual(run.returncode, 0, run.stderr)
            check(self, *triple, json.loads(run.stdout))
        for args in (("0", "1", "1"), ("1", "-1", "1"), ("1", "1", "1.0"),
                     ("1", "1", "\u0662"), ("1", "1"), ("1", "1", "2", "3")):
            run = subprocess.run([sys.executable, "-B", script, *args],
                                 capture_output=True, text=True, timeout=20)
            self.assertEqual(run.returncode, 2)
            self.assertEqual(run.stdout, "")
        # Decimal conversion ceiling is disabled in CLI, with actual digit cost.
        run = subprocess.run([sys.executable, "-B", script, "1", "1" + "0" * 4400, "1"],
                             capture_output=True, text=True, timeout=20)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn('"A": [0, 0]', run.stdout)

    def test_mutations_are_detected(self):
        for mutant in MUTANTS:
            run = subprocess.run([sys.executable, "-B", str(Path(__file__)),
                                  "--mutant", mutant], capture_output=True,
                                 text=True, timeout=20)
            status = json.loads(run.stdout)
            self.assertEqual(run.returncode, 1, (mutant, run.stderr))
            self.assertEqual((status["tests"], status["failures"], status["errors"]),
                             (1, 1, 0), (mutant, run.stderr))
            COUNTS["mutant_exits"][mutant] = run.returncode


def install_mutant(name):
    """Only this child interpreter changes; production files stay untouched."""
    original_data, original_selectors, original_call = (
        sut.cyclotomic_data, sut.selectors, sut.cleared_alpha)
    if name in ("wrong_label", "omit_X", "derivative_unit", "annihilator_U"):
        def data(N):
            d = original_data(N)
            if name == "wrong_label" and N == 6:
                d = original_data(3)
                d["complement"] = sut._exact_divide(sut._xn_minus_one(N), d["phi"])
                d["U"] = sut._divide_monic([0] + d["complement"], d["phi"])[1]
            if name == "omit_X":
                u = sut._divide_monic(d["complement"], d["phi"])[1]
                d["U"] = u + [0] * (len(d["G"]) - len(u))
            if name == "derivative_unit":
                d["G"], d["U"] = [-x for x in d["G"]], [-x for x in d["U"]]
            if name == "annihilator_U" and N == 4:
                d["U"][0] += 2
            return d
        sut.cyclotomic_data = data
    elif name in ("swap_selector", "tail_complement"):
        def selected(M, q):
            d = original_selectors(M, q)
            if name == "swap_selector":
                d["e"], d["f"] = d["f"], d["e"]
            else:
                d["f"] = [(1 - d["e"][0]) % q, -d["e"][1] % q]
            return d
        sut.selectors = selected
    elif name == "wrong_star_z":
        sut._star_z = lambda poly, phi, q: [x % q for x in poly]
    elif name in ("radical_q", "reverse_blocks"):
        def call(N, M, q):
            modulus = math.prod(p for p, _, _ in factors(q)) if name == "radical_q" else q
            d = original_call(N, M, modulus)
            d["q"] = q
            if name == "reverse_blocks":
                m = d["degree"]
                for key in VECTORS:
                    d[key] = d[key][m:] + d[key][:m]
            return d
        sut.cleared_alpha = call
    else:
        raise ValueError("unknown mutant")


if __name__ == "__main__":
    assert sys.version_info >= (3, 12)
    start = time.perf_counter()
    if len(sys.argv) == 3 and sys.argv[1] == "--mutant" and sys.argv[2] in MUTANTS:
        install_mutant(sys.argv[2])
        suite = unittest.TestSuite([ClearedAlphaTests("test_semantic_risk_probe")])
    elif len(sys.argv) == 1:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(ClearedAlphaTests)
    else:
        raise SystemExit(2)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    print(json.dumps({"successful": result.wasSuccessful(), "tests": result.testsRun,
                      "failures": len(result.failures), "errors": len(result.errors),
                      "elapsed_seconds": time.perf_counter() - start,
                      "scope": COUNTS}, sort_keys=True))
    sys.exit(0 if result.wasSuccessful() else 1)
