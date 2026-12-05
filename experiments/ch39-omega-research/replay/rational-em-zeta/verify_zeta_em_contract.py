"""Behavior contracts frozen before either EM implementation exists.

Run only under the separately approved observer. Set OMEGA_EM_TEST_TMP to a
fresh evidence directory for parser fixtures. No application is imported until
an individual test requests it, so missing modules are assertion failures.
"""
from __future__ import annotations

import ast
import copy
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest


sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
LIMITS = {"max_order": 8, "max_terms": 50000, "max_bits": 131072}
LEDGER = ("orderCandidates", "bernoulliSummands", "emSummands",
          "logSummands", "tailCandidates", "taylorTerms")


def ratio(value):
    value = Q(value)
    return {"num_hex": hex(value.numerator), "den_hex": hex(value.denominator)}


def value(saved):
    return Q(int(saved["num_hex"], 16), int(saved["den_hex"], 16))


def change_square(certificate, real_delta):
    """Keep changed center, square endpoints and widths internally consistent."""
    center = value(certificate["center"]["real"]) + real_delta
    certificate["center"]["real"] = ratio(center)
    radius = value(certificate["radius"])
    certificate["square"]["real"] = {
        "lower": ratio(center - radius), "upper": ratio(center + radius),
        "width": ratio(2 * radius),
    }


class ZetaEMContract(unittest.TestCase):
    modules = {}
    successes = {}

    def module(self, name):
        path = ROOT / (name + ".py")
        self.assertTrue(path.is_file(), "missing module: " + path.name)
        if name not in self.modules:
            spec = importlib.util.spec_from_file_location(name, path)
            self.assertIsNotNone(spec)
            self.assertIsNotNone(spec.loader)
            module = importlib.util.module_from_spec(spec)
            sys.modules[name] = module
            spec.loader.exec_module(module)
            self.modules[name] = module
        return self.modules[name]

    def run_point(self, real=Q(1, 2), imag=Q(0), delta=Q(1, 2), **limits):
        producer = self.module("zeta_em")
        chosen = dict(LIMITS)
        chosen.update(limits)
        return producer.certify_point(real, imag, delta, **chosen)

    def success(self, real=Q(1, 2), imag=Q(0), delta=Q(1, 2)):
        self.module("zeta_em")
        key = (real, imag, delta)
        if key not in self.successes:
            result = self.run_point(real, imag, delta)
            self.assertEqual(result["status"], "success", result)
            self.successes[key] = result
        return copy.deepcopy(self.successes[key])

    def verify(self, result, **limits):
        checker = self.module("independent_replay_zeta_em")
        chosen = dict(LIMITS)
        chosen.update(limits)
        return checker.verify_result(result, **chosen)

    def parsed(self, raw, *, max_record_bytes=2000000, max_parse_bits=131072):
        checker = self.module("independent_replay_zeta_em")
        with tempfile.TemporaryDirectory(dir=os.environ.get("OMEGA_EM_TEST_TMP")) as folder:
            path = Path(folder) / "record.json"
            path.write_bytes(raw)
            before = hashlib.sha256(raw).hexdigest()
            result = checker.load_result(path, max_record_bytes=max_record_bytes,
                                         max_parse_bits=max_parse_bits)
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), before)
            return result

    def test_exact_domain_rejects_approximate_or_invalid_inputs(self):
        producer = self.module("zeta_em")
        invalid = [
            (0.5, Q(0), Q(1)), (Q(1, 2), complex(0, 1), Q(1)),
            (True, Q(0), Q(1)), (Q(0), Q(0), Q(1)),
            (Q(1), Q(0), Q(1)), (Q(1, 2), Q(0), Q(0)),
            (Q(1, 2), Q(0), Q(-1)),
        ]
        for args in invalid:
            with self.subTest(args=args), self.assertRaises(ValueError):
                producer.certify_point(*args, **LIMITS)
        for key, bad in [("max_order", True), ("max_terms", 0), ("max_bits", 1.5)]:
            limits = dict(LIMITS)
            limits[key] = bad
            with self.subTest(limit=key), self.assertRaises(ValueError):
                producer.certify_point(Q(1, 2), Q(0), Q(1), **limits)

    def test_closed_strip_endpoints_and_conjugation(self):
        for real in (Q(1, 8), Q(7, 8)):
            result = self.success(real, Q(0), Q(1))
            self.assertLessEqual(value(result["certificate"]["radius"]), 1)
        positive = self.success(Q(1, 2), Q(1), Q(1))["certificate"]
        negative = self.success(Q(1, 2), Q(-1), Q(1))["certificate"]
        self.assertEqual(value(positive["center"]["real"]),
                         value(negative["center"]["real"]))
        self.assertEqual(value(positive["center"]["imag"]),
                         -value(negative["center"]["imag"]))
        self.assertEqual(positive["radius"], negative["radius"])

    def test_complete_certificate_formula_bookkeeping(self):
        result = self.success()
        self.assertEqual(set(result), {"schema", "status", "reason", "stoppedPhase",
                                      "limits", "ledger", "certificate", "metadata"})
        self.assertEqual(result["schema"], "omega.rational-em.point-result.v1")
        self.assertIsNone(result["reason"])
        self.assertEqual(result["stoppedPhase"], "complete")
        cert = result["certificate"]
        self.assertEqual(set(cert), {"schema", "algorithm", "input", "limits", "ledger",
                                    "producer", "order", "bernoulli", "pochhammer",
                                    "coefficient", "terms", "center", "radius", "square"})
        self.assertEqual(cert["schema"], "omega.rational-em.point-certificate.v1")
        self.assertEqual(cert["algorithm"], "em-strip-firstpass-p-dyadiclog-degree-v1")
        p, n = cert["order"]["P"], cert["order"]["N"]
        delta = value(cert["input"]["delta"])
        height = value(cert["order"]["T"])
        self.assertEqual(height, abs(value(cert["input"]["s_im"])))
        self.assertEqual(n, -(-(height + 2*p + 1).numerator //
                              (height + 2*p + 1).denominator))
        self.assertEqual(value(cert["order"]["E"]), Q(4*n, p*36**p))
        for earlier in range(1, p):
            target = height + 2*earlier + 1
            earlier_n = -(-target.numerator // target.denominator)
            self.assertGreater(Q(4*earlier_n, earlier*36**earlier), delta/2)
        self.assertLessEqual(value(cert["order"]["E"]), delta/2)
        self.assertEqual(value(cert["order"]["theta"]), delta/(18*n))
        self.assertEqual(len(cert["bernoulli"]), 2*p + 1)
        self.assertEqual([value(x) for x in cert["bernoulli"][:5]],
                         [Q(1), Q(-1, 2), Q(1, 6), Q(0), Q(-1, 30)])
        self.assertEqual(len(cert["pochhammer"]), 2*p + 1)
        self.assertEqual([row["n"] for row in cert["terms"]], list(range(1, n+1)))
        first = cert["terms"][0]
        self.assertIsNone(first["log"])
        self.assertIsNone(first["taylor"])
        self.assertEqual(first["value"], {"real": ratio(1), "imag": ratio(0)})
        coefficient = cert["coefficient"]
        squared = sum(value(coefficient["value"][part])**2 for part in ("real", "imag"))
        self.assertEqual(value(coefficient["normSquared"]), squared)
        self.assertLessEqual(squared, (8*n + 1)**2)
        radius = value(cert["radius"])
        self.assertEqual(radius, value(cert["order"]["E"]) + 9*n*value(cert["order"]["theta"]))
        self.assertLessEqual(radius, delta)
        for part in ("real", "imag"):
            center = value(cert["center"][part])
            square = cert["square"][part]
            self.assertEqual(value(square["lower"]), center-radius)
            self.assertEqual(value(square["upper"]), center+radius)
            self.assertEqual(value(square["width"]), 2*radius)
        ledger = result["ledger"]
        expected = {
            "orderCandidates": p, "bernoulliSummands": p*(2*p+1),
            "emSummands": n-1+p,
            "logSummands": sum(4*row["log"]["M"]-2 for row in cert["terms"][1:]),
            "tailCandidates": sum(row["taylor"]["K"]+1 for row in cert["terms"][1:]),
            "taylorTerms": sum(row["taylor"]["K"]+1 for row in cert["terms"][1:]),
        }
        expected["total"] = sum(expected.values())
        self.assertEqual(ledger, expected)
        self.assertEqual(cert["ledger"], ledger)
        self.assertEqual(cert["limits"], result["limits"])
        self.assertLessEqual(ledger["total"], result["limits"]["max_terms"])
        self.assertEqual(cert["producer"], {"file": "zeta_em.py", "sha256":
                         hashlib.sha256((ROOT/"zeta_em.py").read_bytes()).hexdigest()})
        self.assertEqual(json.loads(json.dumps(result)), result)

    def test_negative_real_value_uses_signed_complex_division(self):
        cert = self.success()["certificate"]
        self.assertLess(value(cert["square"]["real"]["upper"]), 0)
        self.assertEqual(value(cert["center"]["imag"]), 0)

    def test_success_can_return_an_enclosure_containing_zero(self):
        cert = self.success(Q(1, 2), Q(0), Q(128))["certificate"]
        for part in ("real", "imag"):
            self.assertLessEqual(value(cert["square"][part]["lower"]), 0)
            self.assertGreaterEqual(value(cert["square"][part]["upper"]), 0)
        # This rational point is not asserted to be an exact zeta zero.

    def test_caps_never_fabricate_a_converged_certificate(self):
        refused = self.run_point(imag=Q(1000), max_terms=8)
        self.assertEqual(refused["status"], "resource_refused")
        self.assertEqual(refused["reason"], "max_terms")
        self.assertEqual(refused["stoppedPhase"], "admission")
        exhausted = self.run_point(delta=Q(1, 10000), max_order=1)
        self.assertEqual(exhausted["status"], "unverified")
        self.assertEqual(exhausted["reason"], "max_order")
        bit_limited = self.run_point(delta=Q(1), max_order=1, max_terms=7, max_bits=4)
        self.assertEqual(bit_limited["status"], "unverified")
        self.assertEqual(bit_limited["reason"], "max_bits")
        for result in (refused, exhausted, bit_limited):
            self.assertIsNone(result["certificate"])
            self.assertEqual(result["ledger"]["total"],
                             sum(result["ledger"][key] for key in LEDGER))
            self.assertLessEqual(result["ledger"]["total"], result["limits"]["max_terms"])

    def test_independent_replay_accepts_fresh_utc_and_record_hash(self):
        result = self.success()
        first_raw = json.dumps(result, sort_keys=True).encode("utf-8")
        result["metadata"]["utc"] = "2040-01-02T03:04:05Z"
        second_raw = json.dumps(result, sort_keys=True).encode("utf-8")
        self.assertNotEqual(hashlib.sha256(first_raw).hexdigest(),
                            hashlib.sha256(second_raw).hexdigest())
        for raw in (first_raw, second_raw):
            replay = self.verify(self.parsed(raw))
            self.assertEqual(replay["status"], "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY")

    def test_internally_consistent_center_damage_is_rejected(self):
        result = self.success()
        self.assertEqual(self.verify(result)["status"], "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY")
        change_square(result["certificate"], Q(1, 10))
        with self.assertRaises(ValueError):
            self.verify(result)

    def test_wrong_bernoulli_and_incomplete_term_table_are_rejected(self):
        result = self.success()
        self.verify(result)
        damaged = copy.deepcopy(result)
        damaged["certificate"]["bernoulli"][4] = ratio(Q(1, 30))
        with self.assertRaises(ValueError):
            self.verify(damaged)
        damaged = copy.deepcopy(result)
        damaged["certificate"]["terms"].pop()
        with self.assertRaises(ValueError):
            self.verify(damaged)

    def test_sound_stricter_result_is_noncanonical_for_wider_delta(self):
        strict = self.success(delta=Q(1, 100))
        wide = self.success(delta=Q(1))
        self.verify(strict)
        self.assertGreater(strict["certificate"]["order"]["P"],
                           wide["certificate"]["order"]["P"])
        self.assertLessEqual(value(strict["certificate"]["radius"]), 1)
        # The unchanged strict square remains a sound enclosure within delta=1.
        # Only its canonical first-P assertion for the new input is false.
        strict["certificate"]["input"]["delta"] = ratio(1)
        with self.assertRaisesRegex(ValueError, "noncanonical"):
            self.verify(strict)

    def test_later_log_stage_gets_noncanonical_diagnostic(self):
        result = self.success()
        self.verify(result)
        result["certificate"]["terms"][1]["log"]["M"] *= 2
        # Canonical M is checked from input-derived bounds before saved partials.
        with self.assertRaisesRegex(ValueError, "noncanonical"):
            self.verify(result)

    def test_later_taylor_degree_gets_noncanonical_diagnostic(self):
        result = self.success()
        self.verify(result)
        result["certificate"]["terms"][1]["taylor"]["K"] += 1
        # This exercises validation order, not a complete alternative proof.
        with self.assertRaisesRegex(ValueError, "noncanonical"):
            self.verify(result)

    def test_integer_and_hex_tokens_are_guarded_before_conversion(self):
        self.module("independent_replay_zeta_em")
        # Actual 10000 uses fewer than 16 bits; the fixed 4-bits/digit guard
        # deliberately refuses this five-digit token before int construction.
        with self.assertRaisesRegex(ValueError, "integer_token_bits"):
            self.parsed(b'{"P":10000}', max_parse_bits=16)
        payload = b'{"num_hex":"0x' + b'1'*100 + b'","den_hex":"0x1"}'
        with self.assertRaisesRegex(ValueError, "fraction_token_bits"):
            self.parsed(payload, max_parse_bits=16)

    def test_float_constants_and_duplicate_json_keys_are_rejected(self):
        self.module("independent_replay_zeta_em")
        for token in (b'1.0', b'1e3'):
            with self.subTest(token=token), self.assertRaisesRegex(ValueError, "json_float"):
                self.parsed(b'{"x":'+token+b'}')
        for token in (b'NaN', b'Infinity', b'-Infinity'):
            with self.subTest(token=token), self.assertRaisesRegex(ValueError, "json_constant"):
                self.parsed(b'{"x":'+token+b'}')
        with self.assertRaisesRegex(ValueError, "duplicate_key"):
            self.parsed(b'{"x":1,"x":2}')

    def test_bounded_read_precedes_decode_and_utf8_is_strict(self):
        self.module("independent_replay_zeta_em")
        with self.assertRaisesRegex(ValueError, "record_bytes"):
            self.parsed(b'\xff'*100, max_record_bytes=8)
        with self.assertRaisesRegex(ValueError, "utf8"):
            self.parsed(b'\xff', max_record_bytes=8)

    def test_checker_uses_its_own_caps_and_non_success_has_no_proof(self):
        result = self.success()
        with self.assertRaises(ValueError):
            self.verify(result, max_order=1)
        result = self.run_point(delta=Q(1, 10000), max_order=1)
        self.assertEqual(self.verify(result)["status"], "NO_ANALYTIC_CERTIFICATE")

    def test_checker_source_does_not_import_or_execute_a_producer(self):
        path = ROOT/"independent_replay_zeta_em.py"
        self.assertTrue(path.is_file(), "missing module: " + path.name)
        tree = ast.parse(path.read_text(encoding="utf-8"))
        forbidden = {"zeta_em", "scalar_intervals", "importlib", "runpy", "subprocess"}
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                self.assertFalse(forbidden.intersection(alias.name.split(".")[0]
                                                        for alias in node.names))
            if isinstance(node, ast.ImportFrom):
                self.assertNotIn((node.module or "").split(".")[0], forbidden)
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                self.assertNotIn(node.func.id, {"exec", "eval", "__import__"})


if __name__ == "__main__":
    unittest.main(verbosity=2)
