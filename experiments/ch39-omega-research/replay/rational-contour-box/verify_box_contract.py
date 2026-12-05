"""Preimplementation public behavior contracts for the rational contour box.

No new application is imported until an individual test asserts its source is
present. Run only under the separately authorized observer, with an existing
OMEGA_BOX_TEST_TMP directory for disposable parser/dependency fixtures.
"""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest


sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
POINT = ROOT.parent / "rational-em-zeta"
LIMITS = {"max_order": 8, "max_point_terms": 50000,
          "max_geometry_ops": 64, "max_bits": 131072}
DEPENDENCIES = {
    "pointPackageCommit": "2a72926c8b378b5ce7d16c12d2195dfc55b8fc89",
    "pointProducerSHA256": "4ca2695c08ff2a5618ea6b29cf99c4a79c20a961f45f6b06a768b717fd960a7f",
    "pointCheckerSHA256": "c711a640045ae009659bbc327321a66527d77f68e32a8d3991700350ce30a499",
}
POINT_PASS = "PASS_CONDITIONAL_PAPER_RATIONAL_REPLAY"
BOX_PASS = "PASS_CONDITIONAL_PAPER_BOX_REPLAY"
CATEGORIES = ("domainComparisons", "midpointOps", "spanOps", "heightOps",
              "derivativeOps", "pointBindings", "radiusOps", "imageOps",
              "zeroComparisons")
COUNTS = (5, 4, 4, 3, 2, 7, 2, 6, 4)
DEFAULT_POINT = (Q(1, 2), Q(1, 2), Q(0), Q(0), Q(1, 2))
CROSSING = (Q(3, 8), Q(5, 8), Q(-1), Q(1), Q(1, 2))


def ratio(number):
    number = Q(number)
    return {"num_hex": hex(number.numerator), "den_hex": hex(number.denominator)}


def value(saved):
    return Q(int(saved["num_hex"], 16), int(saved["den_hex"], 16))


def geometry_prefix(total):
    """Independent finite schedule fixture, not a simulated stopping history."""
    remaining = total
    ledger = {}
    for category, count in zip(CATEGORIES, COUNTS):
        charged = min(count, remaining)
        ledger[category] = charged
        remaining -= charged
    if remaining or total < 0:
        raise AssertionError("invalid test prefix")
    ledger["total"] = total
    return ledger


def point_diagnostic(result, replay_status):
    return {key: copy.deepcopy(result[key])
            for key in ("status", "reason", "stoppedPhase", "ledger")} | {
                "replayStatus": replay_status}


def not_called():
    return {"status": "not_called", "reason": None, "stoppedPhase": None,
            "ledger": None, "replayStatus": "not_called"}


def coordinate_interval(lower, upper):
    return {"lower": ratio(lower), "upper": ratio(upper), "width": ratio(upper-lower)}


def exclusion(square):
    real, imag = square["real"], square["imag"]
    outside = (value(real["lower"]) > 0 or value(real["upper"]) < 0
               or value(imag["lower"]) > 0 or value(imag["upper"]) < 0)
    return "excluded" if outside else "not_excluded"


def reimage(certificate, radius):
    """Keep all downstream display fields consistent for a semantic mutation."""
    center = certificate["point_result"]["certificate"]["center"]
    certificate["geometry"]["R"] = ratio(radius)
    certificate["square"] = {
        part: coordinate_interval(value(center[part])-radius,
                                  value(center[part])+radius)
        for part in ("real", "imag")
    }
    certificate["zero_status"] = exclusion(certificate["square"])


class BoxContract(unittest.TestCase):
    modules = {}
    successes = {}
    point_successes = {}

    def module(self, name, folder=ROOT):
        path = Path(folder) / (name + ".py")
        self.assertTrue(path.is_file(), "missing module: " + path.name)
        key = str(path.resolve())
        if key not in self.modules:
            unique = "_box_contract_" + hashlib.sha256(key.encode()).hexdigest()[:24]
            spec = importlib.util.spec_from_file_location(unique, path)
            self.assertIsNotNone(spec)
            self.assertIsNotNone(spec.loader)
            module = importlib.util.module_from_spec(spec)
            sys.modules[unique] = module
            spec.loader.exec_module(module)
            self.modules[key] = module
        return self.modules[key]

    def point_module(self, name):
        for filename, field in (
                ("zeta_em.py", "pointProducerSHA256"),
                ("independent_replay_zeta_em.py", "pointCheckerSHA256")):
            path = POINT / filename
            self.assertTrue(path.is_file(), "missing point dependency: " + filename)
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),
                             DEPENDENCIES[field])
        return self.module(name, POINT)

    def run_box(self, args=DEFAULT_POINT, **limits):
        producer = self.module("zeta_box")
        chosen = dict(LIMITS)
        chosen.update(limits)
        return producer.certify_box(*args, **chosen)

    def success(self, args=DEFAULT_POINT, **limits):
        self.module("zeta_box")
        chosen = dict(LIMITS)
        chosen.update(limits)
        key = (tuple(args), tuple(sorted(chosen.items())))
        if key not in self.successes:
            record = self.run_box(args, **chosen)
            self.assertEqual(record["status"], "success", record)
            self.successes[key] = copy.deepcopy(record)
        return copy.deepcopy(self.successes[key])

    def run_point(self, real=Q(1, 2), imag=Q(0), delta=Q(1, 2), **limits):
        producer = self.point_module("zeta_em")
        chosen = {"max_order": LIMITS["max_order"],
                  "max_terms": LIMITS["max_point_terms"],
                  "max_bits": LIMITS["max_bits"]}
        chosen.update(limits)
        return producer.certify_point(real, imag, delta, **chosen)

    def point_success(self, real=Q(1, 2), imag=Q(0), delta=Q(1, 2)):
        key = (real, imag, delta)
        if key not in self.point_successes:
            record = self.run_point(real, imag, delta)
            self.assertEqual(record["status"], "success", record)
            self.point_successes[key] = copy.deepcopy(record)
        return copy.deepcopy(self.point_successes[key])

    def point_verify(self, record):
        return self.point_module("independent_replay_zeta_em").verify_result(
            record, max_order=LIMITS["max_order"],
            max_terms=LIMITS["max_point_terms"], max_bits=LIMITS["max_bits"])

    def verify(self, record, **limits):
        checker = self.module("independent_replay_box")
        chosen = dict(LIMITS)
        chosen.update(limits)
        return checker.verify_box_result(record, **chosen)

    def temp_root(self):
        supplied = os.environ.get("OMEGA_BOX_TEST_TMP")
        self.assertIsNotNone(supplied, "OMEGA_BOX_TEST_TMP must be supplied by the observer")
        base = Path(supplied)
        self.assertTrue(base.is_dir(), "OMEGA_BOX_TEST_TMP must already exist")
        return base

    def parsed(self, raw, *, max_record_bytes=4000000, max_parse_bits=131072,
               checker=None):
        checker = checker or self.module("independent_replay_box")
        with tempfile.TemporaryDirectory(dir=self.temp_root(), prefix="box-json-") as name:
            path = Path(name) / "record.json"
            path.write_bytes(raw)
            before = hashlib.sha256(raw).hexdigest()
            parsed = checker.load_box_result(
                path, max_record_bytes=max_record_bytes, max_parse_bits=max_parse_bits)
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), before)
            return parsed

    def assert_no_point(self, record, reason, phase, total):
        self.assertEqual(record["status"], "resource_refused")
        self.assertEqual(record["reason"], reason)
        self.assertEqual(record["stoppedPhase"], phase)
        self.assertEqual(record["geometryLedger"], geometry_prefix(total))
        self.assertEqual(record["pointDiagnostic"], not_called())
        self.assertIsNone(record["certificate"])

    def assert_success(self, record):
        self.assertEqual(set(record), {"schema", "status", "reason", "stoppedPhase",
                                      "limits", "geometryLedger", "pointDiagnostic",
                                      "certificate", "metadata"})
        self.assertEqual(record["schema"], "omega.rational-contour-box.result.v1")
        self.assertEqual(record["status"], "success")
        self.assertIsNone(record["reason"])
        self.assertEqual(record["stoppedPhase"], "complete")
        self.assertEqual(record["geometryLedger"], geometry_prefix(37))
        cert = record["certificate"]
        self.assertEqual(set(cert), {"schema", "algorithm", "input", "limits",
                                    "geometryLedger", "dependencies", "producer",
                                    "point_result", "geometry", "square", "zero_status"})
        self.assertEqual(cert["schema"], "omega.rational-contour-box.certificate.v1")
        self.assertEqual(cert["algorithm"], "midpoint-eta-cauchy-inner-strip-v1")
        self.assertEqual(cert["limits"], record["limits"])
        self.assertEqual(cert["geometryLedger"], record["geometryLedger"])
        self.assertEqual(cert["dependencies"], DEPENDENCIES)
        self.assertEqual(cert["producer"], {"file": "zeta_box.py", "sha256":
                         hashlib.sha256((ROOT/"zeta_box.py").read_bytes()).hexdigest()})
        child = cert["point_result"]
        self.assertEqual(child["status"], "success")
        self.assertEqual(self.point_verify(child)["status"], POINT_PASS)
        self.assertEqual(record["pointDiagnostic"], point_diagnostic(child, POINT_PASS))
        self.assertEqual(child["limits"], {
            "max_order": record["limits"]["max_order"],
            "max_terms": record["limits"]["max_point_terms"],
            "max_bits": record["limits"]["max_bits"]})
        self.assertEqual(set(cert["input"]), {"a", "b", "c", "d", "delta"})
        self.assertEqual(set(cert["geometry"]), {"midpoint", "T", "h", "L",
                                               "pointRadius", "R"})
        a, b, c, d, delta = (value(cert["input"][key])
                             for key in ("a", "b", "c", "d", "delta"))
        midpoint = ((a+b)/2, (c+d)/2)
        height, span = max(abs(c), abs(d)), (b-a+d-c)/2
        derivative = 1024*height+1152
        geom = cert["geometry"]
        self.assertEqual(geom["midpoint"], {"real": ratio(midpoint[0]),
                                           "imag": ratio(midpoint[1])})
        self.assertEqual(value(geom["T"]), height)
        self.assertEqual(value(geom["h"]), span)
        self.assertEqual(value(geom["L"]), derivative)
        self.assertEqual(child["certificate"]["input"], {
            "s_re": ratio(midpoint[0]), "s_im": ratio(midpoint[1]), "delta": ratio(delta)})
        radius = value(child["certificate"]["radius"])
        self.assertLessEqual(radius, delta)
        self.assertEqual(value(geom["pointRadius"]), radius)
        inflated = radius+derivative*span
        self.assertEqual(value(geom["R"]), inflated)
        for part in ("real", "imag"):
            center = value(child["certificate"]["center"][part])
            self.assertEqual(cert["square"][part],
                             coordinate_interval(center-inflated, center+inflated))
        self.assertEqual(cert["zero_status"], exclusion(cert["square"]))
        self.assertEqual(self.verify(record)["status"], BOX_PASS)
        self.assertEqual(json.loads(json.dumps(record)), record)

    def diagnostic_record(self, status, reason, phase, total, diagnostic,
                          max_geometry_ops=64):
        limits = dict(LIMITS)
        limits["max_geometry_ops"] = max_geometry_ops
        return {"schema": "omega.rational-contour-box.result.v1",
                "status": status, "reason": reason, "stoppedPhase": phase,
                "limits": limits, "geometryLedger": geometry_prefix(total),
                "pointDiagnostic": copy.deepcopy(diagnostic), "certificate": None,
                "metadata": {"utc": None}}

    def test_01_degenerate_point_exact_square_and_full_ledger(self):
        self.module("zeta_box")
        record = self.success()
        self.assert_success(record)
        cert = record["certificate"]
        self.assertEqual(value(cert["geometry"]["h"]), 0)
        self.assertEqual(value(cert["geometry"]["T"]), 0)
        self.assertEqual(value(cert["geometry"]["L"]), 1152)
        self.assertEqual(cert["geometry"]["R"], cert["geometry"]["pointRadius"])
        self.assertEqual(cert["square"], cert["point_result"]["certificate"]["square"])

    def test_02_closed_inner_strip_types_and_domain(self):
        producer = self.module("zeta_box")
        admitted = [
            (Q(1, 4), Q(1, 4), Q(0), Q(0), Q(1, 2)),
            (Q(3, 4), Q(3, 4), Q(0), Q(0), Q(1, 2)),
            (Q(1, 4), Q(3, 4), Q(0), Q(0), Q(1, 2)),
            (Q(1, 2), Q(1, 2), Q(-1), Q(1), Q(1, 2)),
            (Q(3, 8), Q(5, 8), Q(-2), Q(-1), Q(1, 2)),
        ]
        for args in admitted:
            with self.subTest(args=args):
                self.assert_success(self.success(args))
        invalid_domain = [
            (Q(1, 8), Q(1, 2), 0, 0, 1),
            (Q(1, 2), Q(7, 8), 0, 0, 1),
            (Q(3, 4), Q(1, 4), 0, 0, 1),
            (Q(1, 2), Q(1, 2), 1, -1, 1),
            (Q(1, 2), Q(1, 2), 0, 0, 0),
            (Q(1, 2), Q(1, 2), 0, 0, -1),
        ]
        for args in invalid_domain:
            with self.subTest(domain=args), self.assertRaisesRegex(ValueError, "box_domain"):
                producer.certify_box(*args, **LIMITS)
        for index, bad in ((0, 0.5), (1, True), (2, complex(0, 1)), (4, False)):
            args = list(DEFAULT_POINT)
            args[index] = bad
            with self.subTest(input=index), self.assertRaisesRegex(ValueError, "box_input"):
                producer.certify_box(*args, **LIMITS)
        for key, bad in (("max_order", True), ("max_point_terms", 0),
                         ("max_geometry_ops", -1), ("max_bits", 1.5)):
            limits = dict(LIMITS)
            limits[key] = bad
            with self.subTest(limit=key), self.assertRaisesRegex(ValueError, "box_limit"):
                producer.certify_box(*DEFAULT_POINT, **limits)

    def test_03_crossing_heights_use_box_height_not_child_height(self):
        self.module("zeta_box")
        record = self.success(CROSSING)
        self.assert_success(record)
        cert = record["certificate"]
        self.assertEqual(value(cert["geometry"]["T"]), 1)
        self.assertEqual(value(cert["geometry"]["h"]), Q(9, 8))
        self.assertEqual(value(cert["geometry"]["L"]), 2176)
        self.assertEqual(value(cert["geometry"]["R"]),
                         value(cert["geometry"]["pointRadius"])+2448)
        self.assertEqual(value(cert["point_result"]["certificate"]["order"]["T"]), 0)
        for interval in cert["square"].values():
            self.assertLessEqual(value(interval["lower"]), 0)
            self.assertGreaterEqual(value(interval["upper"]), 0)
        self.assertEqual(cert["zero_status"], "not_excluded")

    def test_04_one_excluding_coordinate_suffices_without_short_circuit_charges(self):
        self.module("zeta_box")
        record = self.success()
        self.assert_success(record)
        square = record["certificate"]["square"]
        self.assertLess(value(square["real"]["upper"]), 0)
        self.assertLessEqual(value(square["imag"]["lower"]), 0)
        self.assertGreaterEqual(value(square["imag"]["upper"]), 0)
        self.assertEqual(record["certificate"]["zero_status"], "excluded")
        self.assertEqual(record["geometryLedger"]["zeroComparisons"], 4)

    def test_05_exact_zero_touching_boundary_is_not_excluded(self):
        self.module("zeta_box")
        child = self.point_success()
        self.assertEqual(self.point_verify(child)["status"], POINT_PASS)
        center = value(child["certificate"]["center"]["real"])
        radius = value(child["certificate"]["radius"])
        self.assertLess(center, 0)
        h0 = (-center-radius)/1152
        self.assertGreater(h0, 0)
        self.assertLessEqual(h0, Q(1, 4))
        args = (Q(1, 2)-h0, Q(1, 2)+h0, Q(0), Q(0), Q(1, 2))
        record = self.success(args)
        self.assert_success(record)
        cert = record["certificate"]
        self.assertEqual(value(cert["geometry"]["h"]), h0)
        self.assertEqual(value(cert["geometry"]["R"]), -center)
        self.assertEqual(value(cert["square"]["real"]["upper"]), 0)
        self.assertEqual(cert["zero_status"], "not_excluded")

    def test_06_wide_success_may_contain_zero_without_proving_a_root(self):
        self.module("zeta_box")
        record = self.success((Q(1, 2), Q(1, 2), 0, 0, 128))
        self.assert_success(record)
        self.assertEqual(record["certificate"]["zero_status"], "not_excluded")
        self.assertEqual(value(record["certificate"]["geometry"]["h"]), 0)

    def test_07_input_or_limit_bits_precede_invalid_domain_classification(self):
        self.module("zeta_box")
        for bad_a in (Q(1, 1 << 40), Q(1 << 40)):
            args = (bad_a, Q(1, 2), 1, -1, Q(1, 2))
            with self.subTest(a=bad_a):
                record = self.run_box(args, max_bits=16)
                self.assert_no_point(record, "max_bits", "admission", 0)
        record = self.run_box((0, Q(1, 2), 0, 0, 1),
                              max_order=1 << 40, max_bits=16)
        self.assert_no_point(record, "max_bits", "admission", 0)

    def test_08_hardcoded_constants_are_admitted_before_geometry(self):
        self.module("zeta_box")
        record = self.run_box(max_order=1, max_point_terms=32, max_bits=10)
        self.assert_no_point(record, "max_bits", "constants", 0)

    def test_09_work_before_bits_and_zero_product_retains_complete_preflight(self):
        self.module("zeta_box")
        args = (Q(1, 2), Q(1, 2), -64, 64, Q(1, 2))
        work_stop = self.run_box(args, max_geometry_ops=16, max_bits=16)
        self.assert_no_point(work_stop, "max_geometry_ops", "derivative", 16)
        bit_stop = self.run_box(args, max_geometry_ops=17, max_bits=16)
        self.assert_no_point(bit_stop, "max_bits", "derivative", 16)
        # bits(1024)+bits(0)=11+1 exceeds11 even though the product is zero.
        zero_stop = self.run_box(max_point_terms=1024, max_bits=11)
        self.assert_no_point(zero_stop, "max_bits", "derivative", 16)

    def test_10_earlier_work_stop_precedes_later_domain_violation(self):
        producer = self.module("zeta_box")
        args = (Q(1, 2), Q(1, 2), 1, 0, Q(1, 2))
        with self.assertRaisesRegex(ValueError, "box_domain"):
            producer.certify_box(*args, **LIMITS)
        early = self.run_box(args, max_geometry_ops=3)
        self.assert_no_point(early, "max_geometry_ops", "domain", 3)

    def test_11_cap18_really_calls_and_replays_point_before_later_stop(self):
        self.module("zeta_box")
        before_point = self.run_box(max_geometry_ops=17)
        self.assert_no_point(before_point, "max_geometry_ops", "derivative", 17)
        after_point = self.run_box(max_geometry_ops=18)
        self.assertEqual(after_point["status"], "unverified")
        self.assertEqual(after_point["reason"], "max_geometry_ops")
        self.assertEqual(after_point["stoppedPhase"], "point_validation")
        self.assertEqual(after_point["geometryLedger"], geometry_prefix(18))
        self.assertEqual(after_point["pointDiagnostic"],
                         point_diagnostic(self.point_success(), POINT_PASS))
        self.assertIsNone(after_point["certificate"])

    def test_12_nested_refusal_wins_over_unattempted_operation19(self):
        self.module("zeta_box")
        args = (Q(1, 2), Q(1, 2), 0, 0, Q(1, 10000))
        record = self.run_box(args, max_order=1, max_geometry_ops=18)
        child = self.run_point(delta=Q(1, 10000), max_order=1)
        self.assertEqual(self.point_verify(child)["status"], "NO_ANALYTIC_CERTIFICATE")
        self.assertEqual(record["status"], "unverified")
        self.assertEqual(record["reason"], "point_max_order")
        self.assertEqual(record["stoppedPhase"], "point")
        self.assertEqual(record["geometryLedger"], geometry_prefix(18))
        self.assertEqual(record["pointDiagnostic"],
                         point_diagnostic(child, "NO_ANALYTIC_CERTIFICATE"))
        self.assertIsNone(record["certificate"])

    def test_13_checker_owned_caps_do_not_inherit_larger_record_budgets(self):
        self.module("independent_replay_box")
        record = self.success(max_geometry_ops=37)
        self.assertEqual(self.verify(record, max_geometry_ops=37)["status"], BOX_PASS)
        for limits in ({"max_geometry_ops": 36}, {"max_order": 7},
                       {"max_point_terms": 49999}, {"max_bits": 131071},
                       {"max_geometry_ops": 0}, {"max_bits": True}):
            with self.subTest(caps=limits), self.assertRaises(ValueError):
                self.verify(record, **limits)

    def test_14_consistent_h_zero_image_damage_does_not_cover_original_box(self):
        self.module("independent_replay_box")
        record = self.success(CROSSING)
        self.assertEqual(self.verify(record)["status"], BOX_PASS)
        cert = record["certificate"]
        self.assertEqual(self.point_verify(cert["point_result"])["status"], POINT_PASS)
        cert["geometry"]["h"] = ratio(0)
        reimage(cert, value(cert["geometry"]["pointRadius"]))
        self.assertEqual(record["geometryLedger"], geometry_prefix(37))
        with self.assertRaises(ValueError):
            self.verify(record)

    def test_15_false_exclusion_and_boolean_zero_flag_are_rejected(self):
        self.module("independent_replay_box")
        record = self.success(CROSSING)
        self.assertEqual(self.verify(record)["status"], BOX_PASS)
        self.assertEqual(record["certificate"]["zero_status"], "not_excluded")
        record["certificate"]["zero_status"] = "excluded"
        with self.assertRaises(ValueError):
            self.verify(record)
        record["certificate"]["zero_status"] = True
        with self.assertRaises(ValueError):
            self.verify(record)
        with self.assertRaisesRegex(ValueError, "json_bool"):
            self.parsed(json.dumps(record).encode("utf-8"))

    def test_16_independently_valid_wrong_midpoint_or_target_fails_binding(self):
        self.module("independent_replay_box")
        for real, imag, delta in ((Q(1, 2), Q(1), Q(1, 2)),
                                   (Q(1, 2), Q(0), Q(1, 4))):
            record = self.success(CROSSING)
            child = self.point_success(real, imag, delta)
            self.assertEqual(self.point_verify(child)["status"], POINT_PASS)
            cert = record["certificate"]
            cert["point_result"] = child
            record["pointDiagnostic"] = point_diagnostic(child, POINT_PASS)
            radius = value(child["certificate"]["radius"])
            cert["geometry"]["pointRadius"] = ratio(radius)
            reimage(cert, radius+value(cert["geometry"]["L"])*value(cert["geometry"]["h"]))
            with self.subTest(point=(real, imag, delta)), \
                    self.assertRaisesRegex(ValueError, "point_binding"):
                self.verify(record)

    def test_17_normal_no_analytic_return_is_not_nested_acceptance(self):
        self.module("independent_replay_box")
        record = self.success(CROSSING)
        refused = self.run_point(delta=Q(1, 10000), max_order=1)
        self.assertEqual(self.point_verify(refused)["status"], "NO_ANALYTIC_CERTIFICATE")
        record["certificate"]["point_result"] = refused
        # Deliberately retain the misleading copied success/PASS diagnostic.
        with self.assertRaisesRegex(ValueError, "nested_not_accepted"):
            self.verify(record)

    def test_18_geometry_ledger_limit_and_source_mutations_are_rejected(self):
        self.module("independent_replay_box")
        original = self.success(CROSSING)
        self.assertEqual(self.verify(original)["status"], BOX_PASS)
        damaged = []
        for field, changed in (("T", Q(0)), ("L", Q(1152)),
                               ("R", value(original["certificate"]["geometry"]["R"])+1),
                               ("pointRadius", value(original["certificate"]["geometry"]["pointRadius"])+1)):
            item = copy.deepcopy(original)
            item["certificate"]["geometry"][field] = ratio(changed)
            damaged.append((field, item))
        for part, field in (("real", "lower"), ("imag", "width")):
            item = copy.deepcopy(original)
            current = value(item["certificate"]["square"][part][field])
            item["certificate"]["square"][part][field] = ratio(current+1)
            damaged.append((part+" "+field, item))
        item = copy.deepcopy(original)
        item["geometryLedger"]["imageOps"] -= 1
        item["geometryLedger"]["zeroComparisons"] += 1
        item["certificate"]["geometryLedger"] = copy.deepcopy(item["geometryLedger"])
        damaged.append(("same-total wrong categories", item))
        item = copy.deepcopy(original)
        item["geometryLedger"]["total"] -= 1
        item["certificate"]["geometryLedger"] = copy.deepcopy(item["geometryLedger"])
        damaged.append(("wrong total", item))
        item = copy.deepcopy(original)
        item["certificate"]["limits"]["max_point_terms"] -= 1
        damaged.append(("copied limit mismatch", item))
        item = copy.deepcopy(original)
        item["limits"]["max_point_terms"] -= 1
        item["certificate"]["limits"] = copy.deepcopy(item["limits"])
        damaged.append(("numeric point mapping", item))
        item = copy.deepcopy(original)
        item["certificate"]["producer"]["sha256"] = "0"*64
        damaged.append(("wrapper hash", item))
        for key in DEPENDENCIES:
            item = copy.deepcopy(original)
            item["certificate"]["dependencies"][key] = "0"*len(DEPENDENCIES[key])
            damaged.append(("dependency "+key, item))
        for label, item in damaged:
            with self.subTest(damage=label), self.assertRaises(ValueError):
                self.verify(item)

    def test_19_public_bounded_loader_fresh_metadata_and_hostile_tokens(self):
        self.module("independent_replay_box")
        record = self.success()
        first = json.dumps(record, sort_keys=True).encode()
        record["metadata"]["utc"] = "2041-02-03T04:05:06Z"
        record["certificate"]["point_result"]["metadata"]["utc"] = "2041-02-03T04:05:07Z"
        second = json.dumps(record, sort_keys=True).encode()
        self.assertNotEqual(hashlib.sha256(first).hexdigest(), hashlib.sha256(second).hexdigest())
        for raw in (first, second):
            self.assertEqual(self.verify(self.parsed(raw))["status"], BOX_PASS)
        # The pinned loader remains generic rather than imposing PointResult.
        self.assertEqual(self.parsed(b'{"portable":"box"}'), {"portable": "box"})
        for token in (b'1.0', b'1e3'):
            with self.subTest(token=token), self.assertRaisesRegex(ValueError, "json_float"):
                self.parsed(b'{"x":'+token+b'}')
        for token in (b'NaN', b'Infinity', b'-Infinity'):
            with self.subTest(token=token), self.assertRaisesRegex(ValueError, "json_constant"):
                self.parsed(b'{"x":'+token+b'}')
        for raw, marker in ((b'{"x":true}', "json_bool"),
                            (b'{"x":1,"x":2}', "duplicate_key"),
                            (b'{"num_hex":"0x00","den_hex":"0x1"}', "fraction")):
            with self.subTest(raw=raw), self.assertRaisesRegex(ValueError, marker):
                self.parsed(raw)
        with self.assertRaisesRegex(ValueError, "integer_token_bits"):
            self.parsed(b'{"P":10000}', max_parse_bits=16)
        with self.assertRaisesRegex(ValueError, "fraction_token_bits"):
            self.parsed(b'{"num_hex":"0x'+b'1'*100+b'","den_hex":"0x1"}',
                        max_parse_bits=16)
        with self.assertRaisesRegex(ValueError, "record_bytes"):
            self.parsed(b'\xff'*100, max_record_bytes=8)
        with self.assertRaisesRegex(ValueError, "utf8"):
            self.parsed(b'\xff', max_record_bytes=8)
        with self.assertRaisesRegex(ValueError, "record_bytes"):
            self.parsed(first, max_record_bytes=len(first)-1)
        malformed = copy.deepcopy(record)
        malformed["unknown"] = 1
        with self.assertRaises(ValueError):
            self.verify(self.parsed(json.dumps(malformed).encode()))
        for key, replacement in (("den_hex", "0x0"), ("num_hex", "-0x0")):
            malformed = copy.deepcopy(record)
            malformed["certificate"]["input"]["a"][key] = replacement
            with self.subTest(rational=key), self.assertRaises(ValueError):
                self.verify(self.parsed(json.dumps(malformed).encode()))
        malformed = copy.deepcopy(record)
        malformed["certificate"]["input"]["a"] = {"num_hex": "0x2", "den_hex": "0x4"}
        with self.assertRaises(ValueError):
            self.verify(self.parsed(json.dumps(malformed).encode()))
        checker = self.module("independent_replay_box")
        for caps in ({"max_record_bytes": 0, "max_parse_bits": 131072},
                     {"max_record_bytes": 1024, "max_parse_bits": True}):
            with tempfile.TemporaryDirectory(dir=self.temp_root(), prefix="box-cap-") as name:
                path = Path(name)/"input.json"
                path.write_bytes(b'{}')
                with self.subTest(caps=caps), self.assertRaises(ValueError):
                    checker.load_box_result(path, **caps)

    def test_20_dependency_mismatch_in_disposable_copies_precedes_import(self):
        self.module("independent_replay_box")
        self.module("zeta_box")
        good = self.success()
        for filename in ("zeta_em.py", "independent_replay_zeta_em.py"):
            for mode in ("missing", "changed"):
                with self.subTest(file=filename, mode=mode), \
                        tempfile.TemporaryDirectory(dir=self.temp_root(), prefix="box-dep-") as name:
                    replay = Path(name)/"replay"
                    copied_box = replay/"rational-contour-box"
                    copied_point = replay/"rational-em-zeta"
                    shutil.copytree(ROOT, copied_box,
                                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
                    shutil.copytree(POINT, copied_point,
                                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
                    path = copied_point/filename
                    if mode == "missing":
                        path.unlink()
                    else:
                        path.write_bytes(path.read_bytes() +
                                         b'\nraise RuntimeError("MISMATCHED_DEPENDENCY_EXECUTED")\n')
                    with self.assertRaisesRegex(ValueError, "dependency_identity"):
                        producer = self.module("zeta_box", copied_box)
                        producer.certify_box(*DEFAULT_POINT, **LIMITS)
                    with self.assertRaisesRegex(ValueError, "dependency_identity"):
                        checker = self.module("independent_replay_box", copied_box)
                        checker.verify_box_result(good, **LIMITS)
                    record_path = Path(name)/"record.json"
                    record_path.write_text(json.dumps(good), encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, "dependency_identity"):
                        checker = self.module("independent_replay_box", copied_box)
                        checker.load_box_result(record_path, max_record_bytes=4000000,
                                                max_parse_bits=131072)
        # Original pinned files remain unchanged after every disposable mutation.
        self.point_module("independent_replay_zeta_em")

    def test_21_non_success_matrix_has_no_box_proof_and_rejects_bad_pairs(self):
        self.module("independent_replay_box")
        successful = self.success()
        success_diag = copy.deepcopy(successful["pointDiagnostic"])
        refused = self.run_point(delta=Q(1, 10000), max_order=1)
        self.assertEqual(self.point_verify(refused)["status"], "NO_ANALYTIC_CERTIFICATE")
        refused_diag = point_diagnostic(refused, "NO_ANALYTIC_CERTIFICATE")
        valid = []
        for phase in ("admission", "constants"):
            valid.append(self.diagnostic_record("resource_refused", "max_bits",
                                                phase, 0, not_called()))
        phase_prefixes = (("domain", 0, 4), ("midpoint", 5, 8),
                          ("span", 9, 12), ("height", 13, 15),
                          ("derivative", 16, 17))
        for phase, first, last in phase_prefixes:
            for prefix in range(first, last+1):
                valid.append(self.diagnostic_record("resource_refused", "max_bits",
                                                    phase, prefix, not_called()))
        valid.append(self.diagnostic_record("resource_refused", "max_geometry_ops",
                                            "domain", 3, not_called(), max_geometry_ops=3))
        valid.append(self.diagnostic_record("unverified", "point_max_order",
                                            "point", 18, refused_diag))
        for reason, child in (
                ("max_terms", self.run_point(max_terms=3)),
                ("max_bits", self.run_point(delta=Q(1), max_order=1,
                                            max_terms=7, max_bits=4))):
            self.assertEqual(child["reason"], reason)
            self.assertEqual(self.point_verify(child)["status"], "NO_ANALYTIC_CERTIFICATE")
            valid.append(self.diagnostic_record(
                "unverified", "point_"+reason, "point", 18,
                point_diagnostic(child, "NO_ANALYTIC_CERTIFICATE")))
        rejected = copy.deepcopy(success_diag)
        rejected["replayStatus"] = "rejected"
        valid.append(self.diagnostic_record("unverified", "point_verification",
                                            "point", 18, rejected))
        inconsistent = copy.deepcopy(refused_diag)
        inconsistent["replayStatus"] = POINT_PASS
        valid.append(self.diagnostic_record("unverified", "point_verification",
                                            "point", 18, inconsistent))
        for phase, first, last in (("point_validation", 18, 24),
                                   ("radius", 25, 26), ("image", 27, 32),
                                   ("zero_status", 33, 36)):
            for prefix in range(first, last+1):
                valid.append(self.diagnostic_record("unverified", "max_bits",
                                                    phase, prefix, success_diag))
            valid.append(self.diagnostic_record("unverified", "max_geometry_ops",
                                                phase, first, success_diag,
                                                max_geometry_ops=first))
        for prefix in range(19, 26):
            valid.append(self.diagnostic_record("unverified", "point_verification",
                                                "point_validation", prefix, success_diag))
        for index, record in enumerate(valid):
            with self.subTest(valid_matrix=index):
                self.assertEqual(self.verify(record)["status"], "NO_BOX_CERTIFICATE")
                self.assertIsNone(record["certificate"])

        bad = []
        item = copy.deepcopy(valid[0])
        item["status"] = "success"
        bad.append(item)
        item = self.diagnostic_record("resource_refused", "max_geometry_ops",
                                      "point", 18, not_called(), max_geometry_ops=18)
        bad.append(item)
        item = self.diagnostic_record("unverified", "point_max_order",
                                      "point", 18, success_diag)
        bad.append(item)
        item = self.diagnostic_record("unverified", "point_verification",
                                      "point", 18, success_diag)
        bad.append(item)
        item = self.diagnostic_record("unverified", "max_bits",
                                      "radius", 25, not_called())
        bad.append(item)
        item = self.diagnostic_record("resource_refused", "max_bits",
                                      "admission", 1, not_called())
        bad.append(item)
        item = self.diagnostic_record("unverified", "max_bits",
                                      "image", 27, success_diag)
        item["geometryLedger"]["domainComparisons"] -= 1
        item["geometryLedger"]["imageOps"] += 1
        bad.append(item)
        item = self.diagnostic_record("unverified", "point_max_order",
                                      "point", 18, refused_diag)
        item["pointDiagnostic"]["status"] = "unknown"
        bad.append(item)
        item = self.diagnostic_record("unverified", "max_bits",
                                      "zero_status", 33, success_diag)
        item["pointDiagnostic"]["ledger"] = None
        bad.append(item)
        for index, record in enumerate(bad):
            with self.subTest(invalid_matrix=index), self.assertRaises(ValueError):
                self.verify(record)

    def test_22_point_diagnostic_order_counter_respects_declared_cap(self):
        self.module("independent_replay_box")
        ledger = dict.fromkeys(("orderCandidates", "bernoulliSummands", "emSummands",
                                "logSummands", "tailCandidates", "taylorTerms", "total"), 0)
        ledger["orderCandidates"] = ledger["total"] = LIMITS["max_order"]
        diagnostic = {"status": "unverified", "reason": "max_order", "stoppedPhase": "order",
                      "ledger": ledger, "replayStatus": "NO_ANALYTIC_CERTIFICATE"}
        record = self.diagnostic_record("unverified", "point_max_order", "point", 18, diagnostic)
        self.assertEqual(self.verify(record)["status"], "NO_BOX_CERTIFICATE")
        damaged = copy.deepcopy(record)
        damaged["pointDiagnostic"]["ledger"]["orderCandidates"] += 1
        damaged["pointDiagnostic"]["ledger"]["total"] += 1
        with self.assertRaisesRegex(ValueError, "order|cap"):
            self.verify(damaged)

    def test_23_producer_rejects_malformed_point_order_diagnostic(self):
        self.module("zeta_box")
        from types import SimpleNamespace
        from unittest.mock import patch
        ledger = dict.fromkeys(("orderCandidates", "bernoulliSummands", "emSummands",
                                "logSummands", "tailCandidates", "taylorTerms", "total"), 0)
        ledger["orderCandidates"] = ledger["total"] = LIMITS["max_order"] + 1
        child = {"schema": "omega.rational-em.point-result.v1", "status": "unverified",
                 "reason": "max_order", "stoppedPhase": "order", "limits": {
                     "max_order": LIMITS["max_order"], "max_terms": LIMITS["max_point_terms"],
                     "max_bits": LIMITS["max_bits"]}, "ledger": ledger,
                 "certificate": None, "metadata": {"utc": None}}
        fake_point = SimpleNamespace(certify_point=lambda *args, **kwargs: child)
        producer = self.module("zeta_box")
        actual_checker = self.point_module("independent_replay_zeta_em")
        # Controlled fault injection at the wrapper's dependency boundary; the
        # public certify_box entry and actual pinned point verifier are used.
        with patch.object(producer, "_public_points", return_value=(fake_point, actual_checker)):
            with self.assertRaisesRegex(ValueError, "point_protocol"):
                producer.certify_box(*DEFAULT_POINT, **LIMITS)

    def _assert_source_cache_is_ignored(self, role):
        import marshal
        import struct
        with tempfile.TemporaryDirectory(dir=self.temp_root(), prefix="box-cache-") as name:
            base = Path(name)
            copied_box, copied_point = base/"rational-contour-box", base/"rational-em-zeta"
            copied_box.mkdir()
            copied_point.mkdir()
            for filename in ("zeta_box.py", "independent_replay_box.py"):
                shutil.copyfile(ROOT/filename, copied_box/filename)
            for filename in ("zeta_em.py", "independent_replay_zeta_em.py"):
                shutil.copyfile(POINT/filename, copied_point/filename)
            target = copied_point/"independent_replay_zeta_em.py"
            pinned = hashlib.sha256(target.read_bytes()).hexdigest()
            self.assertEqual(pinned, DEPENDENCIES["pointCheckerSHA256"])
            sentinel = compile("raise RuntimeError('CONTROLLED_SIDECAR_EXECUTED')\n",
                               str(target), "exec", dont_inherit=True, optimize=0)
            info = target.stat()
            cache = Path(importlib.util.cache_from_source(str(target)))
            cache.parent.mkdir()
            header = importlib.util.MAGIC_NUMBER + struct.pack(
                "<III", 0, int(info.st_mtime) & 0xffffffff, info.st_size & 0xffffffff)
            cache.write_bytes(header + marshal.dumps(sentinel))
            self.assertEqual(hashlib.sha256(target.read_bytes()).hexdigest(), pinned)
            try:
                if role == "checker":
                    checker = self.module("independent_replay_box", copied_box)
                    record_path = base/"generic.json"
                    record_path.write_text('{"marker":"pinned-source"}', encoding="utf-8")
                    self.assertEqual(checker.load_box_result(
                        record_path, max_record_bytes=4096, max_parse_bits=131072),
                        {"marker": "pinned-source"})
                else:
                    producer = self.module("zeta_box", copied_box)
                    observed = producer.certify_box(*DEFAULT_POINT, **LIMITS)
                    self.assertEqual(observed["status"], "success")
            except RuntimeError as error:
                self.assertNotIn("CONTROLLED_SIDECAR_EXECUTED", str(error),
                                 "source hash passed but timestamp-valid sidecar executed")
                raise

    def test_24_checker_executes_pinned_source_despite_valid_sidecar(self):
        self.module("independent_replay_box")
        self._assert_source_cache_is_ignored("checker")

    def test_25_producer_executes_pinned_source_despite_valid_sidecar(self):
        self.module("zeta_box")
        self._assert_source_cache_is_ignored("producer")



if __name__ == "__main__":
    unittest.main(verbosity=2)
