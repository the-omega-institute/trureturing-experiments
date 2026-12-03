"""Replay the archived part and reference, then challenge mixed receipt validation."""

from argparse import ArgumentParser
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import unittest
from unittest.mock import patch

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
CLI = ArgumentParser(description=__doc__)
CLI.add_argument("--sources", type=Path, default=HERE)
CLI.add_argument("--replay-part", action="store_true", help="recompute all windows of the published part 0")
ARGS = CLI.parse_args()
S = run_path(str(HERE / "ch39-hybrid-zero-strip.py"))
VERIFIER = S["Verifier"](ARGS.sources)
GRID = S["GRID"]
METHOD = S["METHOD"]
POLYGON = S["POLYGON"]
BOX = S["BOX"]
load = S["load"]
CERT = load((HERE / "ch39-hybrid-zero-strip-part-000.json").read_bytes())
FILTER_DATA = "ch39-closed-polygon-zeta-filter.json"
FILTER_DATA_HASH = "ff3b96d8104c6664a9515e12f44687d65890584d48e8f08cb6b76f4e344482a4"
ctx.prec, ctx.threads = 192, 1


def altered(edit):
    record = deepcopy(CERT)
    edit(record)
    del record["certificate_sha256"]
    return dict(record, certificate_sha256=S["digest"](record))


class Checks(unittest.TestCase):
    def test_actual_reference_both_count_paths(self):
        scanner = VERIFIER.scanner
        original = scanner.original
        reference = scanner.scan(None, S["REFERENCE"])
        count_only = original["scan_range"](scanner.model, *S["REFERENCE"])
        published = VERIFIER.comparisons[None]
        self.assertEqual(count_only, published["polygon"])
        self.assertEqual(reference["hits"], count_only["hits"])
        self.assertEqual([hit["ordinal"] for hit in reference["hits"]], [original["REFERENCE"]])
        self.assertEqual(reference["summary"]["counted"], 1)
        self.assertEqual(reference["summary"]["isolation_count_calls"], 33)
        self.assertEqual(VERIFIER.validate(reference, reference=True), METHOD)
        with self.assertRaisesRegex(ValueError, "part must be"):
            VERIFIER.assemble([reference])

    def test_closed_components_and_empty_fallback(self):
        data = (ARGS.sources / FILTER_DATA).read_bytes()
        self.assertEqual(sha256(data).hexdigest(), FILTER_DATA_HASH)
        benchmark = load(data)["certificate"]["cases"]["full_strip"]
        ctx.prec, ctx.threads = 192, 1
        scanner = VERIFIER.scanner
        helper = scanner.helper
        strip = tuple(benchmark["height"])
        excluded = next(row for row in benchmark["windows"] if "nonzero" in row)
        fallback = next(row for row in benchmark["windows"] if "counts" in row)
        for row in (excluded, fallback):
            self.assertEqual(helper["classify"](scanner.original, scanner.model, strip, row["ticks"], True), row)
            count = helper["count_window"](scanner.original, scanner.model, strip, *row["ticks"])
            self.assertEqual(count["counts"][0], count["counts"][1])
        name, (low, high) = excluded["nonzero"]
        interval = arb(tuple(low)).union(arb(tuple(high)))
        with ctx.workprec(128):
            for k in (excluded["ticks"][0], sum(excluded["ticks"])//2, excluded["ticks"][1]):
                point = acb(arb(1)/2, helper["tick"](k)).zeta()
                self.assertTrue(interval.contains(getattr(point, name)))

    def test_part_zero_published_outcomes_and_mixed_prefix(self):
        comparison = VERIFIER.comparisons[0]
        self.assertEqual(VERIFIER.validate(CERT), METHOD)
        old = comparison["polygon"]
        self.assertEqual(CERT["summary"]["windows"], old["counted_height_windows"])
        self.assertEqual(CERT["summary"]["candidate_zero_ordinals"], old["candidate_zero_ordinals"])
        self.assertEqual(CERT["hits"], old["hits"])
        self.assertTrue(CERT["summary"]["excluded"] > 0 and CERT["summary"]["counted"] > 0)
        inputs = [CERT, comparison["box"], comparison["polygon"], CERT]
        expected = VERIFIER.assemble(inputs, use_prefix=True, through=88)
        self.assertEqual(VERIFIER.assemble(reversed(inputs), use_prefix=True, through=88), expected)
        self.assertEqual(expected["strip_count"], 89)
        self.assertEqual(expected["height"], [1_100_000_000, 23_350_000_000])
        self.assertEqual(expected["hits"], [])
        self.assertEqual(set(expected["parts"][0]["receipts"]), {BOX, POLYGON, METHOD})
        self.assertEqual(expected["parts_sha256"], S["digest"](expected["parts"]))

    @unittest.skipUnless(ARGS.replay_part, "use --replay-part for the full part-0 computation")
    def test_actual_part_zero_replay(self):
        self.assertEqual(VERIFIER.replay(CERT), {
            "part": 0, "replayed_certificate_sha256": CERT["certificate_sha256"],
        })

    def test_invalid_hybrid_trace_even_if_rehashed(self):
        with self.assertRaisesRegex(ValueError, "number of polygon windows"):
            VERIFIER.validate(altered(lambda row: row["windows"].pop()))
        with self.assertRaisesRegex(ValueError, "differ in order"):
            VERIFIER.validate(altered(lambda row: row["windows"].reverse()))
        with self.assertRaisesRegex(ValueError, "summary"):
            VERIFIER.validate(altered(lambda row: row["summary"].update(counted=False)))
        with self.assertRaisesRegex(ValueError, "strict sign"):
            def remove_sign(row):
                exclusion = next(w for w in row["windows"] if "nonzero" in w)
                exclusion["nonzero"] = ["real", [[-1, 0], [1, 0]]]
            VERIFIER.validate(altered(remove_sign))
        with self.assertRaisesRegex(ValueError, "isolation calls"):
            def add_call(row):
                count = next(w for w in row["windows"] if "counts" in w)
                count["isolation_calls"] = 1
            VERIFIER.validate(altered(add_call))
        with self.assertRaisesRegex(ValueError, "certificate SHA-256"):
            VERIFIER.validate(dict(CERT, certificate_sha256="0"*64))

    def test_gaps_and_schema_conflicts(self):
        with self.assertRaisesRegex(ValueError, "gap at part 89"):
            VERIFIER.assemble([VERIFIER.comparisons[812]["box"]], use_prefix=True)
        with self.assertRaisesRegex(ValueError, "gap at part 89"):
            VERIFIER.assemble([], use_prefix=True, through=89)
        with self.assertRaisesRegex(ValueError, "unexpected fields"):
            VERIFIER.validate(dict(VERIFIER.public_prefix[0], schema=POLYGON))
        with self.assertRaisesRegex(ValueError, "invalid SHA-256"):
            VERIFIER.validate(dict(VERIFIER.public_prefix[0], trace="z"*64))
        with self.assertRaisesRegex(ValueError, "conflicts with the public pin"):
            VERIFIER.assemble([dict(VERIFIER.public_prefix[0], trace="0"*64)])
        with self.assertRaisesRegex(ValueError, "inconsistent polygon counts"):
            VERIFIER.validate(dict(VERIFIER.comparisons[0]["polygon"], endpoint_count_calls=1))
        self.assertEqual(S["part_interval"](1195), (299_850_000_000, 300_000_000_000))
        with self.assertRaisesRegex(ValueError, "0..1195"):
            S["part_interval"](1196)
        with self.assertRaisesRegex(ValueError, "duplicate JSON object key"):
            load('{"part":0,"part":1}')

    def test_adjacent_ownership_and_ordinal_conflict(self):
        def receipt(part, lo):
            row = deepcopy(VERIFIER.public_prefix[0])
            row.update(part=part, height=list(S["part_interval"](part)))
            row["hits"] = [dict(
                VERIFIER.comparisons[None]["box"]["hits"][0], dyadic_height=[lo, lo+1, -52]
            )]
            return row

        boundary = S["part_interval"](89)[1]*GRID
        for part, lo in ((89, boundary-1), (90, boundary)):
            with self.assertRaisesRegex(ValueError, "strictly inside"):
                VERIFIER.validate(receipt(part, lo))
        with self.assertRaisesRegex(ValueError, "across strips"):
            VERIFIER.assemble([receipt(89, boundary-2), receipt(90, boundary+1)], use_prefix=True)
        original = VERIFIER.scanner.original
        count_window = VERIFIER.scanner.helper["count_window"]
        class ExactEndpointCount:
            def __init__(self, k):
                self.k = k

            def zeta_nzeros(self):
                return arb(int(self.k >= boundary))

            def union(self, other):
                return arb((self.k, -52)).union(arb((other.k, -52)))

        with patch.dict(count_window.__globals__, tick=ExactEndpointCount):
            for part in (89, 90):
                with self.assertRaisesRegex(AssertionError, "unresolved strip boundary"):
                    count_window(original, None, S["part_interval"](part), boundary-2, boundary+2)

    def test_conflicts_outside_public_pins(self):
        interval = list(S["part_interval"](89))
        receipt = dict(VERIFIER.public_prefix[0], part=89, height=interval)
        with self.assertRaisesRegex(ValueError, "conflicting .*box"):
            VERIFIER.assemble([receipt, dict(receipt, trace="0"*64)], use_prefix=True)
        first = VERIFIER.comparisons[None]["box"]["hits"]
        second = [dict(first[0], difference_nanoturns="-100")]
        with self.assertRaisesRegex(ValueError, "disagree on hit"):
            S["check_agreement"](first, second, 89)


if __name__ == "__main__":
    unittest.main(argv=[__file__], verbosity=2)
