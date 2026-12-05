"""Verify exact agreement, strict enclosure nesting, and six-decimal rounding."""

import hashlib
import json
from pathlib import Path
import platform

import flint
import mpmath
import sympy

from arb_common import as_fraction, decimal6, write_json


def load(name):
    return json.loads(Path(name).read_text(encoding="utf-8"))


def sha256(name):
    return hashlib.sha256(Path(name).read_bytes()).hexdigest()


def compare():
    result = {"exact_discrepancies": 0, "strictly_nested_balls": 0,
              "verified_320_bit_endpoint_roundings": 0, "suites": {}}
    for name in ("suite1", "suite2", "suite3"):
        low = load(f"{name}_256.json")
        high = load(f"{name}_320.json")
        assert (low["precision_bits"], high["precision_bits"]) == (256, 320)
        assert low["threads"] == high["threads"] == 1
        assert low["exact"] == high["exact"], name
        assert low["balls"].keys() == high["balls"].keys(), name
        roundings = {}
        for key, small in high["balls"].items():
            large = low["balls"][key]
            large_lo, large_hi = map(as_fraction, (large["lower"], large["upper"]))
            small_lo, small_hi = map(as_fraction, (small["lower"], small["upper"]))
            assert large_lo < small_lo < small_hi < large_hi, (name, key)
            lo6, hi6 = decimal6(small_lo), decimal6(small_hi)
            assert lo6 == hi6 == large["round6"] == small["round6"], (name, key)
            roundings[key] = lo6
        result["strictly_nested_balls"] += len(roundings)
        result["verified_320_bit_endpoint_roundings"] += len(roundings)
        result["suites"][name] = {"ball_count": len(roundings), "roundings": roundings}
    write_json("agreement.json", result)
    return result


def manifest(result):
    sources = ["run.sh", *sorted(path.name for path in Path().glob("*.py")),
               "golden_self_reference_check.lean", "analysis.md", "verification.md"]
    generated = ["agreement.json", "lean_audit.txt", *(
        f"suite{suite}_{prec}.json" for suite in (1, 2, 3) for prec in (256, 320)
    )]
    expected_audit = "'cycle19_golden_self_reference_check' does not depend on any axioms\n"
    assert Path("lean_audit.txt").read_text(encoding="utf-8") == expected_audit
    files = sorted(sources + generated)
    write_json("summary_manifest.json", {
        "cycle": 19,
        "claim_issue": "https://github.com/the-omega-institute/trureturing-books/issues/1190",
        "chapter_files": [
            f"books/quantum-geometry/{lang}/ch24-s03-golden-self-reference.md"
            for lang in ("zh", "en")
        ],
        "toolchain": {"python": platform.python_version(), "python_flint": flint.__version__,
                      "flint": flint.__FLINT_VERSION__, "sympy": sympy.__version__,
                      "mpmath": mpmath.__version__, "lean": "4.35.0"},
        "working_precision_bits": [256, 320],
        "flint_threads": 1,
        "exact_discrepancies": result["exact_discrepancies"],
        "strictly_nested_balls": result["strictly_nested_balls"],
        "verified_320_bit_endpoint_roundings": result["verified_320_bit_endpoint_roundings"],
        "lean_axiom_audit": expected_audit.rstrip("\n"),
        "sources": sorted(sources),
        "generated_before_manifest": sorted(generated),
        "sha256": {name: sha256(name) for name in files},
    })
    files = sorted([*files, "summary_manifest.json"])
    Path("SHA256SUMS").write_text(
        "".join(f"{sha256(name)}  {name}\n" for name in files), encoding="ascii"
    )


if __name__ == "__main__":
    manifest(compare())
