"""Verify exact records and dyadic enclosures, then build the checksum manifest."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certification import write_json

SUITES = ("suite1", "suite2", "suite3")
BITS = (256, 320)
SOURCE_FILES = (
    "analysis.md", "certification.py", "math_omega_finite_rational_check.lean", "run.sh",
    "suite1_farey_projective_circle_gaps.py", "suite2_cayley_composition_halfturn_taylor_barrier.py",
    "suite3_jet_polynomial_recurrence_secant_and_simplicial_cone.py",
    "verification.md", "verify_agreement.py",
)
GENERATED_FILES = tuple(
    f"{suite}_{bits}_{kind}.json" for suite in SUITES for bits in BITS
    for kind in ("exact", "balls")
) + ("agreement.json", "lean_audit.txt", "summary_manifest.json")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    def no_duplicates(items):
        result = dict(items)
        assert len(result) == len(items), f"Duplicate object key in {path}"
        return result

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicates)


def load_balls(suite, bits, exact):
    rows = load(Path(f"{suite}_{bits}_balls.json"))
    intervals = {}
    for key, row in rows.items():
        lo, hi, raw_lo, raw_hi, guard = (
            Fraction(row[name]) for name in ("lower", "upper", "arb_lower", "arb_upper", "guard")
        )
        assert all(x.denominator & (x.denominator - 1) == 0
                   for x in (lo, hi, raw_lo, raw_hi, guard))
        assert guard == max(Fraction(1), abs(raw_lo), abs(raw_hi)) / 2**(bits - 20)
        assert lo <= raw_lo - guard < raw_lo <= raw_hi < raw_hi + guard <= hi
        if row["exact_rational"] is not None:
            rational = Fraction(row["exact_rational"])
            assert str(rational) == exact[key]
            assert raw_lo <= rational <= raw_hi
        intervals[key] = (lo, hi)
    return intervals


def verify():
    suites = {}
    for suite in SUITES:
        p256, p320 = (Path(f"{suite}_{bits}_exact.json") for bits in BITS)
        exact = load(p256)
        assert exact and list(exact) == sorted(exact)
        assert p256.read_bytes() == p320.read_bytes(), f"{suite}: exact JSON differs"
        low_precision, high_precision = (load_balls(suite, bits, exact) for bits in BITS)
        assert low_precision and low_precision.keys() == high_precision.keys()
        for key, (lo, hi) in low_precision.items():
            a, b = high_precision[key]
            assert lo < a < b < hi, f"{suite}/{key}: 320-bit enclosure not strictly nested"
        suites[suite] = {
            "exact_records": len(exact), "exact_identical": len(exact),
            "ball_records": len(low_precision), "ball_strictly_contained": len(low_precision),
        }
    result = {
        "precisions_bits": BITS,
        "suites": suites,
        "totals": {key: sum(suite[key] for suite in suites.values()) for key in suites["suite1"]},
    }
    write_json("agreement.json", result)
    return result


def write_manifest(agreement):
    import platform

    from flint import __FLINT_VERSION__, __version__ as python_flint
    import mpmath
    import sympy

    audit = Path("lean_audit.txt").read_text(encoding="utf-8")
    expected = "'cycle18_math_omega_finite_rational_check' does not depend on any axioms\n"
    assert audit == expected
    hashed = sorted((*SOURCE_FILES, *GENERATED_FILES[:-1]))
    manifest = {
        "cycle": 18, "phase": 1, "section": "32.7.5",
        "issue": "https://github.com/the-omega-institute/trureturing-books/issues/1170",
        "book_base_commit": "211405f7ff48620dba4a9c5f87c0e979af77bcd8",
        "book_branch": "docs/ch39-s35-math-omega-farey-cayley-jet-homotopy",
        "frozen_bound_commit": "1549f86b82c5c0f472980f839c8ee8a737d2e2a1",
        "tools": {
            "python": f"{platform.python_implementation()} {platform.python_version()}",
            "arb_working_precisions_bits": BITS, "flint_threads": 1, "python_flint": python_flint,
            "flint": __FLINT_VERSION__, "sympy": sympy.__version__, "mpmath": mpmath.__version__,
            "lean": "v4.35.0", "lean_commit": "eb6cafb7290e8bd5f2937522d8d804f58f02bafc",
            "lean_scope": "no explicit imports (implicit Init only)",
        },
        "lean_audit": audit.rstrip("\n"),
        "agreement": agreement,
        "source_files": SOURCE_FILES,
        "generated_files": (*GENERATED_FILES, "SHA256SUMS"),
        "file_sha256": {path: sha(path) for path in hashed},
    }
    write_json("summary_manifest.json", manifest)
    all_paths = sorted((*SOURCE_FILES, *GENERATED_FILES))
    Path("SHA256SUMS").write_text(
        "".join(f"{sha(path)}  {path}\n" for path in all_paths), encoding="utf-8"
    )


if __name__ == "__main__":
    write_manifest(verify())
