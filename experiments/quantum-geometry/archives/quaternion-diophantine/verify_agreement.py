"""Compare canonical exact records and exact dyadic endpoints."""
import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path

SUITES = ("suite1","suite2","suite3")
SOURCE_FILES = (
    "analysis.md", "certification.py", "quaternion_diophantine_check.lean", "run.sh",
    "suite1_lipschitz_hurwitz_jacobi_spheres.py", "suite2_hilbert_symbols_ramification_reciprocity.py",
    "suite3_poonen_koenigsmann_trace_locks.py", "verification.md", "verify_agreement.py",
)
GENERATED_FILES = tuple(
    f"{suite}_{bits}_{kind}.csv" for suite in SUITES for bits in (256,320)
    for kind in ("balls","exact")
) + ("agreement.json","lean_audit.txt","summary_manifest.json")


def write_json(name, data):
    Path(name).write_text(json.dumps(data, indent=2, sort_keys=True)+"\n", encoding="utf-8")


def records(suite, bits, kind):
    path = Path(f"{suite}_{bits}_{kind}.csv")
    data = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = row["key"]
            assert key and key not in data
            if kind == "exact":
                data[key] = row["value"]
                json.loads(row["value"])
            else:
                low, high = Fraction(row["lower"]), Fraction(row["upper"])
                assert low < high
                assert all(x.denominator & (x.denominator-1) == 0 for x in (low,high))
                data[key] = (low,high)
    assert data
    return data


def verify():
    exact_mismatch, overlap_only, disjoint = [], [], []
    suites = {}
    for suite in SUITES:
        exact256, exact320 = (records(suite,bits,"exact") for bits in (256,320))
        balls256, balls320 = (records(suite,bits,"balls") for bits in (256,320))
        assert exact256.keys() == exact320.keys(), f"{suite}: exact key sets differ"
        assert balls256.keys() == balls320.keys(), f"{suite}: ball key sets differ"
        before = len(exact_mismatch),len(overlap_only),len(disjoint)
        for key, value in exact256.items():
            if value != exact320[key]:
                exact_mismatch.append(f"{suite}/{key}")
        for key, (lo,hi) in balls256.items():
            a,b = balls320[key]
            if b < lo or hi < a:
                disjoint.append(f"{suite}/{key}")
            elif not lo < a <= b < hi:
                overlap_only.append(f"{suite}/{key}")
        misses, partial, separate = (len(keys)-n for keys,n in
                                   zip((exact_mismatch,overlap_only,disjoint),before))
        suites[suite] = {
            "exact_records":len(exact256), "exact_identical":len(exact256)-misses,
            "ball_records":len(balls256), "ball_overlap":len(balls256)-separate,
            "ball_strictly_contained":len(balls256)-partial-separate,
        }
    result = {
        "precisions_bits":[256,320], "suites":suites,
        "totals":{k:sum(s[k] for s in suites.values()) for k in suites["suite1"]},
        "exact_mismatch_keys":exact_mismatch, "overlap_only_keys":overlap_only,
        "disjoint_keys":disjoint,
    }
    write_json("agreement.json",result)
    assert not (exact_mismatch or overlap_only or disjoint)
    return result


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_manifest(agreement):
    from flint import __FLINT_VERSION__, __version__ as python_flint
    import mpmath
    import sympy

    audit = Path("lean_audit.txt").read_text(encoding="utf-8")
    expected = "'cycle17_quaternion_diophantine_check' does not depend on any axioms\n"
    assert audit == expected
    manifest = {
        "cycle":17, "phase":1, "section":"23.5",
        "issue":"https://github.com/the-omega-institute/trureturing-books/issues/1158",
        "book_base_commit":"13bca3cd018e9696f4603cc1d957c2df9a1e2cb2",
        "book_branch":"docs/ch23-s05-hurwitz-hilbert-quaternion-trace-locks",
        "tools":{"arb_precisions_bits":[256,320], "flint_threads":1, "python_flint":python_flint,
                 "flint":__FLINT_VERSION__, "sympy":sympy.__version__, "mpmath":mpmath.__version__,
                 "lean":"v4.35.0", "lean_commit":"eb6cafb7290e8bd5f2937522d8d804f58f02bafc"},
        "lean_audit":audit.rstrip("\n"),
        "agreement":agreement,
        "source_files":list(SOURCE_FILES),
        "generated_files":[*GENERATED_FILES,"SHA256SUMS"],
        "file_sha256":{p:sha(p) for p in sorted((*SOURCE_FILES,*GENERATED_FILES[:-1]))},
    }
    write_json("summary_manifest.json",manifest)
    paths = sorted((*SOURCE_FILES,*GENERATED_FILES))
    Path("SHA256SUMS").write_text("".join(f"{sha(p)}  {p}\n" for p in paths), encoding="utf-8")


if __name__ == "__main__":
    write_manifest(verify())
