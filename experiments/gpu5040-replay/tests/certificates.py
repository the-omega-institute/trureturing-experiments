"""Compare the native report against the six published measurements and reject a modified tensor."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

evidence = Path(sys.argv[1])
binary = Path(sys.argv[2]).resolve()
records = sorted(evidence.glob("Gpu5040*.result.json"))
expected = ["AnalyticD55", "RandomD24", "RandomD32", "RandomD40", "RandomD48", "RandomD55"]
assert [file.name for file in records] == [f"Gpu5040{key}.result.json" for key in expected]
for path in records:
    original = json.loads(path.read_bytes())
    baseline = original["verification"]["result"]
    measured = json.loads(subprocess.check_output([binary, path]))
    assert measured["method"] == "independent Rust CPU float64 full enumeration, two chunked passes"
    assert measured["seconds"] >= 0
    assert measured.keys() == {
        "method", "candidate_modified", "dimension", "occupation", "full_words", "legal_words",
        "chunk_size", "norm", "norm_squared", "initial_norm", "gram_max_abs_error", "target_fidelity",
        "forbidden_leakage_squared", "target_separated_memory_residual_l2", "target_separated_memory_residual_squared",
        "best_product_memory_residual_l2", "largest_memory_density_eigenvalue", "target_overlap_vector", "seconds", "interpretation",
    }
    largest_difference = 0.0
    for key, actual in measured.items():
        if key in ("seconds", "method"):
            continue
        recorded = baseline[key]
        if key == "target_overlap_vector":
            assert len(actual) == len(recorded) == original["dimension"]
            difference = max(abs(a-b) for a,b in zip(actual, recorded))
        elif isinstance(actual, float):
            difference = abs(actual-recorded)
        else:
            assert actual == recorded, (key, actual, recorded)
            continue
        assert math.isfinite(difference) and difference <= 1e-10, (path, key, actual, recorded)
        largest_difference = max(largest_difference, difference)
    print(path.name, measured["full_words"], measured["target_fidelity"], largest_difference)
with tempfile.TemporaryDirectory() as scratch:
    original["tensors"]["initial"][0] += 1
    modified = Path(scratch)/"modified.json"
    modified.write_text(json.dumps(original))
    result = subprocess.run([binary, modified], capture_output=True)
    assert result.returncode == 2 and b"SHA-256" in result.stderr and result.stdout == b""
