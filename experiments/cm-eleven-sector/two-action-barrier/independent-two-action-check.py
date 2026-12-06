"""Reproduce the bounded independent R282 root check already reported.

Pure Python exact integer arithmetic on full small matrices; no external
executable is invoked. This is supporting evidence, not native/Lean acceptance.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import random
import sys
import time

sys.dont_write_bytecode = True
B = Path(__file__).parent
ALGORITHM = B / "two-action-dual.py"
OUTPUT = B / "independent-two-action-check.json"


def calculate():
    spec = importlib.util.spec_from_file_location("review_dual", ALGORITHM)
    dual = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dual)
    rng = random.Random(1282)
    checks = 0
    roots = 0
    for case in range(160):
        size = 1 + case % 4
        matrix = [[0] * size for _ in range(size)]
        for i in range(size):
            for j in range(i, size):
                matrix[i][j] = matrix[j][i] = rng.randrange(6)
        weights = [rng.randrange(1, 7) for _ in range(size)]
        hs = [rng.randrange(8) for _ in range(size)]
        scale = 1 + case % 3
        rows = [sum(row) for row in matrix]
        action = [sum(row[j] * weights[j] for j in range(size)) for row in matrix]
        moment = dual.moments(weights, rows, action, hs)
        denominator = 4
        expected = {}
        for num in range(21):
            z = [2 * num * num - h * denominator**2 for h in hs]
            full = [[z[i]**2 * (i == j)
                     - 2 * scale**2 * denominator**4 * matrix[i][j]
                     for j in range(size)] for i in range(size)]
            vec = [[1] * size, weights]
            gram = [[sum(x[i] * full[i][j] * y[j]
                         for i in range(size) for j in range(size))
                     for y in vec] for x in vec]
            a, b, c = gram[0][0], gram[0][1], gram[1][1]
            sign = min(z) >= 0
            gates = {"unit": sign and a >= 0,
                     "diagonal": sign and c >= 0,
                     "two": sign and a >= 0 and c >= 0 and a*c >= b*b}
            for mode, ok in gates.items():
                if ok and mode not in expected:
                    expected[mode] = num
        assert len(expected) == 3
        checks += 1
        for mode in expected:
            actual = dual.least(moment, 5, e=denominator, mode=mode, scale=scale)
            assert actual == expected[mode], (case, mode, actual, expected[mode])
            checks += 1
            roots += 1
    return dict(cases=160, exact_assertions=checks, roots=roots)


def main():
    start = time.monotonic()
    source_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    algorithm_sha = hashlib.sha256(ALGORITHM.read_bytes()).hexdigest()
    exit_code = 0
    report = dict(status="failed", seed=1282, cases=0, exact_assertions=0,
                  roots=0, source_sha256=source_sha,
                  algorithm_sha256=algorithm_sha,
                  scope="160 small full matrices; denominator-4 brute-force roots versus retained-action bisection",
                  dimensions=[1, 2, 3, 4], denominator=4, grid_numerators=[0, 20],
                  external_executables_called=False, Lean_verified=False,
                  independent_full_native_replay=False)
    try:
        counts = calculate()
        assert counts == dict(cases=160, exact_assertions=640, roots=480)
        assert hashlib.sha256(ALGORITHM.read_bytes()).hexdigest() == algorithm_sha
        assert hashlib.sha256(Path(__file__).read_bytes()).hexdigest() == source_sha
        report.update(status="pass", **counts)
    except Exception as error:
        exit_code = 1
        report["error"] = repr(error)
    report.update(exit_code=exit_code, seconds=time.monotonic()-start)
    OUTPUT.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
