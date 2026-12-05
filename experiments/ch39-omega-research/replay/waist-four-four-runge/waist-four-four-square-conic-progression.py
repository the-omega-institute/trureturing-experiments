"""Recover the square-norm congruence step from the specialization witness log."""

import ast
import hashlib
import json
import re
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq


ROOT = Path(__file__).resolve().parent
CYCLE_ROW = re.compile(
    r"^\S+ -?\d+ \([^)]*\) [01] [01] (\d+) \((\d+), \([^)]*\)\) \((\d+), \([^)]*\)\)$",
    re.MULTILINE,
)


def witness_primes(log):
    assert "Only possible boundary roots []" in log
    rows = CYCLE_ROW.findall(log)
    assert len(rows) == 64
    primes = {int(prime) for row in rows for prime in row}
    prefix = "Independent sign rows "
    (sign_line,) = (line for line in log.splitlines() if line.startswith(prefix))
    sign_rows = ast.literal_eval(sign_line.removeprefix(prefix))
    assert len(sign_rows) == 64
    primes.update(prime for prime, _ in sign_rows)
    assert len(primes) == 129 and max(primes) == 1583
    return sorted(primes)


def resultant_contents(transports):
    geometry = run_path(str(ROOT / "waist-four-four-equal-first-elimination.py"))
    models = run_path(str(ROOT / "waist-four-four-global-finiteness.py"))
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, branch, phase, _ in models["phase_systems"](geometry, order, mounting):
            reset_scale, phase_scale = (
                lcm(*(int(coefficient.denominator) for coefficient in form.to_dict().values()))
                for form in (reset, phase)
            )
            reset_degree, phase_degree = reset.degrees(), phase.degrees()
            reset_size, phase_size = reset_degree[1], phase_degree[1]
            transport_degree = reset_degree[2] * phase_size + phase_degree[2] * reset_size
            for inverse, transport in enumerate(transports):
                left, right = (form.subs({2: transport}) for form in (reset, phase))
                assert left.degrees()[1] == reset_size and right.degrees()[1] == phase_size
                resultant = left.resultant(right, "s")
                scale = reset_scale**phase_size * phase_scale**reset_size
                scale *= int(transport.denominator)**transport_degree
                coefficients = [value * scale for value in resultant.to_dict().values()]
                assert all(value.denominator == 1 for value in coefficients)
                content = gcd(*(int(value) for value in coefficients))
                assert content > 0
                yield {"label": [str(order), mounting, list(signs), branch, inverse], "content": str(content)}


def replay(log):
    primes = witness_primes(log)
    base = run_path(str(ROOT / "waist-four-four-square-conic-specialization.py"))["PARAMETER_DENOMINATOR"]
    a, b = 2 * base + 1, 2 * base * (base + 1)
    assert log.startswith(f"Square-norm transport {a}/{b}, ")
    contents = list(resultant_contents((fmpq(a, b), fmpq(-b, a))))
    assert len(contents) == 64
    precisions = []
    for prime in primes:
        maximum = 1
        for row in contents:
            value = int(row["content"])
            exponent = 1
            while value % prime == 0:
                value //= prime
                exponent += 1
            maximum = max(maximum, exponent)
        precisions.append([prime, maximum])
    step = prod(prime**exponent for prime, exponent in precisions)
    assert len(str(step)) == 387 and max(exponent for _, exponent in precisions) == 5
    return {
        "base_parameter": base, "numerator": a, "denominator": b,
        "witness_count": len(primes), "max_prime": max(primes), "max_exponent": 5,
        "step": str(step), "prime_powers": precisions, "contents": contents,
        "witness_log_sha256": hashlib.sha256(log.encode()).hexdigest(),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("witness_log", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.witness_log.read_text()), indent=2))


if __name__ == "__main__":
    main()
