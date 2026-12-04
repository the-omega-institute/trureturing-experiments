"""Certify ordinary one-use-per-label discrimination with two time stages."""
import json
import runpy
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL = runpy.run_path(str(HERE / "three-axis-comb-certificate.py"))


def unpack_triangle(entries, size, denominator):
    if len(entries) != size * (size + 1) // 2:
        raise ValueError("wrong number of matrix entries")
    values = iter(entries)
    matrix = MODEL["identity"](size)
    for i in range(size):
        for j in range(i, size):
            matrix[i][j] = matrix[j][i] = Fraction(next(values), denominator)
    return matrix


def identity_tensor(matrix, size):
    result = MODEL["identity_tensor"](matrix)
    return result if size == 2 else MODEL["identity_tensor"](result)


def trace_first(matrix, size):
    result = MODEL["trace_first"](matrix)
    return result if size == 2 else MODEL["trace_first"](result)


def batch_order(matrix, late_size):
    # Source indices alternate output and input qubits, last gate first.
    # Batch indices group final outputs, final inputs, first outputs, first inputs.
    positions = (0, 1, 2, 4, 3, 5) if late_size == 2 else (0, 2, 1, 3, 4, 5)
    reverse = [positions.index(i) for i in range(6)]
    indices = [int("".join(f"{i:06b}"[j] for j in reverse), 2) for i in range(64)]
    return [[matrix[i][j] for j in indices] for i in indices]


def check(case, contrast):
    late = case["late"]
    if late not in (2, 4):
        raise ValueError("unknown dimensions")
    early = 8 // late
    dims = (64, 64 // late, early, 64, early * early)
    if len(case["blocks"]) != len(dims):
        raise ValueError("wrong number of blocks")
    effect, raw_s, raw_r, dual_y, dual_z = [
        unpack_triangle(entries, n, case["den"])
        for entries, n in zip(case["blocks"], dims)]
    scalar = Fraction(case["t"], case["den"])
    combine = MODEL["combine"]
    identity = MODEL["identity"]
    multiply = MODEL["multiply"]
    trace_r = sum(raw_r[i][i] for i in range(early))
    init = combine(raw_r, identity(early), (1 - trace_r) / early)
    error = combine(identity_tensor(init, early), trace_first(raw_s, late), -1)
    middle = combine(raw_s, identity_tensor(error, late), Fraction(1, late))
    complement = combine(identity_tensor(middle, late), effect, -1)
    delta = batch_order(contrast, late)
    for matrix in (init, middle, effect, complement, dual_y,
                   combine(dual_y, delta, -1),
                   combine(identity_tensor(dual_z, late), trace_first(dual_y, late), -1),
                   combine(multiply(identity(early), scalar), trace_first(dual_z, early), -1)):
        MODEL["positive_definite"](matrix)
    gap = sum(x * y for row, other in zip(effect, delta) for x, y in zip(row, other))
    return (1 + gap) / 2, (1 + scalar) / 2


def main():
    cases = json.loads((HERE / "three-axis-two-stage-witness.json").read_text(encoding="utf-8"))
    if [case["late"] for case in cases] != [2, 4]:
        raise ValueError("expected both batch orders")
    contrast = MODEL["choi_contrast"]()
    for stages, case in zip(("2 then 1", "1 then 2"), cases):
        lower, upper = check(case, contrast)
        if lower > upper:
            raise ValueError("inconsistent bounds")
        print(f"{stages}: {lower} <= optimal success <= {upper}")


if __name__ == "__main__":
    main()
