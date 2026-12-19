#!/usr/bin/env python3
"""Cross-check the certified input blocks and the original experiment's targets."""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

from problem import INPUTS, RETENTION, SLOPES, TARGETS, input_form, sector_data
from verify import require

HERE = Path(__file__).resolve().parent


def multiply_linear(coefficients, constant, linear):
    return [a + b for a, b in zip(
        [constant * value for value in coefficients] + [0],
        [0] + [linear * value for value in coefficients],
        strict=True,
    )]


def polynomial_columns(state, copies, singlets):
    degree, multiplicity, metric = sector_data(copies, singlets)
    a, b, d = state
    scale = multiplicity * (a*d - b*b)**singlets
    for j in range(degree + 1):
        column = [scale * metric[j]]
        for _ in range(degree - j):
            column = multiply_linear(column, a, b)
        for _ in range(j):
            column = multiply_linear(column, b, d)
        yield tuple(column)


def main():
    sys.set_int_max_str_digits(0)
    original = json.loads((HERE.parent / "expected-audit.json").read_bytes())
    require(original["common_exact_interpolation"] is True, "37-copy certificate")
    require(original["copies"] == 37, "R649 copy count")
    require(Q(original["retention"]) == RETENTION, "R649 retention")
    require(tuple(map(Q, original["slopes"])) == SLOPES, "R649 slopes")
    require(tuple(tuple(map(Q, state)) for state in original["exact_targets_00_01_11"]) == TARGETS,
            "R649 normalized-square targets")
    count = 0
    for copies in (14, 15):
        for singlets in range(copies // 2 + 1):
            for state in INPUTS:
                original_columns = zip(*input_form(state, copies, singlets), strict=True)
                require(list(original_columns) == list(polynomial_columns(state, copies, singlets)),
                        f"polynomial cross-check for {copies} copies, sector {singlets}")
                count += 1
    print(json.dumps({"input_blocks_checked_by_polynomial_expansion": count,
                      "exact_target_match_to_r649": True}, indent=2))


if __name__ == "__main__":
    main()
