#!/usr/bin/env python3
"""Verify the dual and primal certificates with exact integer arithmetic."""

import json
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

from problem import INPUTS, RETENTION, SLOPES, TARGETS, input_form, sector_data

HERE = Path(__file__).resolve().parent


def require(condition, description):
    if not condition:
        raise ValueError(description)


def symmetric_form(rows, dim, description):
    require(len(rows) == dim and all(len(row) == dim for row in rows), description)
    require(all(rows[i][j] == rows[j][i] for i in range(dim) for j in range(i)), description)


def positive_definite(rows, description):
    """Check Sylvester's criterion by symmetric fraction-free elimination."""
    dim = len(rows)
    symmetric_form(rows, dim, description)
    scale = lcm(*(value.denominator for row in rows for value in row))
    integer = [[value.numerator * (scale // value.denominator) for value in row] for row in rows]
    previous = 1
    for k in range(dim):
        pivot = integer[k][k]
        require(pivot > 0, f"{description}, leading principal minor {k + 1}")
        for i in range(k + 1, dim):
            for j in range(i, dim):
                numerator = pivot * integer[i][j] - integer[k][i] * integer[k][j]
                integer[i][j], remainder = divmod(numerator, previous)
                require(remainder == 0, f"{description}, Bareiss division")
        previous = pivot


def sectors(copies):
    total_trace = [Q(0)] * len(INPUTS)
    blocks = []
    for singlets in range(copies // 2 + 1):
        degree, _, metric = sector_data(copies, singlets)
        forms = [input_form(state, copies, singlets) for state in INPUTS]
        for label, form in enumerate(forms):
            symmetric_form(form, degree + 1, "input form")
            total_trace[label] += sum(form[i][i] / metric[i] for i in range(degree + 1))
        blocks.append((metric, forms))
    require(total_trace == [1] * len(INPUTS), "input trace across sectors")
    return blocks


def decode_rows(rows):
    return [[Q(value) for value in row] for row in rows]


def verify_dual(certificate):
    require(certificate["copies"] == 14, "dual copy count")
    tests = [decode_rows(rows) for rows in certificate["tests"]]
    require(len(tests) == len(INPUTS), "dual test count")
    for test in tests:
        symmetric_form(test, 2, "output test")
    blocks = sectors(certificate["copies"])
    witnesses = certificate["witness_forms"]
    require(len(witnesses) == len(blocks), "dual sector count")
    channel_floor = Q(0)
    for singlets, (raw_witness, (metric, forms)) in enumerate(zip(witnesses, blocks, strict=True)):
        dim = len(metric)
        witness = decode_rows(raw_witness)
        symmetric_form(witness, dim, "lower witness form")
        slack = [
            [sum(test[i // dim][j // dim] * form[i % dim][j % dim]
                 for test, form in zip(tests, forms, strict=True))
             - (witness[i % dim][j % dim] if i // dim == j // dim else 0)
             for j in range(2*dim)]
            for i in range(2*dim)
        ]
        positive_definite(slack, f"dual slack in sector {singlets}")
        channel_floor += sum(witness[i][i] / metric[i] for i in range(dim))
    target_value = sum(test[0][0]*a + 2*test[0][1]*b + test[1][1]*d
                       for test, (a, b, d) in zip(tests, TARGETS, strict=True))
    require(channel_floor - target_value > Q(9, 10**6), "strict dual separation above 9/10^6")
    return {"copy_count": 14, "sectors": len(blocks),
            "strict_dual_gap": str(channel_floor - target_value),
            "strict_dual_gap_lower_bound": "9/1000000"}


def output_entries(choi, metric, form):
    dim = len(metric)
    return [
        sum(choi[i][offset+j] * form[i][j] / (metric[i] * metric[j])
            for i in range(dim) for j in range(dim))
        for offset in (0, dim)
    ]


def verify_primal(certificate):
    require(certificate["copies"] == 15, "primal copy count")
    blocks = sectors(certificate["copies"])
    raw_choi = certificate["choi_forms"]
    require(len(raw_choi) == len(blocks), "primal sector count")
    outputs = [[Q(0), Q(0)] for _ in INPUTS]
    for singlets, (rows, (metric, forms)) in enumerate(zip(raw_choi, blocks, strict=True)):
        dim = len(metric)
        choi = decode_rows(rows)
        positive_definite(choi, f"primal Choi form in sector {singlets}")
        for i in range(dim):
            for j in range(dim):
                require(choi[i][j] + choi[dim+i][dim+j] == (metric[i] if i == j else 0),
                        f"primal trace preservation in sector {singlets}")
        for output, form in zip(outputs, forms, strict=True):
            a, b = output_entries(choi, metric, form)
            output[0] += a
            output[1] += b
    require([tuple(output) + (1 - output[0],) for output in outputs] == list(TARGETS),
            "primal exact normalized squares")
    return {"copy_count": 15, "sectors": len(blocks),
            "all_choi_blocks_positive_definite": True, "exact_trace_preserving": True,
            "exact_normalized_squares": True}


def main():
    with (HERE / "certificate.json").open() as source:
        certificate = json.load(source)
    result = {
        "retention": str(RETENTION),
        "slopes": list(map(str, SLOPES)),
        "targets_00_01_11": [list(map(str, target)) for target in TARGETS],
        "dual": verify_dual(certificate["dual"]),
        "primal": verify_primal(certificate["primal"]),
        "excluded_positive_copy_counts": [1, 14],
        "minimum_copy_count": 15,
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
