#!/usr/bin/env python3
"""Verify four-label Schur-sector certificates using Python integers and fractions."""
import json
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

from problem import INPUTS, RETENTION, SLOPES, TARGETS, integer_form, sector_data

GRID = 2**48
MATRIX_GRID = 10**26
GRAM_ERROR = Q(1, 10**10)
HERE = Path(__file__).resolve().parent


def require(condition, description):
    if not condition:
        raise ValueError(description)


def symmetric(rows, dim):
    require(len(rows) == dim and all(len(row) == dim for row in rows), "matrix size")
    require(all(rows[i][j] == rows[j][i] for i in range(dim) for j in range(i)),
            "matrix symmetry")


def positive_definite(dim, scaled_entry, label):
    """Verify PD by taking rational lower bounds on successive Schur complements.

    scaled_entry(i, j) floors MATRIX_GRID times the entry of the rational matrix.
    """
    rows = [[scaled_entry(i, j) - (dim if i == j else 0)
             for j in range(i, dim)] for i in range(dim)]
    for i, row in enumerate(rows):
        pivot = row[0]
        require(pivot > 0, f"{label}, pivot {i}")
        for j in range(i + 1, dim):
            factor = row[j-i]
            target = rows[j]
            for k in range(j, dim):
                target[k-j] -= factor * row[k-i] // pivot
            target[0] -= dim-i-1


def sector_scales(metric):
    return [1 << ((weight.bit_length()-1)//2) for weight in metric]



def verify_dual(certificate):
    copies = certificate["copies"]
    tests = certificate["tests"]
    require(len(tests) == len(INPUTS), "dual tests")
    for matrix in tests:
        symmetric(matrix, 2)
    witness_blocks = certificate["sectors"]
    require(len(witness_blocks) == copies//2 + 1, "dual sector count")
    floor = Q(0)
    for ell, sector in enumerate(witness_blocks):
        degree, _, metric = sector_data(copies, ell)
        dim = degree + 1
        factors = sector_scales(metric)
        witness, shift = sector["witness"], sector["shift"]
        if witness is not None:
            symmetric(witness, dim)
        integer_forms, denoms = zip(*(integer_form(state, copies, ell) for state in INPUTS))
        common = lcm(*denoms)
        weights = [common//den for den in denoms]
        coefficients = [[tests[h][a][b] * weights[h] for h in range(len(INPUTS))]
                        for a in range(2) for b in range(2)]

        def scaled_entry(i, j):
            a, u = divmod(i, dim)
            b, v = divmod(j, dim)
            scale = factors[u]*factors[v]
            numerator = sum(coef * form[u][v] for coef, form in
                            zip(coefficients[2*a+b], integer_forms, strict=True))
            if a == b:
                if witness is not None:
                    numerator -= witness[u][v] * common * scale
                if u == v:
                    numerator += shift * common * metric[u]
            return (MATRIX_GRID * numerator) // (GRID * common * scale)

        positive_definite(2*dim, scaled_entry, f"dual sector {ell}")
        floor -= Q(dim * shift, GRID)
        if witness is not None:
            floor += sum(Q(witness[i][i]*factors[i]**2, GRID*metric[i]) for i in range(dim))
    target = sum(Q(test[0][0], GRID)*a + 2*Q(test[0][1], GRID)*b + Q(test[1][1], GRID)*d
                 for test, (a, b, d) in zip(tests, TARGETS, strict=True))
    gap = floor - target
    require(gap > 0, "strict dual separation")
    return {"copies": copies, "strict_gap": str(gap), "gap_approx": float(gap),
            "positive_definite_slacks": len(witness_blocks)}


def compress_form(basis, basis_den, form, form_den):
    """Return U^T F U for U given by basis/basis_den and F by form/form_den."""
    bt = list(zip(*basis, strict=True))
    product = [[sum(x*y for x, y in zip(row, col, strict=True)) for col in bt]
               for row in form]
    return [[Q(sum(x*y for x, y in zip(col, values, strict=True)), form_den*basis_den**2)
             for values in zip(*product, strict=True)] for col in bt]


def decode_primal(sector, metric):
    row_scales = sector_scales(metric)
    denominator = max(row_scales) * GRID
    basis = [[value * (max(row_scales)//scale) for value in row]
             for scale, row in zip(row_scales, sector["basis"], strict=True)]
    corrections = [[Q(value) for value in row] for row in sector["corrections"]]
    return basis, denominator, corrections


def output_delta(corrections, form):
    dim = len(form)
    return [sum(corrections[i][offset+j]*form[i][j] for i in range(dim) for j in range(dim))
            for offset in (0, dim)]


def verify_primal(certificate):
    copies = certificate["copies"]
    sectors = certificate["sectors"]
    require(len(sectors) == copies//2 + 1, "primal sector count")
    outputs = [[Q(1, 2), Q(0)] for _ in INPUTS]
    traces = [Q(0) for _ in INPUTS]
    active = 0
    for ell, sector in enumerate(sectors):
        _, _, metric = sector_data(copies, ell)
        input_forms = [integer_form(state, copies, ell) for state in INPUTS]
        for index, (form, den) in enumerate(input_forms):
            traces[index] += sum(Q(form[i][i], den*d) for i, d in enumerate(metric))
        if sector is None:
            continue
        active += 1
        basis, denominator, correction = decode_primal(sector, metric)
        dim = len(basis[0])
        require(0 < dim <= len(metric) and all(len(row) == dim for row in basis), "basis shape")
        symmetric(correction, 2*dim)
        gram = [[Q(sum(d*row[i]*row[j] for d, row in zip(metric, basis, strict=True)),
                   denominator**2) for j in range(dim)] for i in range(dim)]
        for i in range(dim):
            require(sum(abs(gram[i][j] - (i == j)) for j in range(dim)) <= GRAM_ERROR,
                    f"Gram bound in sector {ell}")
            for j in range(dim):
                require(correction[i][j] + correction[dim+i][dim+j] == 0, "Choi marginal")
        diagonal = 1/(2*(1+GRAM_ERROR))

        def scaled_entry(i, j):
            return (correction[i][j] + (diagonal if i == j else 0)) * MATRIX_GRID // 1

        positive_definite(2*dim, scaled_entry, f"primal sector {ell}")
        for output, (form, den) in zip(outputs, input_forms, strict=True):
            compressed = compress_form(basis, denominator, form, den)
            delta = output_delta(correction, compressed)
            for i in range(2):
                output[i] += delta[i]
    require(traces == [1]*len(INPUTS), "Schur input traces")
    require([tuple(row) + (1-row[0],) for row in outputs] == list(TARGETS), "four target equalities")
    return {"copies": copies, "sectors": len(sectors), "nonconstant_sectors": active,
            "all_choi_blocks_positive_definite": True, "exact_trace_preserving": True,
            "exact_normalized_squares": True}


def reject_noninteger(value):
    raise ValueError(f"unexpected noninteger JSON number {value}")


def main():
    certificate = json.loads((HERE / "certificate.json").read_text(),
                             parse_float=reject_noninteger, parse_constant=reject_noninteger)
    primal = verify_primal(certificate["primal"])
    dual = verify_dual(certificate["dual"])
    lower, upper = dual["copies"] + 1, primal["copies"]
    require(lower <= upper, "inconsistent bounds")
    result = {"retention": str(RETENTION), "slopes": list(map(str, SLOPES)),
              "targets_00_01_11": [list(map(str, target)) for target in TARGETS],
              "copy_threshold_interval": [lower, upper], "dual": dual, "primal": primal}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
