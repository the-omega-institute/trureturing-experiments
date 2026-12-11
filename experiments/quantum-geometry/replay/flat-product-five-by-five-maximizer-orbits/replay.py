"""Exact replay for the real 5-by-5 product-capped Gram normal form."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def eye(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def transpose(matrix):
    return list(map(list, zip(*matrix, strict=True)))


def multiply(left, right):
    columns = transpose(right)
    return [[dot(row, column) for column in columns] for row in left]


def determinant(matrix):
    size = len(matrix)
    total = 0
    for perm in permutations(range(size)):
        inversions = sum(perm[i] > perm[j] for i, j in combinations(range(size), 2))
        term = (-1) ** inversions
        for i, j in enumerate(perm):
            term *= matrix[i][j]
        total += term
    return total


def psd_rank(matrix):
    """For a real symmetric PSD matrix, rank is its largest positive principal minor."""
    require(matrix == transpose(matrix), "matrix must be symmetric")
    rank = 0
    for size in range(1, len(matrix) + 1):
        for indices in combinations(range(len(matrix)), size):
            minor = determinant([[matrix[i][j] for j in indices] for i in indices])
            require(minor >= 0, "negative principal minor")
            if minor > 0:
                rank = size
    return rank


def vectorize(matrix):
    return [entry for row in matrix for entry in row]


def extend(matrix, corner):
    size = len(matrix)
    return [row + [0] for row in matrix] + [[0] * size + [corner]]


def border(w):
    return [[0] * 4 + [entry] for entry in w] + [[-entry for entry in w] + [0]]


def rational(value):
    require(type(value) in (int, str), "use exact integers or rational strings")
    return Fraction(value)


def rational_matrix(rows, size):
    require(len(rows) == size and all(len(row) == size for row in rows),
            f"expected a {size}-by-{size} matrix")
    return [[rational(entry) for entry in row] for row in rows]


# Quaternion basis (1, i, j, k), with i*j = k.
J = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
K = [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]
Q = [J, K, multiply(J, K)]
BASE = transpose([vectorize(eye(5))] + [vectorize(extend(q, 0)) for q in Q])
BORDER = transpose([vectorize(border(w)) for w in eye(4)])


def product_coefficients(matrix):
    """Group terms of (x⊗y)^T matrix (x⊗y) by their commutative monomials."""
    coefficients = defaultdict(Fraction)
    for i, row in enumerate(matrix):
        x_i, y_i = divmod(i, 5)
        for j, value in enumerate(row):
            x_j, y_j = divmod(j, 5)
            monomial = (tuple(sorted((x_i, x_j))), tuple(sorted((y_i, y_j))))
            coefficients[monomial] += value
    return dict(coefficients)


def check_basis():
    norms = [5, 4, 4, 4, 2, 2, 2, 2]
    basis = [base + component for base, component in zip(BASE, BORDER, strict=True)]
    measured = multiply(transpose(basis), basis)
    require(measured == [[n * int(i == j) for j in range(8)] for i, n in enumerate(norms)],
            "incorrect Frobenius basis")
    for a in Q:
        require(transpose(a) == [[-v for v in row] for row in a], "non-skew quaternion mode")
        require(multiply(transpose(a), a) == eye(4), "non-orthogonal quaternion mode")
    for a, b in combinations(Q, 2):
        require(multiply(a, b) == [[-v for v in row] for row in multiply(b, a)],
                "quaternionic modes must anticommute")


def check_witness(witness):
    t = rational_matrix(witness["T"], 4)
    delta = [[unit - entry for unit, entry in zip(u, row, strict=True)]
             for u, row in zip(eye(4), t, strict=True)]
    rank = 4 + psd_rank(t)
    multiplicity = 4 - psd_rank(delta)
    w = [rational(v) for v in witness["line"]]
    require(len(w) == 4 and any(w), "expected a nonzero four-vector")
    require([dot(row, w) for row in t] == w, "line must be in ker(I-T)")
    require(rank == witness["rank"] and multiplicity == witness["multiplicity"],
            "incorrect claimed rank or tie multiplicity")
    base_gram = multiply(BASE, transpose(BASE))
    border_gram = multiply(multiply(BORDER, t), transpose(BORDER))
    gram = [[a + b for a, b in zip(base_row, border_row, strict=True)]
            for base_row, border_row in zip(base_gram, border_gram, strict=True)]

    # z_i = x_i*y_4 - x_4*y_i. Expand its defect independently of gram assembly.
    expected_defect = defaultdict(Fraction)
    for i in range(4):
        for j in range(4):
            for x_i, y_i, sign_i in ((i, 4, 1), (4, i, -1)):
                for x_j, y_j, sign_j in ((j, 4, 1), (4, j, -1)):
                    key = (tuple(sorted((x_i, x_j))), tuple(sorted((y_i, y_j))))
                    expected_defect[key] += sign_i * sign_j * delta[i][j]
    unit_product = product_coefficients(eye(25))
    gram_product = product_coefficients(gram)
    require(all(value - gram_product[key] == expected_defect[key]
                for key, value in unit_product.items()), "product deficit coefficient mismatch")

    # These exact operator identities exhibit the 5, 4, 4, 4 and 2*T blocks.
    require(multiply(gram, BASE) == [[v * n for v, n in zip(row, (5, 4, 4, 4), strict=True)]
                                     for row in BASE], "incorrect leading blocks")
    require(multiply(gram, BORDER) == [[2 * v for v in row] for row in multiply(BORDER, t)],
            "incorrect border block")
    line = vectorize(border(w))
    norms = (5, 4, 4, 4)
    projector = [[sum(Fraction(a * b, n) for a, b, n in zip(left, right, norms, strict=True))
                  + line[i] * line[j] / dot(line, line) for j, right in enumerate(BASE)]
                 for i, left in enumerate(BASE)]
    require(projector == transpose(projector) and multiply(projector, projector) == projector,
            "invalid plane projector")
    require(sum(projector[i][i] for i in range(25)) == 5, "plane dimension must be five")
    restricted = multiply(projector, gram)
    require(restricted == transpose(restricted), "plane is not invariant")
    require(sum(restricted[i][i] for i in range(25)) == 19, "incorrect plane trace")

    if "eigenvalues" in witness:
        values = [rational(value) for value in witness["eigenvalues"]]
        frame = rational_matrix(witness.get("eigenbasis", eye(4)), 4)
        require(len(values) == 4 and values[0] == 1
                and values == sorted(values, reverse=True) and values[-1] >= 0,
                "invalid ordered border spectrum")
        require(multiply(transpose(frame), frame) == eye(4), "invalid eigenbasis")
        require(multiply(t, frame) == [[v * n for v, n in zip(row, values, strict=True)]
                                      for row in frame], "incorrect claimed spectrum")
    return gram, projector


def check_transport(transport, witnesses):
    source_gram, source_plane = witnesses[transport["source"]]
    target_gram, target_plane = witnesses[transport["target"]]
    left = rational_matrix(transport["left"], 5)
    right = rational_matrix(transport["right"], 5)
    for factor in (left, right):
        require(multiply(transpose(factor), factor) == eye(5), "invalid local orthogonal")
    action = [[left[i][k] * right[j][l] for k in range(5) for l in range(5)]
              for i in range(5) for j in range(5)]
    action_t = transpose(action)
    fixes_gram = transport["fixes_gram"]
    require(type(fixes_gram) is bool, "fixes_gram must be a boolean")
    require((source_gram == target_gram) == fixes_gram, "incorrect Gram fixation claim")
    require(source_plane != target_plane, "expected distinct plane projectors")
    require(multiply(multiply(action, source_gram), action_t) == target_gram,
            "incorrect Gram transport")
    require(multiply(multiply(action, source_plane), action_t) == target_plane,
            "incorrect plane transport")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    certificate = json.loads(args.certificate.read_text(encoding="utf-8"))
    require(certificate["schema"] == "real-five-by-five-prefix-orbit-v1", "unknown schema")
    require(certificate["witnesses"], "at least one witness is required")
    check_basis()
    checked = {}
    for name, witness in certificate["witnesses"].items():
        checked[name] = check_witness(witness)
        print(f"{name}: rank {witness['rank']}, tie {witness['multiplicity']}, prefix and plane trace 19")
    for name, transport in certificate["transports"].items():
        check_transport(transport, checked)
        print(f"{name}: exact Gram and plane transport")


if __name__ == "__main__":
    main()
