#!/usr/bin/env python3
"""Reconstruct the pinned native fold and check frames with exact arithmetic."""

from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re
import subprocess
import sys


PIN = "33b070763fe518b562f133e8d4abe9b2ea54f734"
ROOT = "D5/S3/Quantum/AURICOmega"
AXES = range(4)
I = tuple(int(i == j) for i, j in product(AXES, repeat=2))
TWO_I = tuple(2 * entry for entry in I)


def transpose(matrix):
    return tuple(matrix[4*j+i] for i, j in product(AXES, repeat=2))


def multiply(left, right):
    return tuple(
        left[4*i] * right[j] + left[4*i+1] * right[4+j]
        + left[4*i+2] * right[8+j] + left[4*i+3] * right[12+j]
        for i, j in product(AXES, repeat=2)
    )


def divide(matrix, denominator):
    assert all(entry % denominator == 0 for entry in matrix)
    return tuple(entry // denominator for entry in matrix)


def pullback(double_frame, matrix):
    return divide(multiply(multiply(transpose(double_frame), matrix), double_frame), 4)


def trace(matrix):
    return sum(matrix[5*i] for i in AXES)


# i*j=k, j*k=i, k*i=j. Reversing unequal imaginary units flips sign.
QUATERNION_TABLE = ((1, 2, 3, 4), (2, -1, 4, -3),
                    (3, -4, -1, 2), (4, 3, -2, -1))


def hamilton(left, right):
    result = [0] * 4
    for i, j in product(AXES, repeat=2):
        entry = QUATERNION_TABLE[i][j]
        result[abs(entry)-1] += left[i] * right[j] * (1 if entry > 0 else -1)
    return tuple(result)


def star(quaternion):
    return (quaternion[0], *(-x for x in quaternion[1:]))


def doubled_rotor(index):
    return (1, *(1 - 2 * ((index >> shift) & 1) for shift in (2, 1, 0)))


def doubled_beat(address):
    left, right = (doubled_rotor(i) for i in divmod(address, 8))
    columns = []
    for j in AXES:
        axis = I[4*j:4*j+4]
        bilateral = hamilton(hamilton(left, axis), star(right))
        columns.extend(hamilton(star(bilateral), (0, 1, 0, 0)))
    return divide(transpose(columns), 2)


def matrices(text, declaration, scale):
    section = text.split(f"def {declaration} ", 1)[1].split("/--", 1)[0]
    parsed = []
    for matrix in re.findall(r"!!\[([^\]]+)\]", section):
        entries = tuple(scale * Fraction(value.strip()) for value in re.split("[,;]", matrix))
        assert len(entries) == 16 and all(x.denominator == 1 for x in entries)
        parsed.append(tuple(map(int, entries)))
    return tuple(parsed)


def signed_permutation_at_scale_four(matrix):
    return all(sum(abs(entry) for entry in matrix[4*i:4*i+4]) == 4
               and 4 in map(abs, matrix[4*i:4*i+4]) for i in AXES)


def run(repo):
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])

    source_hashes = {}

    def source(path):
        blob = git("show", f"{PIN}:{ROOT}/{path}")
        source_hashes[path] = sha256(blob).hexdigest()
        return blob.decode()

    square_source = source("SheetBeat/Klein64NineMatrixSquare.lean")
    for path, line in (
        ("HurwitzChiralParity.lean", "⟨1, if i then 1 else -1, if j then 1 else -1, if k then 1 else -1⟩"),
        ("HurwitzGateRelation.lean", "twoSided (rotor (left g)) (rotor (right g))"),
        ("NativeCyclicSpinObstruction.lean", "a * q * star b"),
        ("Klein64TwoSheetPurity.lean", "(star (basis j) * axisI) i"),
        ("LabelledQubit/LaboratoryFrame.lean", "throat * Klein64TwoSheetPurity.gateMatrix g"),
        ("SheetBeat/PellLaboratoryTransport.lean", "E 0 2 + E 2 1 + E 2 0 - E 1 2"),
    ):
        assert line in source(path)
    square = matrices(square_source, "square", 1)
    frames = (TWO_I, *matrices(square_source, "frame", 2))
    assert len(square) == 9 and len(frames) == 3
    bell = tuple(a + b + c - d for a, b, c, d in zip(
        square[2], square[7], square[6], square[5], strict=True))
    negative_bell = tuple(-entry for entry in bell)

    # The laboratory inverse carries the four coordinate axes into frame j
    # exactly when U * frame(j) is a signed permutation.
    def row_of(double_u):
        rows = [j for j, frame in enumerate(frames)
                if signed_permutation_at_scale_four(multiply(double_u, frame))]
        assert len(rows) == 1
        return rows[0]

    gates = tuple(map(doubled_beat, range(64)))
    assert all(multiply(transpose(g), g) == tuple(4*x for x in I) for g in gates)

    # Recover the finite gate products first, then lift their edges by parity.
    edges = {}
    queue = deque([TWO_I])
    known = {TWO_I}
    while queue:
        current = queue.popleft()
        edges[current] = tuple(divide(multiply(gate, current), 2) for gate in gates)
        for successor in edges[current]:
            if successor not in known:
                known.add(successor)
                queue.append(successor)
    rows = {u: row_of(u) for u in edges}
    pulled = {u: pullback(u, bell) for u in edges}

    # Every reachable product is a signed permutation of the nine square elements
    # with a row permutation and a column permutation.
    signed_square = {matrix: (i, 1) for i, matrix in enumerate(square)}
    signed_square.update({tuple(-x for x in matrix): (i, -1)
                          for i, matrix in enumerate(square)})
    for u in edges:
        indices = [signed_square[pullback(u, matrix)][0] for matrix in square]
        assert sorted(indices) == list(range(9))
        for r in range(3):
            assert len({indices[3*r+k] // 3 for k in range(3)}) == 1
        for k in range(3):
            assert len({indices[3*r+k] % 3 for r in range(3)}) == 1

    queue = deque([(TWO_I, 0)])
    witnesses = {(TWO_I, 0): ()}
    terminals = Counter()
    shortest = {}
    while queue:
        current, parity = queue.popleft()
        path = witnesses[current, parity]
        if pulled[current] in (bell, negative_bell):
            sign = 1 if pulled[current] == bell else -1
            terminals[sign, parity] += 1
            shortest.setdefault((sign, parity), path)
        for address, successor in enumerate(edges[current]):
            vertex = successor, parity ^ (rows[successor] != 2)
            if vertex not in witnesses:
                witnesses[vertex] = (*path, address)
                queue.append(vertex)

    def word_facts(word):
        current = TWO_I
        row_word = []
        for address in word:
            current = edges[current][address]
            row_word.append(rows[current])
        return {
            "addresses": word,
            "pullback_rows": row_word,
            "twice_product": current,
            "pulled_reader": pulled[current],
            "n_minus_3m_parity": (len(word) - 3 * row_word.count(2)) % 2,
        }

    words = [word_facts(w) for w in ((0, 10), (11, 16, 11, 16, 0, 10),
                                    (2,), (4,), (0, 12))]
    assert [(f["pullback_rows"], f["pulled_reader"]) for f in words[:3]] == [
        ([0, 0], bell), ([2, 0, 2, 0, 0, 0], bell), ([1], bell)]
    assert all(f["twice_product"] == TWO_I for f in words[:2])
    assert len(edges) == 576 and len(witnesses) == 1152
    assert terminals == {(-1, 0): 8, (-1, 1): 8, (1, 0): 8, (1, 1): 8}
    assert shortest == {(-1, 0): (0, 12), (-1, 1): (4,), (1, 0): (), (1, 1): (2,)}
    for r, frame in enumerate(frames):
        for position, matrix in enumerate(square):
            transformed = pullback(frame, matrix)
            assert all(transformed[4*i+j] == 0 for i, j in product(AXES, repeat=2)
                       if i != j) == (position // 3 == r)

    # Block basis scaled by sqrt(2), so pullbacks here use division by 2.
    h = (1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, -1, -1, 0, 1, 0)

    def block(matrix):
        return divide(multiply(multiply(transpose(h), matrix), h), 2)

    block_bell = (2, 2, 0, 0, 2, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    assert block(bell) == block_bell
    positive_block = (2, 2, 2, -2)
    negative_block = tuple(-x for x in positive_block)
    reader_orbit = set(pulled.values())
    for reader in reader_orbit:
        block_reader = block(reader)
        plus = tuple(block_reader[i] for i in (0, 1, 4, 5))
        assert (plus in (positive_block, negative_block)) == (reader in (bell, negative_bell))

    w = (2, 1, 1, -2)
    seed_numerator = tuple(w[i] * w[j] for i, j in product(AXES, repeat=2))
    seed_score = Fraction(trace(multiply(seed_numerator, bell)), 10)
    assert seed_score == Fraction(14, 5)
    # Verify the frame projection on the full invariant block subspace.
    block_basis = ((1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0),
                   (0, 0, 0, 1, 0), (0, 0, 0, 0, 1))

    def twice_state(p, q, u, v, t):
        return (p+v, u, 0, 0, u, p-v, 0, 0, 0, 0, q+t, 0, 0, 0, 0, q-t)

    block_square = tuple(map(block, square))
    for r in range(3):
        basis = (I, *block_square[3*r:3*r+3])
        for p, q, u, v, t in block_basis:
            x = twice_state(p, q, u, v, t)
            actual = tuple(sum(Fraction(trace(multiply(x, e)), 4) * e[j]
                               for e in basis) for j in range(16))
            half_trace = Fraction(p + q, 2)
            plus_v, minus_t = Fraction(v+t, 2), Fraction(v-t, 2)
            projected = ((half_trace, half_trace, 0, plus_v, plus_v),
                         (half_trace, half_trace, 0, minus_t, -minus_t),
                         (p, q, u, 0, 0))[r]
            assert actual == twice_state(*projected)

    compression_coefficient = 2*Fraction(1, 8)**2 + (1+Fraction(1, 2))/8
    assert compression_coefficient == Fraction(7, 32)
    return {
        "pin": PIN,
        "tree": git("rev-parse", f"{PIN}^{{tree}}").decode().strip(),
        "source_sha256": source_hashes,
        "distinct_gate_matrices": len(set(gates)),
        "products": len(edges),
        "product_row_counts": dict(Counter(rows.values())),
        "product_edges": len(edges)*len(gates),
        "signed_square_images_checked": len(edges)*len(square),
        "distinct_pulled_readers": len(reader_orbit),
        "parity_contexts": len(witnesses),
        "bell_terminal_counts": [{"sign": sign, "parity": parity, "count": count,
                                  "shortest_word": shortest[sign, parity]}
                                 for (sign, parity), count in sorted(terminals.items())],
        "word_facts": words,
        "frame_diagonalization_checks": 27,
        "block_projection_basis_checks": 15,
        "seed_score": str(seed_score),
        "weighted_compression_over_L": str(compression_coefficient),
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2, sort_keys=True))
