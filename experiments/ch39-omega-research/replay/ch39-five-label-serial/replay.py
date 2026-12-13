"""Reproduce the five-label serial channel with standard-library exact arithmetic."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

X = range(4)
LABELS = range(5)
H = (-30, 64, 64, 66)
K = (Q(6, 41), Q(6, 41), Q(23, 164))
PAIRS = tuple(product(X, repeat=2))
UPPER = tuple((x, y) for x, y in PAIRS if x <= y)


def zero():
    return [[0 for _ in X] for _ in X]


def multiply(a, b):
    return [[sum(a[x][z] * b[z][y] for z in X) for y in X] for x in X]


def commutator(a, b):
    ab, ba = multiply(a, b), multiply(b, a)
    return [[ab[x][y] - ba[x][y] for y in X] for x in X]


def char(z, x):
    return (-1) ** ((z & x).bit_count())


def apply_pauli(vector, axis, qubit):
    # Sparse computational-basis vector with coefficients i**phase.
    mask = 2 if qubit == 0 else 1
    out = {}
    for index, phase in vector.items():
        bit = int(bool(index & mask))
        new_index = index ^ mask if axis in (1, 2) else index
        new_phase = phase + (0, 1 + 2 * bit, 2 * bit)[axis - 1]
        out[new_index] = new_phase % 4
    return out


def gaussian_inner(left, right):
    powers = ((1, 0), (0, 1), (-1, 0), (0, -1))
    terms = [powers[(right[x] - left[x]) % 4] for x in left.keys() & right.keys()]
    return sum(pair[0] for pair in terms), sum(pair[1] for pair in terms)


def bell_paulis():
    # Missing factor 1/sqrt(2) in both columns is restored in each inner product.
    phi = {0: 0, 3: 0}
    e = [apply_pauli(phi, 2, 0)]
    for axis in (1, 2, 3):
        col = apply_pauli(apply_pauli(phi, axis, 1), 2, 0)
        e.append({index: (phase - 1) % 4 for index, phase in col.items()})
    for x, y in PAIRS:
        assert gaussian_inner(e[x], e[y]) == (2 * int(x == y), 0)

    operators = []
    for axis in (1, 2, 3):
        local = []
        for qubit in (0, 1):
            matrix = zero()
            for x, y in PAIRS:
                real, imag = gaussian_inner(e[x], apply_pauli(e[y], axis, qubit))
                assert real == 0 and imag % 2 == 0
                matrix[x][y] = imag // 2
            local.append(matrix)
        operators.append(local)
    return operators


def depolarized(x, y):
    return [[Q(int(x == y and a == b), 4) for b in X] for a in X]


def target(x, y, paulis):
    unit = zero()
    unit[x][y] = 1
    out = depolarized(x, y)
    for k, (left, right) in zip(K, paulis):
        value = commutator(left, commutator(right, unit))
        for a, b in PAIRS:
            out[a][b] += k * value[a][b] / 4
    return out


def principal_det(block, indices):
    total = 0
    size = len(indices)
    for perm in permutations(range(size)):
        inversions = sum(perm[i] > perm[j] for i in range(size) for j in range(i + 1, size))
        term = (-1) ** inversions
        for i, index in enumerate(indices):
            term *= block[index][indices[perm[i]]]
        total += term
    return total


def psd_rank(block):
    rank = 0
    for size in range(1, 5):
        for indices in combinations(X, size):
            value = principal_det(block, indices)
            assert value >= 0, (indices, value)
            if value > 0:
                rank = size
    return rank


def annihilates(block, vector):
    return all(sum(block[x][y] * vector[y] for y in X) == 0 for x in X)


def verify(cert):
    partition = cert["label_partition_by_shift_and_character"]
    assert len(partition) == 4 and all(len(row) == 4 for row in partition)
    assert all(type(j) is int and j in LABELS for row in partition for j in row)
    atoms = [[(s, z) for s, z in PAIRS if partition[s][z] == j] for j in LABELS]
    counts = [len(group) for group in atoms]
    assert counts == [3, 3, 3, 3, 4]
    p = [Q(n, 16) for n in counts]

    den = cert["weighted_decoder_common_denominator"]
    table = cert["weighted_decoder_choi_upper_numerators"]
    assert type(den) is int and den > 0 and len(table) == 5
    integer_blocks = []
    for j in LABELS:
        assert len(table[j]) == 4
        label = []
        for r in X:
            entries = table[j][r]
            assert len(entries) == 10 and all(type(n) is int for n in entries)
            block = zero()
            for (x, y), entry in zip(UPPER, entries):
                block[x][y] = block[y][x] = entry
            label.append(block)
        integer_blocks.append(label)
    decoder_ranks = [[psd_rank(block) for block in label] for label in integer_blocks]
    for j, x in product(LABELS, X):
        assert sum(integer_blocks[j][r][x][x] for r in X) == p[j] * den
    for j in LABELS:
        for s, z in atoms[j]:
            # tr(H L U_s Z_z)=0 for each matched decoder Kraus matrix L.
            kernel_vector = [H[a ^ s] * char(z, a ^ s) for a in X]
            assert annihilates(integer_blocks[j][s], kernel_vector)
    assert all(decoder_ranks[j][s] == 4 - partition[s].count(j)
               for j, s in product(LABELS, X))

    weighted = [[[[Q(n, den) for n in row] for row in block] for block in label]
                for label in integer_blocks]
    targets = [zero() for _ in X]
    paulis = bell_paulis()
    for x, y in PAIRS:
        encoder_reset, decoder_reset, matched = zero(), zero(), zero()
        for j in LABELS:
            for r in X:
                decoder_reset[x ^ r][y ^ r] += weighted[j][r][x][y]
            for s, z in atoms[j]:
                phase = char(z, x ^ y)
                encoder_reset[x ^ s][y ^ s] += Q(phase, 16)
                for r in X:
                    matched[x ^ s ^ r][y ^ s ^ r] += (
                        Q(phase, counts[j]) * weighted[j][r][x ^ s][y ^ s]
                    )
        expected = target(x, y, paulis)
        assert encoder_reset == decoder_reset == depolarized(x, y)
        assert matched == expected
        for a, b in PAIRS:
            if x ^ a != y ^ b:
                assert expected[a][b] == 0
        for r in X:
            targets[r][x][y] = expected[x ^ r][y ^ r]
    target_ranks = [psd_rank(block) for block in targets]
    assert target_ranks == [3, 4, 4, 4] and annihilates(targets[0], H)
    assert sum(k * k for k in K) == Q(1, 16)
    assert targets[0][0][0] == Q(153, 328) > Q(1, 4)
    assert all(targets[0][x][y] != 0 for x, y in UPPER if x < y)
    cubic = [h ** 3 for h in H]
    moment = sum(cubic[x] * targets[0][x][y] * cubic[y] for x, y in PAIRS)
    assert moment > 0

    npt = []
    for j in LABELS:
        witness = None
        for r in X:
            pt = [[weighted[j][r ^ x ^ y][x][y] / p[j] for y in X] for x in X]
            for x, y in combinations(X, 2):
                minor = principal_det(pt, (x, y))
                if minor < 0 and witness is None:
                    witness = {"label": j, "displacement": r, "indices": [x, y],
                               "signed_principal_minor": str(minor)}
        if witness is not None:
            npt.append(witness)

    return {
        "weights": [str(w) for w in p],
        "encoder_choi_ranks": counts,
        "decoder_choi_block_ranks": decoder_ranks,
        "decoder_choi_ranks": [sum(row) for row in decoder_ranks],
        "target_choi_block_ranks": target_ranks,
        "target_kernel_diagonal": list(H),
        "unnormalized_target_choi_quadratic_at_H_cubed": str(moment),
        "target_bell_same_input_output_population_at_zero": str(targets[0][0][0]),
        "encoder_population_ranks_on_each_Bell_basis_projector": [
            len({s for s, _ in group}) for group in atoms
        ],
        "decoder_npt_witnesses": npt,
        "decoder_principal_minors_checked": 300,
        "target_principal_minors_checked": 60,
        "decoder_trace_rows_checked": 20,
        "encoder_atom_kernel_vectors_checked": 16,
        "exact_entries_checked_per_channel_identity": 256,
    }


if __name__ == "__main__":
    value = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    if "conclusion" in value:
        value = value["conclusion"]["construction"]["certificate"]
    print(json.dumps(verify(value), indent=2))
