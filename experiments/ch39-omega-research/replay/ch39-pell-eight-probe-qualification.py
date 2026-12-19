"""Replay the eight full-rank conditional probes on the #3754 four-slot code."""

import argparse
import json
from fractions import Fraction as F


# Like #3754, represent a Gaussian-rational matrix by its real and imaginary parts.
def real_matrix(entries):
    return tuple(tuple(entries(row, col) for col in range(4)) for row in range(4))


ZERO = real_matrix(lambda row, col: 0)


def diagonal(*values):
    return real_matrix(lambda row, col: values[row] if row == col else 0), ZERO


def add(*matrices):
    return tuple(
        tuple(tuple(map(sum, zip(*rows))) for rows in zip(*parts))
        for parts in zip(*matrices)
    )


def scale(factor, matrix):
    return tuple(tuple(tuple(factor * value for value in row) for row in part)
                 for part in matrix)


def adjoint(matrix):
    real, imag = matrix
    return tuple(zip(*real)), tuple(tuple(-entry for entry in col) for col in zip(*imag))


def multiply(left, right):
    a, b = left
    c, d = right

    def product(rows, columns):
        return tuple(tuple(sum(x * y for x, y in zip(row, col))
                           for col in zip(*columns)) for row in rows)

    ac, bd, ad, bc = product(a, c), product(b, d), product(a, d), product(b, c)
    real = real_matrix(lambda row, col: ac[row][col] - bd[row][col])
    imag = real_matrix(lambda row, col: ad[row][col] + bc[row][col])
    return real, imag


def trace(matrix):
    real, imag = (sum(part[j][j] for j in range(4)) for part in matrix)
    assert imag == 0
    return real


def expectation(effect, state):
    return trace(multiply(effect, state))


I = diagonal(1, 1, 1, 1)
P = diagonal(1, 1, 0, 0)
Q = diagonal(0, 0, 1, 1)
MIXTURE_WEIGHTS = (F(1, 4), F(3, 4))
PAULI_STEP = F(1, 16)


def block_paulis(first):
    second = first + 1
    x = real_matrix(lambda row, col: int((row, col) in ((first, second), (second, first))))
    y = real_matrix(lambda row, col: int((row, col) == (second, first))
                    - int((row, col) == (first, second)))
    z = real_matrix(lambda row, col: int((row, col) == (first, first))
                    - int((row, col) == (second, second)))
    return (x, ZERO), (ZERO, y), (z, ZERO)


PAULIS = block_paulis(0) + block_paulis(2)

# Rows |10>, |11>, |00>, |01> and columns 1, i, j, k. The unitary is M/sqrt(2).
M = (
    ((-1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 1, 0), (1, 0, 0, 0)),
    ((0, 0, 0, -1), (0, -1, 0, 0), (0, 1, 0, 0), (0, 0, 0, -1)),
)


def pullback(matrix):
    return scale(F(1, 2), multiply(multiply(adjoint(M), matrix), M))


def pell_projector():
    # Independently form A_Z = -i L_k from k times each quaternion basis vector.
    left_k = ((0, 0, 0, -1), (0, 0, -1, 0), (0, 1, 0, 0), (1, 0, 0, 0))
    axis = scale(-1, (ZERO, left_k))
    assert multiply(adjoint(M), M) == multiply(M, adjoint(M)) == scale(2, I)
    assert adjoint(axis) == axis and multiply(axis, axis) == I
    target = scale(F(1, 2), add(I, axis))
    assert target == pullback(P) and trace(target) == 2
    return target


def make_probes():
    probes = []
    for x in MIXTURE_WEIGHTS:
        state = add(scale(x / 2, P), scale((1 - x) / 2, Q))
        probes.append((f"mixture {x}", state, x, (F(1, 8), F(1, 8), F(3, 8), F(3, 8))))
    pauli_spectrum = (F(3, 16), F(1, 4), F(1, 4), F(5, 16))
    names = ("P X", "P Y", "P Z", "Q X", "Q Y", "Q Z")
    for name, direction in zip(names, PAULIS):
        state = add(scale(F(1, 4), I), scale(PAULI_STEP, direction))
        probes.append((name, state, F(1, 2), pauli_spectrum))
    return probes


def check_state(state, projector, target, spectrum):
    assert adjoint(state) == state and trace(state) == 1
    assert expectation(projector, state) == target
    # The first four power sums determine the spectrum by Newton identities.
    power = I
    for degree in range(1, 5):
        power = multiply(power, state)
        assert trace(power) == sum(value ** degree for value in spectrum)
    assert min(spectrum) > 0


def observations(a, b, state, target):
    success = expectation(add(a, b), state)
    assert 0 < success <= 1
    return success, expectation(a, state) / success - target


def matrix_rank(rows):
    echelon = []
    for row in rows:
        row = list(map(F, row))
        for pivot, previous in echelon:
            factor = row[pivot]
            row = [value - factor * entry for value, entry in zip(row, previous)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            echelon.append((pivot, [value / row[pivot] for value in row]))
    return len(echelon)


def supported_residual_rank(probes):
    p_basis = (P, *PAULIS[:3])
    q_basis = (Q, *PAULIS[3:])
    return matrix_rank([
        [(1 - x) * expectation(direction, state) for direction in p_basis]
        + [-x * expectation(direction, state) for direction in q_basis]
        for _, state, x, _ in probes
    ])


def diagonal_dominance_floor(matrix):
    real, imag = matrix
    assert adjoint(matrix) == matrix
    return min(real[j][j] - sum(abs(real[j][k]) + abs(imag[j][k])
                                for k in range(4) if j != k) for j in range(4))


def deletion_witness(missing):
    half_p, half_q = scale(F(1, 2), P), scale(F(1, 2), Q)
    if missing < 2:
        # Adjust the two Pauli triples to cancel the uniform residual at target 1/2.
        x = MIXTURE_WEIGHTS[1 - missing]
        leakage = F(1, 128)
        mean_shift = -(1 - x) / x * leakage
        pauli_coefficient = -4 * (mean_shift + leakage)
        a = add(half_p, scale(mean_shift, P), scale(leakage, Q),
                scale(pauli_coefficient, add(*PAULIS[:3])))
        b = add(half_q, scale(-pauli_coefficient, add(*PAULIS[3:])))
        assert expectation(Q, a) == 2 * leakage
    elif missing < 5:
        a, b = add(half_p, scale(F(1, 4), PAULIS[missing - 2])), half_q
    else:
        a, b = half_p, add(half_q, scale(F(1, 4), PAULIS[missing - 2]))
    assert diagonal_dominance_floor(a) >= 0
    assert diagonal_dominance_floor(b) >= 0
    assert diagonal_dominance_floor(add(I, scale(-1, add(a, b)))) > 0
    return a, b


def check_deletions(probes, pell_probes):
    witnesses = []
    for index, (name, _, _, _) in enumerate(probes):
        remaining = probes[:index] + probes[index + 1:]
        rank = supported_residual_rank(remaining)
        assert rank == (7 if index < 2 else 6)
        a, b = deletion_witness(index)
        pell_a, pell_b = pullback(a), pullback(b)
        errors = []
        for j, (_, state, target, _) in enumerate(probes):
            observed = observations(a, b, state, target)
            assert observed == observations(pell_a, pell_b, pell_probes[j], target)
            assert (observed[1] != 0) == (j == index)
            errors.append(observed[1])
        witnesses.append({
            "deleted_probe": name,
            "supported_residual_rank": rank,
            "deleted_probe_error": str(errors[index]),
        })
    return witnesses


def check_mixture_coefficients():
    def leakage_coefficients(x):
        return (1 - x) / x, -x / (1 - x)

    low, high = map(leakage_coefficients, MIXTURE_WEIGHTS)
    assert tuple(a - b for a, b in zip(low, high)) == (F(8, 3), F(8, 3))
    assert tuple((a + b) / 2 for a, b in zip(low, high)) == (F(5, 3), F(-5, 3))
    return ["8/3", "8/3"]


def check_rational_family(t, probes, pell_probes):
    h = 1 / (2 * (1 + t * t))
    delta, a = t * t * h, t * h
    swap = (real_matrix(lambda row, col: int(abs(row - col) == 2)), ZERO)
    accepted = add(scale(h, P), scale(delta, Q), scale(a, swap))
    other = add(scale(delta, P), scale(h, Q), scale(a, swap))
    success_effect = add(accepted, other)
    centered = add(success_effect, scale(F(-1, 2), I))
    radius = 2 * a
    assert a * a == h * delta and h + delta == F(1, 2)
    for effect in (accepted, other):
        assert adjoint(effect) == effect
        assert multiply(effect, effect) == scale(F(1, 2), effect)
    assert adjoint(centered) == centered and trace(centered) == 0
    assert multiply(centered, centered) == scale(radius ** 2, I)
    assert 0 < radius < F(1, 2)
    assert radius ** 2 == 4 * (F(1, 2) - delta) * delta

    pell_a, pell_b = pullback(accepted), pullback(other)
    errors = []
    for (_, state, x, _), pell_state in zip(probes, pell_probes):
        observed = observations(accepted, other, state, x)
        assert observed == observations(pell_a, pell_b, pell_state, x)
        assert observed == (F(1, 2), 2 * delta * (1 - 2 * x))
        errors.append(observed[1])
    assert errors == [delta, -delta, *([0] * 6)]
    return {
        "t": str(t),
        "success_on_each_probe": "1/2",
        "probe_errors": list(map(str, errors)),
        "worst_error": str(delta),
        "distance_H_from_scalars": str(radius),
    }


def matrix_entries(matrix):
    real, imag = matrix
    return [[[str(a), str(b)] for a, b in zip(real_row, imag_row)]
            for real_row, imag_row in zip(real, imag)]


def rational_parameter(text):
    try:
        t = F(text)
    except (ValueError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError("expected an exact rational") from error
    if not 0 < t < 1:
        raise argparse.ArgumentTypeError("expected a rational in (0, 1)")
    return t


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--t", action="append", type=rational_parameter,
                        help="rational family parameter in (0, 1)")
    args = parser.parse_args()
    parameters = args.t or [F(1, 2), F(1, 5), F(1, 20), F(1, 100)]

    assert len(PAULIS) == 6
    for i, direction in enumerate(PAULIS):
        assert adjoint(direction) == direction and trace(direction) == 0
        for j, other in enumerate(PAULIS):
            assert expectation(direction, other) == 2 * int(i == j)

    projector = pell_projector()
    probes = make_probes()
    pell_probes = [pullback(state) for _, state, _, _ in probes]
    assert len(probes) == 2 ** 2 + 2 ** 2
    rank = supported_residual_rank(probes)
    assert rank == 7
    probe_rows = []
    for (name, state, x, spectrum), pell_state in zip(probes, pell_probes):
        check_state(state, P, x, spectrum)
        check_state(pell_state, projector, x, spectrum)
        h = F(2, 5)
        assert observations(scale(h, P), scale(h, Q), state, x) == (h, 0)
        assert observations(scale(h, projector), scale(h, add(I, scale(-1, projector))),
                            pell_state, x) == (h, 0)
        probe_rows.append({
            "probe": name, "target": str(x), "spectrum": list(map(str, spectrum)),
            "quaternion_density": matrix_entries(pell_state),
        })
    print(json.dumps({
        "target": "positive A_Z, A_Z = -i L_k",
        "quaternion_order": ["1", "i", "j", "k"],
        "entry_format": "[real, imaginary], as exact rational strings",
        "quaternion_projector": matrix_entries(projector),
        "mixture_leakage_difference": check_mixture_coefficients(),
        "probes": probe_rows,
        "supported_residual_rank": rank,
        "single_deletion_witnesses": check_deletions(probes, pell_probes),
        "rational_family": [check_rational_family(t, probes, pell_probes) for t in parameters],
    }, indent=2))


if __name__ == "__main__":
    main()
