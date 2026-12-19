"""Replay the signed phase readout, measurement bases and PPT examples."""

from fractions import Fraction as Q
from itertools import combinations, product


DIM = 5
N = DIM * DIM
LABELS = range(DIM)
PAIRS = list(combinations(LABELS, 2))
SIGNS = (-1, 1)
REAL = (1, 0)
QUADRATURE = (0, 1)


def cell(i, j):
    return DIM * i + j


def identity():
    return [[int(i == j) for j in range(N)] for i in range(N)]


def transpose_second(matrix):
    return [
        [matrix[cell(i, ell)][cell(k, j)] for k, ell in product(LABELS, repeat=2)]
        for i, j in product(LABELS, repeat=2)
    ]


def add(first, second):
    return [[a + b for a, b in zip(left, right)] for left, right in zip(first, second)]


def scale(factor, matrix):
    return [[factor * entry for entry in row] for row in matrix]


def trace(matrix):
    return sum(matrix[i][i] for i in range(len(matrix)))


def frobenius_squared(matrix):
    return sum(entry**2 for row in matrix for entry in row)


def multiply_phase(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def raw_probability(matrix, a, b, s, t, phase_a, phase_b):
    indices = [cell(i, j) for i, j in product(a, b)]
    phases = [REAL, phase_b, phase_a, multiply_phase(phase_a, phase_b)]
    signs = [1, t, s, s * t]
    vectors = [(sign * real, sign * imaginary) for sign, (real, imaginary) in zip(signs, phases)]
    return Q(1, 4) * sum(
        matrix[i][j] * (vectors[m][0] * vectors[n][0] + vectors[m][1] * vectors[n][1])
        for m, i in enumerate(indices)
        for n, j in enumerate(indices)
    )


def parity(matrix, a, b, phase_a=QUADRATURE, phase_b=QUADRATURE):
    return Q(1, 4) * sum(
        s * t * raw_probability(matrix, a, b, s, t, phase_a, phase_b)
        for s, t in product(SIGNS, repeat=2)
    )


def graph_state(g, sign, aligned_shift=0):
    matrix = identity()
    for i, j in product(LABELS, repeat=2):
        diagonal_shift = aligned_shift if i == j else -Q(1, 4) * aligned_shift
        matrix[cell(i, j)][cell(i, j)] += diagonal_shift
    for i, k in PAIRS:
        value = g * sign(i, k)
        matrix[cell(i, i)][cell(k, k)] = matrix[cell(k, k)][cell(i, i)] = value
        matrix[cell(i, k)][cell(k, i)] = matrix[cell(k, i)][cell(i, k)] = -value
    return matrix


def constant_sign(i, k):
    return 1


def cycle_sign(i, k):
    return 1 if (k - i) % 5 in (1, 4) else -1


def check_general_measurement():
    # Strict diagonal dominance gives a physical state with nonzero components in both sectors.
    matrix = [
        [int(i == j) + Q((7 * (i + j) + i * j) % 19 - 9, 500) for j in range(N)]
        for i in range(N)
    ]
    offset = (trace(matrix) - N) / N
    for i in range(N):
        matrix[i][i] -= offset
        assert matrix[i][i] > sum(abs(matrix[i][j]) for j in range(N) if j != i)
    assert trace(matrix) == N
    pt = transpose_second(matrix)
    phase_a = (Q(3, 5), Q(4, 5))
    phase_b = (Q(5, 13), Q(12, 13))
    contrast_sum = 0
    unconditioned_second_moment = 0
    for (i, k), (j, ell) in product(PAIRS, repeat=2):
        a, b = (i, k), (j, ell)
        direct = matrix[cell(i, j)][cell(k, ell)]
        crossed = matrix[cell(i, ell)][cell(k, j)]
        even = (direct + crossed) / 2
        odd = (direct - crossed) / 2
        value = parity(matrix, a, b, phase_a, phase_b)
        conjugate = parity(matrix, a, b, phase_a, (phase_b[0], -phase_b[1]))
        assert value == even * phase_a[0] * phase_b[0] - odd * phase_a[1] * phase_b[1]
        assert value - conjugate == -2 * odd * phase_a[1] * phase_b[1]
        assert parity(matrix, a, b) == -odd
        assert parity(matrix, a, b, REAL, REAL) + parity(matrix, a, b) == crossed
        contrast_sum += (-4 * odd / N) ** 2
        probability_mass = sum(
            raw_probability(matrix, a, b, s, t, QUADRATURE, QUADRATURE)
            for s, t in product(SIGNS, repeat=2)
        ) / N
        diagonal_mass = sum(matrix[cell(p, q)][cell(p, q)] for p, q in product(a, b)) / N
        assert probability_mass == diagonal_mass
        unconditioned_second_moment += probability_mass
    odd_matrix = scale(Q(1, 2), add(matrix, scale(-1, pt)))
    assert Q(25, 100) * contrast_sum == frobenius_squared(odd_matrix) / N**2
    assert unconditioned_second_moment / 100 == Q(4, 25)


def check_separating_states():
    flat_non_ppt = graph_state(Q(1, 3), constant_sign)
    flat_ppt = graph_state(Q(1, 3), cycle_sign)
    for state in (flat_non_ppt, flat_ppt):
        assert trace(state) == N
        assert add(state, transpose_second(state)) == scale(2, identity())
        assert frobenius_squared(state) / N**2 == Q(53, 1125)
        for i, j in product(LABELS, repeat=2):
            if i != j:
                assert state[cell(i, j)][cell(i, j)] == 1
                assert abs(state[cell(i, j)][cell(j, i)]) == Q(1, 3)
    for a, b in product(PAIRS, repeat=2):
        assert abs(parity(flat_non_ppt, a, b)) == abs(parity(flat_ppt, a, b))
    complete = [[int(i != k) for k in LABELS] for i in LABELS]
    cycle = [[cycle_sign(i, k) if i != k else 0 for k in LABELS] for i in LABELS]
    for i, k in product(LABELS, repeat=2):
        assert complete[i][k] == 1 - int(i == k)
        assert sum(cycle[i][j] * cycle[j][k] for j in LABELS) == 5 * int(i == k) - 1
    assert 1 - Q(1, 3) * 4 == -Q(1, 3)
    assert 1 - Q(1, 3) > 0 and 1 - Q(5, 9) > 0
    for epsilon in (Q(1, 1000), Q(1, 20), Q(1, 2)):
        states = [graph_state(Q(1, 4), constant_sign, s * epsilon) for s in SIGNS]
        for a, b in product(PAIRS, repeat=2):
            assert parity(states[0], a, b) == parity(states[1], a, b)
        for s, state in zip(SIGNS, states):
            assert trace(state) == N
            pt = transpose_second(state)
            assert {sum(pt[cell(i, i)][cell(k, k)] for k in LABELS) for i in LABELS} == {s * epsilon}
            for k in LABELS:
                assert pt[cell(k, k)][cell(k, k)] + Q(1, 4) == Q(5, 4) + s * epsilon
            for i, k in PAIRS:
                assert pt[cell(i, k)][cell(i, k)] == 1 - s * epsilon / 4
                assert pt[cell(i, k)][cell(k, i)] == Q(1, 4)
            assert Q(3, 4) - epsilon > 0
            assert Q(3, 4) - epsilon / 4 > 0


def check_grouped_bases():
    """The 25 product bases cover the 100 ordered rectangles once each."""
    bases = [
        tuple(tuple(sorted(((midpoint - offset) % 5, (midpoint + offset) % 5)))
              for offset in (1, 2))
        for midpoint in LABELS
    ]
    for midpoint, basis in enumerate(bases):
        used = {index for pair in basis for index in pair}
        assert used == set(LABELS) - {midpoint}
    assert sorted(pair for basis in bases for pair in basis) == PAIRS

    rectangles = []
    for left_basis, right_basis in product(bases, repeat=2):
        active_cells = set()
        for (i, k), (j, ell) in product(left_basis, right_basis):
            cells = set(product((i, k), (j, ell)))
            assert active_cells.isdisjoint(cells)
            active_cells.update(cells)
            rectangles.append(((i, k), (j, ell)))
        assert len(active_cells) == 16
    assert sorted(rectangles) == list(product(PAIRS, repeat=2))


def check_spectral_margin():
    score_error = Q(1, 10000)
    coefficient_error = 25 * score_error / 4
    orientation = [[int(i < k) - int(k < i) for k in LABELS] for i in LABELS]
    cells = list(product(LABELS, repeat=2))
    errors = [[coefficient_error * orientation[i][k] * orientation[j][ell]
               for k, ell in cells]
              for i, j in cells]
    assert transpose_second(errors) == scale(-1, errors)
    row_bound = max(sum(map(abs, row)) for row in errors)
    assert row_bound == 16 * coefficient_error == Q(1, 100)
    assert frobenius_squared(errors) == (125 * score_error)**2
    assert 1 - Q(49, 50) - row_bound == Q(1, 100)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_general_measurement()
    check_grouped_bases()
    check_spectral_margin()
    check_separating_states()
    print("Exact phase probabilities, 25 measurement bases, spectral margins and PPT/NPT pairs verified.")
