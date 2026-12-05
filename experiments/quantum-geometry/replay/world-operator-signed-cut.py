"""Exact partial transpose across the first qubit of the §39.13 world operator."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod

SIZE = 8
BLOCK = 4


def pinched_matrix(seed, eta):
    """Return an integer numerator and its positive scalar denominator."""
    a, b = eta.as_integer_ratio()
    matrix = [[u * v * (b if i == j else b - a) for j, v in enumerate(seed)]
              for i, u in enumerate(seed)]
    return matrix, b * sum(u * u for u in seed)


def partial_transpose(matrix):
    # Swap the two first-qubit indices of each matrix entry.
    return [[matrix[(j // BLOCK) * BLOCK + i % BLOCK][(i // BLOCK) * BLOCK + j % BLOCK]
             for j in range(SIZE)] for i in range(SIZE)]


def characteristic_polynomial(matrix):
    """Descending coefficients of det(x I - matrix) by Faddeev–LeVerrier."""
    work = [[int(i == j) for j in range(SIZE)] for i in range(SIZE)]
    coefficients = [1]
    for k in range(1, SIZE + 1):
        columns = list(zip(*work))
        work = [[sum(a * b for a, b in zip(row, column)) for column in columns]
                for row in matrix]
        coefficient, remainder = divmod(-sum(work[i][i] for i in range(SIZE)), k)
        assert remainder == 0
        coefficients.append(coefficient)
        for i in range(SIZE):
            work[i][i] += coefficient
    return coefficients


def psd_rank(matrix):
    """Rank of a PSD matrix, or None for a matrix with a negative eigenvalue."""
    rank = 0
    while matrix:
        pivot, *row = matrix[0]
        if pivot < 0 or (pivot == 0 and any(row)):
            return None
        tail = [r[1:] for r in matrix[1:]]
        if pivot:
            # The positive pivot times the Schur complement has the same inertia.
            rank += 1
            tail = [[pivot * entry - row[i] * row[j] for j, entry in enumerate(r)]
                    for i, r in enumerate(tail)]
        matrix = tail
    return rank


def purity(matrix, scale):
    # All input matrices are real symmetric.
    return Fraction(sum(entry**2 for row in matrix for entry in row), scale**2)


def check_flat_seed(seed, counts):
    d = sum(a * b for a, b in zip(seed[:BLOCK], seed[BLOCK:]))
    q = 16 - d**2
    pure, _ = pinched_matrix(seed, Fraction(0))
    coefficients = characteristic_polynomial(partial_transpose(pure))
    # x^4 ((x - 4)^2 - d^2) (x^2 - q).
    assert coefficients == [1, -8, 0, 8 * q, -q * q, 0, 0, 0, 0], seed

    for eta in counts:
        matrix, scale = pinched_matrix(seed, eta)
        assert all(8 * matrix[i][i] == scale for i in range(SIZE)), (seed, eta)
        assert purity(matrix, scale) == (1 + 7 * (1 - eta)**2) / 8, (seed, eta)
        # Tr[(X x I) Omega] samples the coherences connecting the two four-entry rows.
        m = Fraction(sum(matrix[i][i ^ BLOCK] for i in range(SIZE)), scale)
        assert m == (1 - eta) * d / 4, (seed, eta)
        rank = psd_rank(partial_transpose(matrix))
        npt = rank is None
        boundary = 16 * ((1 - eta)**2 - m**2)
        assert npt == (eta**2 < boundary), (seed, eta)
        if eta**2 == boundary:
            assert rank == (1 if eta == 0 else 7), (seed, eta)
        counts[eta] += npt
    return d


def check_controls():
    half = Fraction(1, 2)
    product_seed = (1,) * 8
    balanced_seed = (1, 1, 1, 1, 1, 1, -1, -1)
    budget = Fraction(21, 32)
    for seed, expected_npt in [(product_seed, False), (balanced_seed, True)]:
        matrix, scale = pinched_matrix(seed, half)
        assert 1 - purity(matrix, scale) == budget
        assert (psd_rank(partial_transpose(matrix)) is None) == expected_npt

    # The chapter's sparse Bell seed pinches to its own diagonal.
    eta = Fraction(4, 7)
    bell = (1, 0, 0, 0, 0, 0, 1, 0)
    matrix, scale = pinched_matrix(bell, eta)
    assert scale == 14 and 1 - purity(matrix, scale) == Fraction(20, 49)
    # Spectrum of the numerator: 7 twice, +3, -3, and four zeros.
    assert characteristic_polynomial(partial_transpose(matrix)) == [
        1, -14, 40, 126, -441, 0, 0, 0, 0
    ]
    print(f"Flat controls at eta=1/2: budget={budget}, product PPT, balanced NPT")
    print(f"Bell at eta={eta}: budget=20/49, least PT eigenvalue={Fraction(-3, scale)}")


def check_controlled_populations():
    # Numerator of I ⊗ (3Z + 4X)/5 ⊗ I in computational basis order.
    second_bit = 2
    gate = [[0] * SIZE for _ in range(SIZE)]
    for i, row in enumerate(gate):
        row[i] = -3 if i & second_bit else 3
        row[i ^ second_bit] = 4

    readings = Counter()
    for seed in product((-1, 1), repeat=SIZE):
        matrix, scale = pinched_matrix(seed, Fraction(1, 2))
        populations = []
        for i, row in enumerate(gate):
            numerator = sum(row[j] * matrix[j][k] * row[k]
                            for j in range(SIZE) for k in range(SIZE))
            population = Fraction(numerator, 25 * scale)
            orientation = -1 if i & second_bit else 1
            expected = Fraction(1, 8) + orientation * Fraction(3, 50) * seed[i] * seed[i ^ second_bit]
            assert population == expected, (seed, i)
            populations.append(population)
        assert sum(populations) == 1
        assert sum((p - Fraction(1, 8))**2 for p in populations) == Fraction(18, 625)
        bit_zero = sum(p for i, p in enumerate(populations) if not i & second_bit)
        readings[bit_zero] += 1
        if seed == (1,) * 8:
            assert bit_zero == Fraction(37, 50)
        if seed == (1,) * 6 + (-1,) * 2:
            assert bit_zero == Fraction(1, 2)

    assert readings == {Fraction(13, 50): 16, Fraction(19, 50): 64, Fraction(1, 2): 96,
                        Fraction(31, 50): 64, Fraction(37, 50): 16}
    print("Post-control P(second bit = 0):", {str(p): readings[p] for p in sorted(readings)})


def check_minor_derivatives(seed, velocity, eta):
    matrix, scale = pinched_matrix(seed, eta)
    # 8 clears the velocity denominators. The normalization is stationary.
    base = [[8 * entry for entry in row] for row in matrix]
    scale *= 8
    numerator, denominator = eta.as_integer_ratio()
    tangent = []
    for i in range(SIZE):
        row = []
        for j in range(SIZE):
            weight = denominator if i == j else denominator - numerator
            value = 8 * weight * (velocity[i]*seed[j] + seed[i]*velocity[j])
            assert value.denominator == 1
            row.append(value.numerator)
        tangent.append(row)

    # The characteristic polynomial is affine in each matrix row separately.
    base_coeffs = characteristic_polynomial(base)
    derivative = [0] * (SIZE + 1)
    for i in range(SIZE):
        changed = base.copy()
        changed[i] = [a + b for a, b in zip(base[i], tangent[i])]
        for k, coeff in enumerate(characteristic_polynomial(changed)):
            derivative[k] += coeff - base_coeffs[k]
    for k in range(1, SIZE + 1):
        actual = Fraction((-1)**k * derivative[k], scale**k)
        factor = eta**(k-1) * (eta + k*(1-eta))
        expected = 0 if k < 3 else factor * Fraction(180 * comb(5, k-3), 26**k)
        assert actual == expected, (eta, k, actual, expected)


def check_modular_response():
    # At full pinching the diagonal is m_i^2 / sum(m_j^2).
    seed = (1, 2, 4, 1, 1, 1, 1, 1)
    v = (4, -5, 1, 0, 0, 0, 0, 0)
    velocity = [Fraction(n, 2*m) for m, n in zip(seed, v)]
    matrix, norm = pinched_matrix(seed, Fraction(1))
    p = [Fraction(row[i], norm) for i, row in enumerate(matrix)]
    squared_velocity = [2*m*dm for m, dm in zip(seed, velocity)]
    norm_derivative = sum(squared_velocity)
    dp = [(dw - prob*norm_derivative) / norm for dw, prob in zip(squared_velocity, p)]
    assert norm == 26 and norm_derivative == 0
    assert dp == [Fraction(n, 26) for n in v]
    d_budget = -2 * sum(prob*dprob for prob, dprob in zip(p, dp))
    # Compute exp(26 Tr(K dρ)) with K fixed at the reference. All powers are integers.
    log_argument = prod(prob**(-n) for prob, n in zip(p, v))
    assert d_budget == 0 and log_argument == 64
    print(f"Full pinching: d(budget)={d_budget}, 26 d<K>=log({log_argument})")

    for eta in (Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(1)):
        check_minor_derivatives(seed, velocity, eta)
    print("All eight determinant coefficients checked at pinching 0, 1/3, 1/2, 1")

    # Full eigenspaces for the flat seed: the seed itself and seven differences e_j-e_0.
    matrix, scale = pinched_matrix((1,) * SIZE, Fraction(1, 2))
    high, low = Fraction(9, 16), Fraction(1, 16)
    for i, row in enumerate(matrix):
        assert sum(row) == scale * high
        for j in range(1, SIZE):
            assert row[j] - row[0] == scale * low * (int(i == j) - int(i == 0))
    assert high / low == 9 and 2 * (high - low) == 1
    print("Half-pinched flat seed: d<K> = log(9) d(budget)")


def check_thermal_path(seed):
    support = [i for i, x in enumerate(seed) if x]
    rank = len(support)
    flat = len({abs(seed[i]) for i in support}) == 1
    states = []
    for eta in (Fraction(0), Fraction(1, 4), Fraction(3, 4), Fraction(1)):
        matrix, scale = pinched_matrix(seed, eta)
        state = [[Fraction(x, scale) for x in row] for row in matrix]
        states.append(state)
        pure = states[0]
        if flat and eta:
            # H = -P on the occupied support; w = exp(beta).
            w = 1 if rank == 1 else (rank - (rank-1)*eta) / eta
            for i, j in product(range(SIZE), repeat=2):
                identity = int(i == j and i in support)
                gibbs = Fraction(identity + (w-1)*pure[i][j], rank-1+w)
                assert gibbs == state[i][j]

    first, second = states[1:3]
    for i, j in product(range(SIZE), repeat=2):
        comm = sum(first[i][k]*second[k][j] - second[i][k]*first[k][j]
                   for k in range(SIZE))
        assert comm == (second[j][j] - second[i][i]) * pure[i][j] / 2
        # X_ij and Z_ij on two independent preparations, i != j.
        if i != j:
            mean_xz = (first[i][j] + first[j][i]) * (second[j][j] - second[i][i])
            mean_zx = (first[j][j] - first[i][i]) * (second[i][j] + second[j][i])
            assert mean_xz - mean_zx == 2*comm
            if seed == (1, 2, 0, 0, 0, 0, 0, 0) and (i, j) == (0, 1):
                assert mean_xz - mean_zx == Fraction(6, 25)
                print(f"Two-copy XZ-ZX mean: {mean_xz - mean_zx}")
    assert flat == all(first[i][j] * (first[j][j]-first[i][i]) == 0
                       for i, j in product(support, repeat=2))

    # A uniform Walsh phase kick implements complete computational-basis dephasing.
    # Mix that kick with identity using eta=2/3 after the first eta=1/4.
    step_eta = Fraction(2, 3)
    for i, j in product(range(SIZE), repeat=2):
        phase_sum = sum((-1)**bin(mask & (i ^ j)).count("1") for mask in range(SIZE))
        kicked = phase_sum * first[i][j] / SIZE
        assert (1-step_eta)*first[i][j] + step_eta*kicked == second[i][j]
    for state in states:
        assert [state[i][i] for i in range(SIZE)] == [pure[i][i] for i in range(SIZE)]


def main():
    expected_counts = {
        Fraction(0): 224, Fraction(1, 2): 224,
        Fraction(31, 40): 224, Fraction(7, 9): 96,
        Fraction(4, 5): 0, Fraction(1): 0,
    }
    counts = dict.fromkeys(expected_counts, 0)
    classes = Counter(check_flat_seed(seed, counts) for seed in product((-1, 1), repeat=8))
    assert classes == {-4: 16, -2: 64, 0: 96, 2: 64, 4: 16}
    assert counts == expected_counts
    print("Sign vectors by row dot product:", dict(sorted(classes.items())))
    for eta, count in counts.items():
        print(f"eta={eta}: {count}/256 NPT")
    check_controls()
    check_controlled_populations()
    check_modular_response()
    seeds = [(0, 0, -3, 0, 0, 0, 0, 0), (2, 0, -2, 2, 0, 0, 0, 0),
             (1, -1)*4, (1, 2, 0, 0, 0, 0, 0, 0), (1, 2, -4, 1, 1, 1, 1, 1)]
    for seed in seeds:
        check_thermal_path(seed)
    print("Gibbs, commutator and dephasing controls passed for five seeds.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the exact checks.")
    main()
