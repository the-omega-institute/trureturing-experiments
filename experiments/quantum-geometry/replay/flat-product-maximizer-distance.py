"""Exact replay for the five-by-five flat Gram distance bound."""

from fractions import Fraction
from itertools import combinations, product

CELLS = tuple(product(range(5), repeat=2))
POSITIONS = {cell: index for index, cell in enumerate(CELLS)}


def matrix(entry):
    return tuple(tuple(entry(i, j, k, l) for k, l in CELLS) for i, j in CELLS)


def vector(entries):
    return tuple(entries.get(cell, 0) for cell in CELLS)


def linear_combination(*terms):
    return tuple(
        tuple(sum(scale * mat[i][j] for scale, mat in terms) for j in range(len(CELLS)))
        for i in range(len(CELLS))
    )


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def inner(left, right):
    return sum(dot(x, y) for x, y in zip(left, right))


def apply(mat, v):
    return tuple(dot(row, v) for row in mat)


def scale_vector(scalar, v):
    return tuple(scalar * x for x in v)


def partial_transpose(mat):
    return matrix(lambda i, j, k, l: mat[POSITIONS[k, j]][POSITIONS[i, l]])


def flat_projection(mat):
    half = Fraction(1, 2)
    return linear_combination((half, mat), (-half, partial_transpose(mat)))


def epsilon(*indices):
    if set(indices) != set(range(4)):
        return 0
    return (-1) ** sum(i > j for i, j in combinations(indices, 2))


def scalar_blocks():
    """Orthogonal vectors with their eigenvalues for A, C and D."""
    for k in range(1, 4):
        entries = {(i, i): 1 for i in range(k)}
        entries[k, k] = -k
        yield vector(entries), (-1, 0, 0)
    for i, j in combinations(range(4), 2):
        yield vector({(i, j): 1, (j, i): 1}), (-1, 0, 0)
    for i in range(4):
        yield vector({(i, 4): 1, (4, i): 1}), (0, -1, 0)
        yield vector({(i, 4): 1, (4, i): -1}), (0, 1, 0)
    for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        for sign in (-1, 1):
            entries = {(i, j): 1, (j, i): -1, (k, l): sign, (l, k): -sign}
            yield vector(entries), (1, 0, 2 * sign * epsilon(i, j, k, l))


def matrix_data():
    identity = matrix(lambda i, j, k, l: int((i, j) == (k, l)))
    identity_four = matrix(
        lambda i, j, k, l: int((i, j) == (k, l) and max(i, j) < 4)
    )
    swap = matrix(lambda i, j, k, l: int((i, j) == (l, k)))
    swap_four = matrix(
        lambda i, j, k, l: int((i, j) == (l, k) and max(i, j) < 4)
    )
    a = linear_combination((1, partial_transpose(swap_four)), (-1, swap_four))
    c = linear_combination((1, partial_transpose(swap)), (-1, swap), (-1, a))
    d = matrix(epsilon)
    sharp = linear_combination((1, identity), (1, a), (1, c), (1, d))
    kernel = linear_combination(
        (Fraction(1, 4), identity_four), (Fraction(-1, 4), swap_four), (Fraction(-1, 4), d)
    )
    omega_proj = matrix(lambda i, j, k, l: Fraction(int(i == j and k == l), 5))
    u = flat_projection(omega_proj)
    v = flat_projection(kernel)
    assert u == linear_combination((Fraction(1, 10), a), (Fraction(1, 10), c))
    assert v == linear_combination((Fraction(1, 8), a), (Fraction(-1, 4), d))
    for direction in (a, c, d):
        assert tuple(zip(*direction)) == direction
        assert partial_transpose(direction) == linear_combination((-1, direction))
    assert [inner(mat, mat) for mat in (a, c, d)] == [24, 16, 24]
    assert all(inner(left, right) == 0 for left, right in combinations((a, c, d), 2))
    multiplier = inner(u, v) / inner(v, v)
    assert multiplier == Fraction(4, 25)
    w = linear_combination((1, u), (-multiplier, v))
    assert w == linear_combination((Fraction(2, 25), a), (Fraction(1, 10), c), (Fraction(1, 25), d))
    assert inner(w, w) == inner(u, w) == Fraction(44, 125)
    assert inner(v, w) == 0
    assert inner(linear_combination((1, sharp), (-1, identity)), w) == Fraction(112, 25)
    assert inner(sharp, sharp) == 89
    return identity, a, c, d, sharp, kernel, w


def verify_blocks(a, c, d, sharp, kernel):
    omega_four = vector({(i, i): Fraction(1, 2) for i in range(4)})
    last = vector({(4, 4): 1})
    records = list(scalar_blocks())
    basis = [v for v, _ in records] + [omega_four, last]
    assert len(basis) == 25 and all(dot(v, v) > 0 for v in basis)
    assert all(dot(u, v) == 0 for u, v in combinations(basis, 2))

    scalar_spectrum = []
    kernel_rank = 0
    for v, eigenvalues in records:
        for direction, value in zip((a, c, d), eigenvalues):
            assert apply(direction, v) == scale_vector(value, v)
        on_kernel = int(eigenvalues[2] == -2)
        kernel_rank += on_kernel
        assert apply(kernel, v) == scale_vector(on_kernel, v)
        value = 1 + sum(eigenvalues)
        assert not on_kernel or value == 0
        scalar_spectrum.append(value)
    assert kernel_rank == 3
    for direction, first, second in (
        (a, scale_vector(3, omega_four), scale_vector(0, last)),
        (c, scale_vector(2, last), scale_vector(2, omega_four)),
        (d, scale_vector(0, omega_four), scale_vector(0, last)),
        (kernel, scale_vector(0, omega_four), scale_vector(0, last)),
    ):
        assert apply(direction, omega_four) == first
        assert apply(direction, last) == second

    top = vector({(i, i): 1 for i in range(5)})
    zero = vector({(i, i): Fraction(1, 2) for i in range(4)} | {(4, 4): -2})
    assert apply(sharp, top) == scale_vector(5, top)
    assert apply(sharp, zero) == scale_vector(0, zero)
    spectrum = sorted(scalar_spectrum + [5, 0], reverse=True)
    assert spectrum == [5] + [4] * 3 + [2] * 4 + [0] * 17
    assert sum(spectrum) == 25 and sum(value ** 2 for value in spectrum) == 89
    assert all(5 - value <= (5 - value) ** 2 and 2 * value <= value ** 2 for value in spectrum)
    return [eigenvalues for _, eigenvalues in records]


def verify_defect_polynomial():
    # In h(5 + 6t/25 - h), the constant and linear coefficients in h
    # come from shifting the characteristic polynomial by lambda = 5 - h.
    # Write the two-by-two block entries as an intercept plus a slope in t.
    diagonal, diagonal_slope = 4, -3 * Fraction(2, 25)
    border, border_slope = 2, -2 * Fraction(1, 10)
    trace_at_zero = diagonal + 1
    determinant = (
        diagonal - border ** 2,
        diagonal_slope - 2 * border * border_slope,
        -border_slope ** 2,
    )
    assert determinant == (0, Fraction(14, 25), Fraction(-1, 25))
    constant_at_five = (
        25 - 5 * trace_at_zero + determinant[0],
        -5 * diagonal_slope + determinant[1],
        determinant[2],
    )
    assert constant_at_five == (0, Fraction(44, 25), Fraction(-1, 25))
    assert (10 - trace_at_zero, -diagonal_slope) == (5, Fraction(6, 25))
    discriminant = (
        25,
        10 * Fraction(6, 25) - 4 * constant_at_five[1],
        Fraction(6, 25) ** 2 - 4 * constant_at_five[2],
    )
    assert discriminant == (25, Fraction(-116, 25), Fraction(136, 625))


def verify_witnesses(identity, sharp, w, scalar_eigenvalues):
    signs = (-1, -1, 1, 1, 1)
    target = matrix(lambda i, j, k, l: signs[j] * signs[l] * sharp[POSITIONS[i, j]][POSITIONS[k, l]])
    assert target != sharp
    orbit_delta = linear_combination((1, sharp), (-1, target))
    target_radius = linear_combination((1, target), (-1, identity))
    assert inner(target_radius, target_radius) == 64
    assert inner(w, orbit_delta) <= inner(orbit_delta, orbit_delta)

    kappa = Fraction(44, 125)
    for n in (3, 10, 100, 1000):
        t = Fraction(1, n)
        a, b, c = 1 - 2 * t / 25, 1 - t / 10, 1 - t / 25
        assert all(0 <= 1 + dot((a, b, c), values) <= 4 for values in scalar_eigenvalues)
        assert 1 + a - 2 * c == 0
        assert 1 + 3 * a - 4 * b ** 2 == t * (14 - t) / 25 > 0
        assert 5 - kappa * t > 4
        raw_witness = linear_combination((1, sharp), (-t, w))
        eta = t ** 2
        witness = linear_combination((eta, identity), (1 - eta, raw_witness))
        direction = linear_combination((1, witness), (-1, identity))
        assert partial_transpose(direction) == linear_combination((-1, direction))
        distance = linear_combination((1, witness), (-1, sharp))
        distance_squared = inner(distance, distance)
        assert distance_squared == (
            64 * eta ** 2 + Fraction(224, 25) * eta * (1 - eta) * t
            + kappa * (1 - eta) ** 2 * t ** 2
        )
        raw_gap = inner(orbit_delta, orbit_delta) - 2 * t * inner(w, orbit_delta)
        assert raw_gap >= (1 - 2 * t) * inner(orbit_delta, orbit_delta) > 0
        other_distance = linear_combination((1, witness), (-1, target))
        assert inner(other_distance, other_distance) - distance_squared == (1 - eta) * raw_gap

        # Bracket the smaller defect root using the increasing quadratic
        # h -> h(5 + 6t/25 - h) below its vertex.
        coefficient = 5 + 6 * t / 25
        constant = t * (44 - t) / 25
        low, high = constant / coefficient, kappa * t
        assert 0 < low < high < coefficient / 2
        assert low * (coefficient - low) < constant < high * (coefficient - high)
        defect_low = 4 * eta + (1 - eta) * low
        defect_high = 4 * eta + (1 - eta) * high
        ratio_low = distance_squared / defect_high ** 2
        ratio_high = distance_squared / defect_low ** 2
        assert 1 / kappa < ratio_low < ratio_high
        print(f"n={n}, positive floor={eta}, squared distance={distance_squared}, "
              f"ratio in ({ratio_low}, {ratio_high})")


def verify_alternating_perturbation(d, sharp, kernel, w, scalar_eigenvalues):
    four = linear_combination((Fraction(1, 2), d), (1, kernel))
    omega = vector({(i, i): 1 for i in range(5)})
    zero = vector({(i, i): Fraction(1, 2) for i in range(4)} | {(4, 4): -2})
    assert dot(omega, omega) == dot(zero, zero) == 5 and dot(omega, zero) == 0
    for v, eigenvalues in scalar_blocks():
        assert apply(four, v) == scale_vector(int(1 + sum(eigenvalues) == 4), v)
    for v in (omega, zero):
        assert apply(four, v) == apply(d, v) == scale_vector(0, v)
    for eigenvalue in (0, 2, 4, 5):
        assert 2 * (4 - eigenvalue) <= (4 - eigenvalue) ** 2
        assert 2 * eigenvalue <= eigenvalue ** 2

    half = Fraction(1, 2)
    for t, s in ((0, 0), (half, 0), (0, half)):
        coefficients = (
            1 - Fraction(2, 25) * t,
            1 - Fraction(1, 10) * t,
            1 - Fraction(1, 25) * t - s,
        )
        assert all(0 <= 1 + dot(coefficients, values) <= 4 for values in scalar_eigenvalues)
        for values in scalar_eigenvalues:
            eigenvalue = 1 + dot(coefficients, values)
            if values[2] == 2:
                assert eigenvalue == 4 - Fraction(4, 25) * t - 2 * s >= 3
            else:
                assert eigenvalue <= 2

    kappa, border, bottom = Fraction(44, 125), Fraction(3, 125), Fraction(14, 125)
    assert apply(w, omega) == tuple(kappa * x - border * y for x, y in zip(omega, zero))
    assert apply(w, zero) == tuple(-border * x - bottom * y for x, y in zip(omega, zero))
    assert 5 * bottom == Fraction(14, 25)
    assert kappa * bottom + border ** 2 == Fraction(1, 25)
    assert 5 - (kappa + bottom) / 2 > 4
    alpha = border ** 2 / 4
    assert alpha == Fraction(9, 62500) and 0 < alpha / (2 * kappa) < half
    assert 8 * alpha / kappa ** 2 == Fraction(9, 968) < Fraction(1, 100)
    assert (inner(w, w), inner(w, d), inner(d, d)) == (kappa, Fraction(24, 25), 24)

    t, s = Fraction(1, 4), Fraction(1, 8)
    upper, offdiag, lower = 5 - kappa * t, border * t, bottom * t
    assert 10 - upper - lower == Fraction(253, 50)
    assert (upper - lower) ** 2 + 4 * offdiag ** 2 == Fraction(59634, 50 ** 2)
    h_upper = kappa * t
    assert h_upper == Fraction(11, 125)
    gaps, distances = [], []
    measurements = (
        (0, Fraction(99, 25), Fraction(43391, 500)),
        (s, Fraction(371, 100), Fraction(81217, 1000)),
    )
    for extra, second, purity in measurements:
        gram = linear_combination((1, sharp), (-t, w), (-extra, d))
        delta = linear_combination((1, gram), (-1, sharp))
        distance_squared = inner(delta, delta)
        assert distance_squared == kappa * t ** 2 + Fraction(48, 25) * t * extra + 24 * extra ** 2
        assert second == 4 - 4 * t / 25 - 2 * extra
        assert distance_squared == Fraction(196, 625) * t ** 2 + 6 * (4 - second - 2 * t / 25) ** 2
        assert inner(gram, gram) == purity
        assert purity == 65 - 176 * t / 25 + Fraction(196, 625) * t ** 2 + 24 * (1 - t / 25 - extra) ** 2
        assert purity == (
            65 + 6 * (second - 2) ** 2 + (24 * (second - 2) - 176) * t / 25
            + Fraction(220, 625) * t ** 2
        )
        distances.append(distance_squared)
        gaps.append(1 - 2 * (t + extra))
    assert gaps == [half, Fraction(1, 4)]
    assert distances == [Fraction(11, 500), Fraction(457, 1000)]
    assert distances[1] / distances[0] == Fraction(457, 22)
    assert distances[1] / h_upper ** 2 == Fraction(57125, 968) > 1 / kappa + t / 100
    print("Checked D = 2(P4 - K), the orbit spectral inequalities, and the parameter triangle.")
    print("Checked the common leading block and the unperturbed ratio slope bound 9/968.")
    print("t=1/4, s=0 or 1/8: common defect (253 - sqrt(59634))/100.")
    print("Squared minima 11/500 and 457/1000 (factor 457/22), with gaps 1/2 and 1/4.")


def weighted_edge_gram(identity, d, c, offsets, b):
    """Construct the rational Gram and its joint eigenvectors with the anchor."""
    matchings = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
    assert sum(offsets) == 0
    weights = {(i, 4): c for i in range(4)}
    basis = [
        (vector({(i, i): 1 for i in range(5)}), 1 + 4 * c, 5),
        (vector({(i, i): 1 for i in range(4)} | {(4, 4): -4}), 1 - c, 0),
    ]
    for ((i, j), (k, l)), offset in zip(matchings, offsets):
        weights[i, j] = weights[k, l] = c + offset
        diagonal = vector({(i, i): 1, (j, j): 1, (k, k): -1, (l, l): -1})
        basis.append((diagonal, 1 - c + 2 * offset, 0))
        for sign, anchor_value in ((1, 4), (-1, 0)):
            phase = sign * epsilon(i, j, k, l)
            skew = vector({(i, j): 1, (j, i): -1, (k, l): phase, (l, k): -phase})
            basis.append((skew, 1 + c + offset + 2 * sign * b, anchor_value))
    entries = {}
    for (i, j), weight in weights.items():
        entries[i, i, j, j] = entries[j, j, i, i] = weight
        entries[i, j, j, i] = entries[j, i, i, j] = -weight
        symmetric = vector({(i, j): 1, (j, i): 1})
        basis.append((symmetric, 1 - weight, 0))
    for i in range(4):
        skew = vector({(i, 4): 1, (4, i): -1})
        basis.append((skew, 1 + c, 2))
    edges = matrix(lambda i, j, k, l: entries.get((i, j, k, l), 0))
    return linear_combination((1, identity), (1, edges), (b, d)), basis


def verify_spectral_collision(identity, d, sharp):
    c = Fraction(24, 25)
    h, q, p = Fraction(4, 25), Fraction(78203, 20000), Fraction(16890058427, 200000000)
    records = (
        ((Fraction(1, 100), Fraction(-1, 200), Fraction(-1, 200)),
         Fraction(38803, 40000), Fraction(297, 20000), Fraction(17338427, 200000000)),
        ((Fraction(101, 10000), Fraction(139, 20000), Fraction(-341, 20000)),
         Fraction(38801, 40000), Fraction(29, 10000), Fraction(17818427, 200000000)),
    )
    for offsets, b, floor, minimum in records:
        gram, basis = weighted_edge_gram(identity, d, c, offsets, b)
        assert gram == tuple(zip(*gram))
        delta = linear_combination((1, gram), (-1, identity))
        assert partial_transpose(delta) == linear_combination((-1, delta))
        assert sum(gram[i][i] for i in range(25)) == 25
        assert len(basis) == 25 and all(dot(v, v) > 0 for v, _, _ in basis)
        assert all(dot(u, v) == 0 for (u, _, _), (v, _, _) in combinations(basis, 2))
        for v, value, anchor_value in basis:
            assert apply(gram, v) == scale_vector(value, v)
            assert apply(sharp, v) == scale_vector(anchor_value, v)

        spectrum = sorted((value for _, value, _ in basis), reverse=True)
        assert spectrum[-1] == floor > 0 and sum(spectrum) == 25
        assert 5 - spectrum[0] == h and spectrum[1] == q and spectrum.count(q) == 1
        assert inner(gram, gram) == sum(value ** 2 for value in spectrum) == p
        offset_square = sum(offset ** 2 for offset in offsets)
        assert p == 25 + 40 * c ** 2 + 8 * offset_square + 24 * b ** 2
        # Each rank-k projector contributes at most the sum of the top k eigenvalues.
        ranks = (1, 4, 8)
        assert all(spectrum[k - 1] > spectrum[k] for k in ranks)
        ordered_basis = sorted(basis, key=lambda record: record[1], reverse=True)
        assert [anchor_value for _, _, anchor_value in ordered_basis] == [5] + [4] * 3 + [2] * 4 + [0] * 17
        cap = spectrum[0] + 2 * sum(spectrum[:4]) + 2 * sum(spectrum[:8])
        assert inner(gram, sharp) == 25 + 40 * c + 24 * b == cap
        difference = linear_combination((1, gram), (-1, sharp))
        assert inner(difference, difference) == p + 89 - 2 * cap == minimum
        assert minimum == 40 * (1 - c) ** 2 + 8 * offset_square + 24 * (1 - b) ** 2
    assert records[1][-1] - records[0][-1] == 48 * (records[0][1] - records[1][1]) == Fraction(3, 1250)

    # Bracket the compatible family parameters for each pair (h,q) and (h,p).
    lo, hi, s_hi = Fraction(227, 500), Fraction(91, 200), Fraction(1, 50)

    def defect_polynomial(t):
        return t ** 2 - (44 - 6 * h) * t + 25 * h * (5 - h)

    def family_purity(t, s):
        return 65 - 176 * t / 25 + Fraction(196, 625) * t ** 2 + 24 * (1 - t / 25 - s) ** 2

    assert defect_polynomial(lo) > 0 > defect_polynomial(hi)
    assert 2 * hi < 44 - 6 * h and hi + s_hi < Fraction(1, 2)
    assert 4 - 4 * lo / 25 - 2 * s_hi < q < 4 - 4 * hi / 25
    assert family_purity(lo, s_hi) < p < family_purity(hi, 0)
    assert -Fraction(128, 25) + Fraction(220, 625) < 0
    print(f"Two positive definite rational Grams share h={h}, lambda_2={q}, tr(G^2)={p}.")
    print("Attained squared minima 17338427/200000000 and 17818427/200000000 (gap 3/1250).")


def main():
    identity, a, c, d, sharp, kernel, w = matrix_data()
    eigenvalues = verify_blocks(a, c, d, sharp, kernel)
    verify_defect_polynomial()
    print("Checked flat projections, rank-three kernel projector, and the 25-dimensional block basis.")
    print("Squared norms 24, 16, 24. Dual multiplier 4/25. Squared norm of W 44/125.")
    print("Checked the defect polynomial and its exact discriminant.")
    verify_witnesses(identity, sharp, w, eigenvalues)
    print("Sharp limiting squared-distance coefficient 125/44 by the defect and distance formulas.")
    verify_alternating_perturbation(d, sharp, kernel, w, eigenvalues)
    verify_spectral_collision(identity, d, sharp)


if __name__ == "__main__":
    main()
