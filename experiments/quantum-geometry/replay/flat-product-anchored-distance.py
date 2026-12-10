"""Exact rational witnesses for the anchored 5-by-5 Frobenius distance."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


AXES = range(5)
CELLS = tuple(product(AXES, repeat=2))
SIZE = len(CELLS)


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def transpose(matrix):
    return list(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return [[sum(a * b for a, b in zip(row, column) if a and b)
             for column in columns] for row in left]


def affine(left, right, scale):
    return [[a + scale * b for a, b in zip(row_a, row_b)]
            for row_a, row_b in zip(left, right)]


def scale_matrix(matrix, factor):
    return [[factor * entry for entry in row] for row in matrix]


def conjugate(matrix, transform):
    return multiply(multiply(transpose(transform), matrix), transform)


def tensor(left, right):
    return [[left[i][k] * right[j][l] for k, l in CELLS] for i, j in CELLS]


def rotation(i, j, cosine, sine):
    # The displayed 2-by-2 block has determinant cosine^2 + sine^2.
    require(cosine**2 + sine**2 == 1, "SO(5) rotation block")
    matrix = identity(5)
    matrix[i][i], matrix[i][j] = cosine, -sine
    matrix[j][i], matrix[j][j] = sine, cosine
    require(multiply(transpose(matrix), matrix) == identity(5), "SO(5) orthogonality")
    return matrix


def volume(indices):
    if len(set(indices)) != len(indices):
        return 0
    inversions = sum(a > b for i, a in enumerate(indices) for b in indices[i + 1:])
    return (-1)**inversions


def four_form_kernel(normal):
    return [[sum(normal[m] * Fraction(volume((m, i, j, k, l)), 2) for m in AXES)
             for k, l in CELLS] for i, j in CELLS]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def inner(left, right):
    return sum(dot(row_a, row_b) for row_a, row_b in zip(left, right))


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def check_flat(matrix, coefficient, label):
    # Collect every coefficient of x_i*x_k*y_j*y_l before comparing.
    terms = Counter()
    for row, (i, j) in zip(matrix, CELLS):
        for entry, (k, l) in zip(row, CELLS):
            x_pair = tuple(sorted((i, k)))
            y_pair = tuple(sorted((j, l)))
            terms[x_pair, y_pair] += entry
    expected = {((i, i), (j, j)): coefficient for i, j in CELLS}
    require({term: value for term, value in terms.items() if value} == expected, label)


def eval_polynomial(matrix, roots):
    """Evaluate the monic polynomial with the supplied roots, on the matrix."""
    unit = identity(SIZE)
    value = unit
    for root in roots:
        value = multiply(value, affine(matrix, unit, -root))
    return value


def check_spectrum(matrix, expected, label):
    require(all(tuple(row) == col for row, col in zip(matrix, transpose(matrix))),
            label + " symmetry")
    counts = Counter(expected)
    require(eval_polynomial(matrix, counts) == [[0] * SIZE for _ in CELLS],
            label + " spectral annihilator")
    for eigenvalue, multiplicity in counts.items():
        others = tuple(root for root in counts if root != eigenvalue)
        numerator = eval_polynomial(matrix, others)
        denominator = prod(eigenvalue - root for root in others)
        # By symmetry and the annihilator, this polynomial divided by the
        # denominator is the orthogonal projector for this eigenvalue.
        require(trace(numerator) == multiplicity * denominator, label + " multiplicity")
    require(len(expected) == SIZE and min(expected) >= 0, label + " PSD")


def check_raw(matrix, q, omega, label):
    spectrum = [5] + [2 + q] * 3 + [2] * 4 + [2 - q] * 3 + [0] * 14
    check_flat(matrix, 1, label + " product coefficients")
    check_spectrum(matrix, spectrum, label)
    require(dot(omega, omega) == 5, label + " anchor norm")
    require([dot(row, omega) for row in matrix] == [5 * x for x in omega],
            label + " anchor equation")
    require(trace(matrix) == 25, label + " trace")
    require(inner(matrix, matrix) == 65 + 6 * q**2, label + " squared trace")
    prefix = sum(spectrum[:5])
    require(prefix == 13 + 3 * q, label + " ordered prefix")
    return prefix


def check_distance(raw, target, q, prefix, omega, label):
    overlap = inner(raw, target)
    require(overlap == 65 + 12 * q, label + " attained overlap")
    difference = affine(raw, target, -1)
    distance_sq = inner(difference, difference)
    require(distance_sq == Fraction(2, 3) * (19 - prefix)**2, label + " raw distance")
    require(distance_sq == 6 * (2 - q)**2, label + " amplitude distance")

    inv_trace = Fraction(1, 25)
    state = scale_matrix(raw, inv_trace)
    maximizer = scale_matrix(target, inv_trace)
    check_flat(state, inv_trace, label + " state product coefficients")
    check_flat(maximizer, inv_trace, label + " maximizer product coefficients")
    require(trace(state) == trace(maximizer) == 1, label + " state traces")
    for matrix in (state, maximizer):
        require([dot(row, omega) for row in matrix] == [Fraction(x, 5) for x in omega],
                label + " state anchor equation")
    require(inner(maximizer, maximizer) == Fraction(89, 625), label + " purity")
    delta = affine(state, maximizer, -1)
    normalized_sq = inner(delta, delta)
    require(normalized_sq == distance_sq / Fraction(625), label + " distance scaling")
    require(normalized_sq == Fraction(2, 3) * (Fraction(19 - prefix, 25))**2,
            label + " state distance")
    return overlap, distance_sq, normalized_sq


def main():
    omega = [int(i == j) for i, j in CELLS]  # The rational vector sqrt(5) * v.
    base = [[int(i == j and k == l) + int(i == k and j == l) - int(i == l and j == k)
             for k, l in CELLS] for i, j in CELLS]
    axial = four_form_kernel((0, 0, 0, 0, 1))
    positive = affine(base, axial, 2)
    negative = affine(base, axial, -2)
    c, s = Fraction(4, 5), Fraction(3, 5)
    u = rotation(0, 4, c, s)
    paired = tensor(u, u)
    flip = rotation(0, 4, -1, 0)
    off_axis_kernel = four_form_kernel((s, 0, 0, 0, c))
    off_axis = affine(base, off_axis_kernel, 2)
    require(conjugate(positive, tensor(flip, flip)) == negative, "negative orbit point")
    require(conjugate(positive, paired) == off_axis, "off-axis orbit point")

    q0_prefix = check_raw(base, 0, omega, "input at q=0")
    for name, target in (("positive", positive), ("negative", negative),
                         ("off_axis", off_axis)):
        check_raw(target, 2, omega, name)
        overlap, raw_sq, state_sq = check_distance(base, target, 0, q0_prefix, omega, name)
        print(f"q=0 L={q0_prefix} target={name} overlap={overlap} "
              f"raw_sq={raw_sq} state_sq={state_sq}")

    targets = (positive, negative, off_axis)
    require(all(targets[i] != targets[j] for i, j in ((0, 1), (0, 2), (1, 2))),
            "distinct minimizing matrices")
    antipodal_delta = affine(positive, negative, -1)
    antipodal_sq = inner(antipodal_delta, antipodal_delta)
    require(antipodal_sq == 96, "antipodal squared separation")
    print(f"q=0 distinct_minimizers={len(targets)} antipodal_raw_sq={antipodal_sq}")

    # Move the actual anchor with two distinct local frames.
    w = rotation(1, 2, Fraction(5, 13), Fraction(12, 13))
    independent = tensor(u, w)
    rotated_omega = [dot(column, omega) for column in transpose(independent)]
    require(rotated_omega != omega, "anchor moved")
    rotated_target = conjugate(positive, independent)
    check_raw(rotated_target, 2, rotated_omega, "independently rotated target")
    for q in (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)):
        raw = conjugate(affine(base, axial, q), independent)
        prefix = check_raw(raw, q, rotated_omega, "independently rotated input")
        overlap, raw_sq, state_sq = check_distance(
            raw, rotated_target, q, prefix, rotated_omega, str(q))
        print(f"q={q} L={prefix} frame=independent overlap={overlap} "
              f"raw_sq={raw_sq} state_sq={state_sq}")

    fixed_delta = affine(affine(base, axial, 1), negative, -1)
    fixed_sq = inner(fixed_delta, fixed_delta)
    require(fixed_sq == 54, "distance to fixed opposite reference at q=1")
    print(f"q=1 fixed_opposite_raw_sq={fixed_sq} orbit_raw_sq=6")
    print("R90_ANCHORED_DISTANCE_REPLAY_OK")


if __name__ == "__main__":
    main()
