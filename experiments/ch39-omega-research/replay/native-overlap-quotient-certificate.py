from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

ROOT_SIGNS = tuple(product((-1, 1), repeat=4))
TETRAHEDRON = tuple(
    direction for direction in product((-1, 1), repeat=3)
    if direction[0] * direction[1] * direction[2] == 1
)
DEGREES = (2, 6, 8, 12)
SAMPLES = (
    (1, 0, 0, 0), (1, 1, 0, 0), (3, 1, 0, 0), (3, 1, 1, 0),
    (4, 2, 1, 0), (4, 2, 1, 1), (6, 4, 2, 1), (8, 4, 2, 1),
    (8, 5, 2, 1), (7, 3, 2, 1), (9, 3, 2, 1), (11, 4, 3, 1),
    (6, 3, 2, 1), (17, 8, 3, 1),
)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def cross(left, right):
    x, y, z = left
    a, b, c = right
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def short_root_moment(seed, degree):
    basis_sum = 2 * sum(value**degree for value in seed)
    half_units = sum(dot(seed, signs)**degree for signs in ROOT_SIGNS)
    return basis_sum + Fraction(half_units, 2**degree)


def short_root_gradient(seed, degree):
    return tuple(
        2 * degree * seed[j]**(degree - 1)
        + Fraction(sum(degree * signs[j] * dot(seed, signs)**(degree - 1)
                       for signs in ROOT_SIGNS), 2**degree)
        for j in range(4)
    )


def interchanged_seed(seed):
    w, x, y, z = seed
    return (w - x, w + x, y - z, y + z)


def invariants(seed):
    transformed = interchanged_seed(seed)
    return (dot(seed, seed),
            short_root_moment(seed, 6) - short_root_moment(transformed, 6) / 8,
            short_root_moment(seed, 8) + short_root_moment(transformed, 8) / 16,
            short_root_moment(seed, 12) - short_root_moment(transformed, 12) / 64)


def invariant_jacobian(seed):
    rows = [tuple(2 * value for value in seed)]
    transformed = interchanged_seed(seed)
    for degree, parity in ((6, -1), (8, 1), (12, -1)):
        a, b, c, d = short_root_gradient(transformed, degree)
        pullback = (a + b, b - a, c + d, d - c)
        rows.append(tuple(left + parity * right / 2**(degree // 2)
                          for left, right in zip(
                              short_root_gradient(seed, degree), pullback, strict=True)))
    return rows


def determinant(rows):
    total = Fraction()
    for order in permutations(range(len(rows))):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i + 1:])
        term = Fraction((-1)**inversions)
        for i, j in enumerate(order):
            term *= rows[i][j]
        total += term
    return total


def correlation_moment(seed, exponent):
    real, *imaginary = seed
    norm_square = dot(imaginary, imaginary)
    return sum(
        ((real * real - norm_square) * dot(left, right)
         + 2 * dot(left, imaginary) * dot(right, imaginary)
         - 2 * real * dot(cross(imaginary, left), right))**exponent
        for left, right in product(TETRAHEDRON, repeat=2)
    )


def monomial(powers, values):
    result = Fraction(1)
    for power, value in zip(powers, values, strict=True):
        result *= value**power
    return result


def interpolate(matrix, values):
    rows = [list(row) + [value] for row, value in zip(matrix, values, strict=True)]
    columns = len(matrix[0])
    for column in range(columns):
        candidates = range(column, len(rows))
        pivot = next(i for i in candidates if rows[i][column] != 0)
        rows[column], rows[pivot] = rows[pivot], rows[column]
        factor = rows[column][column]
        rows[column] = [value / factor for value in rows[column]]
        for i, row in enumerate(rows):
            if i != column:
                multiplier = row[column]
                rows[i] = [a - multiplier * b for a, b in zip(row, rows[column], strict=True)]
    assert all(not any(row) for row in rows[columns:])
    return tuple(rows[i][-1] for i in range(columns))


def quaternion_product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return (
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    )


def conjugate(quaternion):
    return (quaternion[0], *(-value for value in quaternion[1:]))


def endpoint_table(axis):
    origin = (1, 0, 0, 0)
    tangent = (0, *axis)
    literal_factors = tuple((1, *signs) for signs in product((-1, 1), repeat=3))
    images = Counter()
    for left, right in product(literal_factors, repeat=2):
        constant = quaternion_product(quaternion_product(left, origin), conjugate(right))
        linear = quaternion_product(quaternion_product(left, tangent), conjugate(right))
        images[constant, linear] += 1
    table = defaultdict(Counter)
    for (constant, linear), multiplicity in images.items():
        coefficients = (
            Fraction(dot(origin, constant), 4),
            Fraction(dot(origin, linear) + dot(tangent, constant), 4),
            Fraction(dot(tangent, linear), 4),
        )
        table[coefficients][multiplicity] += 1
    return dict(table)


def verify_nonfree_tables():
    h = Fraction(1, 2)
    coordinate = {
        (1, 0, 0): {2: 4}, (h, 1, h): {2: 4}, (h, 0, -h): {1: 8},
        (h, -1, h): {2: 4}, (0, 1, 0): {1: 8}, (0, 0, 1): {2: 4},
        (0, -1, 0): {1: 8}, (-h, 0, h): {1: 8},
    }
    diagonal = {
        (1, 0, 3): {2: 1}, (1, 0, -1): {2: 3}, (h, 2, -h): {1: 6},
        (h, 0, 3 * h): {1: 12}, (0, 2, 2): {2: 3}, (h, -2, -h): {1: 6},
        (0, 0, 0): {1: 12}, (0, -2, 2): {2: 3}, (-h, 0, 5 * h): {1: 6},
        (-h, 0, -3 * h): {1: 2},
    }
    assert endpoint_table((1, 0, 0)) == coordinate
    assert endpoint_table((1, 1, 1)) == diagonal
    print("Both nonfree endpoint-multiplicity tables verified.")


def sign(value):
    return (value > 0) - (value < 0)


def verify_registration_signs():
    seed = (8, 4, 2, 1)
    literals = tuple((1, *signs) for signs in product((-1, 1), repeat=3))
    observed_signs = set()
    observed_profiles = set()
    for outer, short, long in product((False, True), repeat=3):
        w, x, y, z = interchanged_seed(seed) if outer else seed
        if short:
            z = -z
        if long:
            x, y = y, x
        q = (w, x, y, z)
        denominator = 4 * dot(q, q)
        overlaps = []
        for a, b in product(literals, repeat=2):
            moved = quaternion_product(quaternion_product(a, q), conjugate(b))
            overlap = Fraction(dot(q, moved), denominator)
            if 0 < overlap < 1:
                overlaps.append(overlap)
        observed_profiles.add(tuple(sorted(overlaps)))
        _, first, _, last = invariants(q)
        short_product = prod(q) * prod(
            w + dot((x, y, z), signs) for signs in product((-1, 1), repeat=3)
        )
        long_product = prod(u * u - v * v for u, v in combinations(q, 2))
        observed_signs.add((sign(first if first else last),
                            sign(short_product), sign(long_product)))
    assert len(observed_profiles) == 1
    assert observed_signs == set(product((-1, 1), repeat=3))
    print("Eight distinct native signatures on one guarded overlap profile verified.")


def replay():
    determinant_at_sample = determinant(invariant_jacobian((8, 4, 2, 1)))
    assert determinant_at_sample == -3706409460289536000000
    important_terms = {
        4: ((0, 0, 1, 0), Fraction(2048, 5)),
        6: ((0, 2, 0, 0), Fraction(16384, 9)),
        10: ((1, 1, 0, 1), Fraction(-268435456, 81)),
        12: ((0, 0, 0, 2), Fraction(68719476736, 2025)),
    }
    for exponent, (selected_term, expected_coefficient) in important_terms.items():
        degree = 2 * exponent
        powers = tuple(
            candidate for candidate in product(*(range(degree // d + 1) for d in DEGREES))
            if dot(candidate, DEGREES) == degree and (candidate[1] + candidate[3]) % 2 == 0
        )
        design = [tuple(monomial(term, invariants(seed)) for term in powers) for seed in SAMPLES]
        targets = [Fraction(correlation_moment(seed, exponent)) for seed in SAMPLES]
        coefficients = dict(zip(powers, interpolate(design, targets), strict=True))
        assert coefficients[selected_term] == expected_coefficient
        print(f"S_{exponent}:", coefficients)
    print("Nonzero primitive determinant and triangular overlap-moment recovery verified.")
    verify_nonfree_tables()
    verify_registration_signs()


if __name__ == "__main__":
    replay()
