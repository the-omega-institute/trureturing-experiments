"""Exact exterior algebra for homogeneous SU(3) flux on flat four-tori."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt, prod


PAIRS = tuple(combinations(range(4), 2))
IDENTITY = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
COLOR = ((2, 1), (1, 2))


def parity(order):
    return (-1) ** sum(a > b for a, b in combinations(order, 2))


def determinant(matrix):
    return sum(
        parity(order) * prod(matrix[i][j] for i, j in enumerate(order))
        for order in permutations(range(len(matrix)))
    )


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in transpose(right))
        for row in left
    )


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def inverse(matrix):
    det = determinant(matrix)
    size = len(matrix)
    return tuple(
        tuple(
            Fraction((-1) ** (i + j) * determinant(tuple(
                tuple(row[k] for k in range(size) if k != i)
                for l, row in enumerate(matrix) if l != j
            )), det)
            for j in range(size)
        )
        for i in range(size)
    )


def exterior_square(matrix):
    return tuple(
        tuple(matrix[i][k] * matrix[j][l] - matrix[i][l] * matrix[j][k]
              for k, l in PAIRS)
        for i, j in PAIRS
    )


WEDGE = tuple(
    tuple(parity(left + right) if not set(left) & set(right) else 0 for right in PAIRS)
    for left in PAIRS
)


def skew(form):
    result = [[0] * 4 for _ in range(4)]
    for (i, j), value in zip(PAIRS, form):
        result[i][j], result[j][i] = value, -value
    return tuple(map(tuple, result))


def stress(metric, inverse_metric, form):
    matrix = skew(form)
    square = multiply(multiply(matrix, inverse_metric), transpose(matrix))
    mixed = multiply(inverse_metric, square)
    trace = sum(mixed[i][i] for i in range(4))
    return tuple(
        tuple(square[i][j] - trace * Fraction(metric[i][j], 4) for j in range(4))
        for i in range(4)
    )


def flux_gram(columns):
    return multiply(multiply(transpose(columns), WEDGE), columns)


def rational_star(metric):
    return multiply(WEDGE, exterior_square(inverse(metric)))


def index(form):
    return Fraction(sum(a * b for a, b in zip(form, apply(WEDGE, form))), 2)


def partition_data(indices):
    first, second, third = indices
    mixed = third - first - second
    wedge = ((2 * first, mixed), (mixed, 2 * second))
    color_wedge = multiply(COLOR, wedge)
    trace = sum(color_wedge[i][i] for i in range(2))
    det = determinant(color_wedge)
    discriminant = trace * trace - 4 * det
    return wedge, color_wedge, trace, det, discriminant


def is_rational_square(value):
    value = Fraction(value)
    return (value >= 0 and isqrt(value.numerator) ** 2 == value.numerator
            and isqrt(value.denominator) ** 2 == value.denominator)


def check_partition(indices, metric, first, second, square_class):
    wedge, color_wedge, trace, det, discriminant = partition_data(indices)
    columns = transpose((first, second))
    third = tuple(-a - b for a, b in zip(first, second))
    assert flux_gram(columns) == wedge
    assert tuple(map(index, (first, second, third))) == indices
    inverse_metric = inverse(metric)
    stresses = [stress(metric, inverse_metric, f) for f in (first, second, third)]
    assert all(sum(values) == 0 for values in zip(*(sum(t, ()) for t in stresses)))

    det_metric = determinant(metric)
    assert is_rational_square(det_metric / Fraction(square_class))
    star = rational_star(metric)
    assert multiply(star, star) == tuple(
        tuple(Fraction(int(i == j), det_metric) for j in range(6)) for i in range(6)
    )
    image = multiply(star, columns)
    if det > 0:
        assert is_rational_square(det_metric)
        volume = Fraction(isqrt(det_metric.numerator), isqrt(det_metric.denominator))
        assert tuple(tuple(volume * x for x in row) for row in image) == columns
    else:
        # On the indefinite plane, sqrt(Delta) *sign(MQ) = 2MQ - trace(MQ) I.
        # This checks the identity with the rational factor of the Hodge star.
        factor_squared = Fraction(discriminant) * det_metric
        assert is_rational_square(factor_squared)
        factor = Fraction(isqrt(factor_squared.numerator), isqrt(factor_squared.denominator))
        centered = tuple(tuple(2 * color_wedge[i][j] - trace * int(i == j)
                               for j in range(2)) for i in range(2))
        assert tuple(tuple(factor * x for x in row) for row in image) == multiply(
            columns, centered
        )
    print(f"indices={indices} Q={wedge} MQ={color_wedge} "
          f"det_MQ={det} Delta={discriminant} field_square_class={square_class} "
          f"witness_det_g={det_metric} integral_c2={-sum(indices)}")


def check_stress_cross_basis():
    positive = ((1, 0, 0, 0, 0, 1), (0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 0, 0))
    negative = ((1, 0, 0, 0, 0, -1), (0, 1, 0, 0, 1, 0), (0, 0, 1, -1, 0, 0))
    for sign, basis in ((1, positive), (-1, negative)):
        for form in basis:
            assert apply(WEDGE, form) == tuple(sign * x for x in form)
            assert not any(sum(stress(IDENTITY, IDENTITY, form), ()))
    mixed = tuple(
        sum(stress(IDENTITY, IDENTITY, tuple(a + b for a, b in zip(plus, minus))), ())
        for plus, minus in product(positive, negative)
    )
    gram = multiply(mixed, transpose(mixed))
    assert gram == tuple(tuple(16 * int(i == j) for j in range(9)) for i in range(9))
    print("mixed_stress_basis_rank=9 frobenius_gram=16I")


def null_cycle_phase(form, phase, direction):
    assert apply(skew(form), direction) == (0,) * 4
    bare = sum(Fraction(z * direction[i] * direction[j], 2)
               for (i, j), z in zip(PAIRS, form))
    holonomy = (bare + sum(a * b for a, b in zip(phase, direction))) % 1
    spin_distances = []
    for spin in product((0, Fraction(1, 2)), repeat=4):
        residue = (holonomy + sum(a * b for a, b in zip(spin, direction))) % 1
        spin_distances.append(min(residue, 1 - residue))
    return bare, holonomy, min(spin_distances)


def check_cube(first, second):
    # An integral cube self-dual form of index one is a signed basis element.
    unit_forms = tuple(
        (a, b, c, c, -b, a)
        for a, b, c in product((-1, 0, 1), repeat=3)
        if a * a + b * b + c * c == 1
    )
    assert len(unit_forms) == 6 and all(index(form) == 1 for form in unit_forms)
    assert {flux_gram(transpose(pair))[0][1]
            for pair in product(unit_forms, repeat=2)} == {-2, 0, 2}
    print("unit_cube_only_partition=003 index_one_selfdual_pairings=-2,0,2")

    assert second == apply(WEDGE, first)
    third = tuple(-a - b for a, b in zip(first, second))
    assert apply(WEDGE, third) == third and sum(x * x for x in third) == 6
    assert tuple(a + b for a, b in zip(
        sum(stress(IDENTITY, IDENTITY, first), ()),
        sum(stress(IDENTITY, IDENTITY, second), ()),
    )) == (0,) * 16

    phase = (Fraction(1, 4), Fraction(1, 4), 0, 0)
    phases = (phase, phase, tuple(-2 * x for x in phase))
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    for line, (form, direction) in enumerate(((first, (0, 1, -1, 0)),
                                               (second, (1, 0, 0, 0)))):
        bare, holonomy, distance = null_cycle_phase(form, phases[line], direction)
        assert (bare, holonomy, distance) == (0, Fraction(1, 4), Fraction(1, 4))
        lower = 4 * distance ** 2 / sum(x * x for x in direction)
        print(f"cube_line={line + 1} null_cycle={direction} bare_phase={bare} "
              f"holonomy_phase={holonomy} min_distance_all_spins=1/4 "
              f"dirac_squared_lower_over_pi_squared={lower}")
    print("cube_full_rank_line_skew_magnitude_over_2pi=sqrt(3) total_kernel=(3, 0)")


def check_general_discriminant():
    # The two homogeneous quadratics are fixed by the diagonal and mixed terms.
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    pair_sums = tuple(tuple(x + y for x, y in zip(a, b)) for a, b in combinations(basis, 2))
    for indices in basis + pair_sums:
        x, y, z = indices
        a, b = x - y, y - z
        assert partition_data(indices)[-1] == 16 * (a * a + a * b + b * b)
    assert {(a, b) for a, b in product(range(5), repeat=2)
            if (a * a + a * b + b * b) % 5 == 0} == {(0, 0)}
    print("general_Delta=16*(a^2+a*b+b^2) nonzero_Delta_v5_even")


def check_five_links():
    steps = IDENTITY + ((-1, -1, -1, -1),)
    contravariant = multiply(transpose(steps), steps)
    kinetic = inverse(contravariant)
    link_gram = multiply(multiply(steps, kinetic), transpose(steps))
    assert link_gram == tuple(tuple(int(i == j) - Fraction(1, 5) for j in range(5))
                              for i in range(5))
    primal = tuple(tuple(Fraction(value, 2) for value in row) for row in contravariant)
    for label, gram, expected in (
        ("kinetic_contravariant", contravariant, 5),
        ("kinetic_covariant", kinetic, Fraction(1, 5)),
        ("unit_primal_edges", primal, Fraction(5, 16)),
        ("unit_primal_reciprocal", inverse(primal), 16 * Fraction(1, 5)),
    ):
        det = determinant(gram)
        assert det == expected
        assert is_rational_square(det / Fraction(5))
        assert all(not is_rational_square(det / Fraction(kind)) for kind in (1, 3))
        print(f"{label}: det={det} square_class=5 excludes=111,012,003")


def main():
    assert {tuple(sorted(ns)) for ns in product(range(4), repeat=3) if sum(ns) == 3} == {
        (1, 1, 1), (0, 1, 2), (0, 0, 3)
    }
    check_stress_cross_basis()

    # Pull back two cube self-dual forms along a determinant-two integer map.
    # Divide both pullbacks by two after checking their component parity.
    lattice = ((1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 2))
    assert determinant(lattice) == 2
    pullback = exterior_square(transpose(lattice))
    even_forms = (apply(pullback, (1, 1, 0, 0, -1, 1)),
                  apply(pullback, (0, -1, 1, 1, 1, 0)))
    assert all(value % 2 == 0 for form in even_forms for value in form)
    first, second = (tuple(value // 2 for value in form) for form in even_forms)
    check_partition((1, 1, 1), multiply(transpose(lattice), lattice), first, second, 1)

    metric = ((3, 0, 0, 0), *IDENTITY[1:])
    first, second = (1, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 1)
    check_partition((0, 1, 2), metric, first, second, 3)
    phase = (0, 0, Fraction(1, 4), 0)
    phases = (phase, (0,) * 4, tuple(-x for x in phase))
    assert tuple(map(sum, zip(*phases))) == (0,) * 4
    assert null_cycle_phase(first, phase, (0, 0, 1, 0)) == (
        0, Fraction(1, 4), Fraction(1, 4)
    )
    print("012_witness_null_cycle=(0, 0, 1, 0) min_distance_all_spins=1/4")

    cube_first = (1, 1, 1, 0, 0, 0)
    cube_second = apply(WEDGE, cube_first)
    check_partition((0, 0, 3), IDENTITY, cube_first, cube_second, 1)
    check_cube(cube_first, cube_second)
    check_general_discriminant()
    check_five_links()


if __name__ == "__main__":
    main()
