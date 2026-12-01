#!/usr/bin/env python3
"""Replay affine isometries and three-generation targets for flat spatial quotients."""

from fractions import Fraction
from itertools import permutations, product
from math import isqrt, lcm, prod
from pathlib import Path
from runpy import run_path


WANG = run_path(str(Path(__file__).with_name("ch39-stationary-compactification-three-indices.py")))
fixed_rank = WANG["fixed_rank"]
check_form = WANG["check_form"]
invert = WANG["invert"]
TARGET = WANG["TARGET"]

I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ZERO = (0, 0, 0)
I2 = ((1, 0), (0, 1))
R2 = ((-1, 0), (0, -1))
R4 = ((0, -1), (1, 0))
R6 = ((0, -1), (1, 1))
SQUARE = I2
HEX = ((2, 1), (1, 2))
HALF = Fraction(1, 2)
QUARTER = Fraction(1, 4)
AXES = tuple(
    tuple(tuple((1 if i == axis else -1) * int(i == j) for j in range(3))
          for i in range(3))
    for axis in range(3)
)
SCREWS = ((HALF, HALF, 0), (0, HALF, HALF), (HALF, 0, HALF))
HW = dict(zip((I3, *AXES), (ZERO, *SCREWS), strict=True))
HW_GENERATORS = dict(zip(HW, ((0, 0), (1, 0), (0, 1), (-1, -1)), strict=True))


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def transpose(matrix):
    return tuple(zip(*matrix, strict=True))


def act(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def multiply(left, right):
    return tuple(act(transpose(right), row) for row in left)


def add(left, right, sign=1):
    return tuple(a + sign * b for a, b in zip(left, right, strict=True))


def determinant(matrix):
    if not matrix:
        return 1
    return sum((-1)**j * coefficient * determinant(
        tuple(row[:j] + row[j + 1:] for row in matrix[1:])
    ) for j, coefficient in enumerate(matrix[0]))


def power(matrix, exponent):
    value = I2 if len(matrix) == 2 else I3
    for _ in range(exponent):
        value = multiply(value, matrix)
    return value


def block(plane, axis):
    return plane[0] + (0,), plane[1] + (0,), (0, 0, axis)


def diagonal(*values):
    return tuple(tuple(value * int(i == j) for j in range(len(values)))
                 for i, value in enumerate(values))


def integer(vector):
    return all(value == int(value) for value in vector)


def linear_isometries(gram):
    """Enumerate all positive-determinant integer isometries of the sample Gram matrix."""
    dimension = len(gram)
    bounds = []
    volume_squared = determinant(gram)
    for i in range(dimension):
        minor = tuple(row[:i] + row[i + 1:] for j, row in enumerate(gram) if j != i)
        bounds.append(determinant(minor))
    columns = []
    for j in range(dimension):
        # Cauchy bounds each component by sqrt(G[j,j] * inverse(G)[i,i]).
        limits = [isqrt(gram[j][j] * cofactor // volume_squared) for cofactor in bounds]
        columns.append([
            v for v in product(*(range(-limit, limit + 1) for limit in limits))
            if dot(v, act(gram, v)) == gram[j][j]
        ])
    return {
        transpose(candidate) for candidate in product(*columns)
        if determinant(transpose(candidate)) == 1
        and all(dot(candidate[i], act(gram, candidate[j])) == gram[i][j]
                for i in range(dimension) for j in range(i))
    }


def defects(matrix, shift, holonomy):
    """Return the linear and lattice parts of conjugation on the listed lifts."""
    conjugates = {}
    for linear, offset in holonomy.items():
        target = next((other for other in holonomy
                       if multiply(matrix, linear) == multiply(other, matrix)), None)
        if target is None:
            return None
        vector = add(add(act(matrix, offset), shift), act(target, shift), -1)
        delta = add(vector, holonomy[target], -1)
        if not integer(delta):
            return None
        conjugates[linear] = target, tuple(map(int, delta))
    return conjugates


def check_group(holonomy):
    for (left, p), (right, q) in product(holonomy.items(), repeat=2):
        combined = multiply(left, right)
        assert integer(add(add(p, act(left, q)), holonomy[combined], -1))
    for linear, offset in holonomy.items():
        if linear != I3:
            fixed_axis = next(i for i in range(3) if linear[i] == I3[i])
            assert offset[fixed_axis] % 1 != 0


def common_rank(holonomy, matrix):
    # Kernel of the sum of squared constraints is the common fixed covector space.
    differences = [
        tuple(add(row, unit, -1) for row, unit in zip(transpose(item), I3, strict=True))
        for item in (*holonomy, matrix)
    ]
    columns = transpose(tuple(row for difference in differences for row in difference))
    action = tuple(tuple(dot(a, b) + int(i == j) for j, b in enumerate(columns))
                   for i, a in enumerate(columns))
    return fixed_rank(action)


def finite_quotient(moduli, relations):
    """Return order and exponent of the finite abelian quotient."""
    elements = set(product(*(range(n) for n in moduli)))
    subgroup = {tuple(0 for _ in moduli)}
    exponent_bound = lcm(*moduli)
    for relation in relations:
        subgroup = {
            tuple((a + multiple * b) % n
                  for a, b, n in zip(element, relation, moduli, strict=True))
            for element in subgroup for multiple in range(exponent_bound)
        }
    exponent = max(
        next(k for k in range(1, exponent_bound + 1)
             if tuple(k * a % n for a, n in zip(element, moduli, strict=True)) in subgroup)
        for element in elements
    )
    return len(elements) // len(subgroup), exponent


def cyclic_torsion(order, plane, shift_relation):
    moduli, residue = {
        2: ((2, 2), lambda v: (v[0] % 2, v[1] % 2)),
        3: ((3,), lambda v: ((v[0] - v[1]) % 3,)),
        4: ((2,), lambda v: ((v[0] + v[1]) % 2,)),
        6: ((), lambda _v: ()),
    }[order]
    relations = [residue(shift_relation)]
    relations += [residue(add(act(plane, unit), unit, -1)) for unit in I2]
    return finite_quotient(moduli, relations)


def check_tori():
    generic = ((10, 1, 2), (1, 15, 3), (2, 3, 21))
    groups = (linear_isometries(generic), linear_isometries(I3),
              linear_isometries(block(HEX, 7)))
    assert tuple(map(len, groups)) == (1, 24, 12)
    assert [{common_rank({I3: ZERO}, matrix) for matrix in group}
            for group in groups] == [{3}, {1, 3}, {1, 3}]
    assert {next(k for k in range(1, 7) if power(matrix, k) == I3)
            for group in groups for matrix in group} == {1, 2, 3, 4, 6}
    shear = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
    no_fixed = ((0, 0, 1), (1, 0, 1), (0, 1, 0))
    assert fixed_rank(shear) == 2 and fixed_rank(no_fixed) == 0
    assert all(matrix not in group for matrix in (shear, no_fixed) for group in groups)
    print("T^3 | point group sizes 1/24/12 | r=3 or 1 | orders 1,2,3,4,6")
    return {1, 3}


def check_cyclic():
    cases = (
        (2, R2, ((5, 1), (1, 7)), 2, (4, 2)),
        (2, R2, diagonal(1, 2), 4, (4, 2)),
        (2, R2, SQUARE, 8, (4, 2)),
        (2, R2, HEX, 12, (4, 2)),
        (3, power(R6, 2), HEX, 12, (3, 3)),
        (4, R4, SQUARE, 8, (2, 2)),
        (6, R6, HEX, 12, (1, 1)),
    )
    for order, rotation, gram, size, base_torsion in cases:
        screw = block(rotation, 1)
        holonomy = {power(screw, k): (0, 0, Fraction(k, order)) for k in range(order)}
        check_group(holonomy)
        point_group = linear_isometries(block(gram, 5))
        assert len(point_group) == size
        ranks = set()
        for matrix in point_group:
            conjugates = defects(matrix, ZERO, holonomy)
            assert conjugates is not None
            sign = matrix[2][2]
            assert conjugates[screw][0] == power(screw, sign % order)
            rank = common_rank(holonomy, matrix)
            assert rank == (1 + sign) // 2
            ranks.add(rank)
        assert ranks == ({1} if size == 2 else {0, 1})
        assert cyclic_torsion(order, I2, (0, 0)) == base_torsion
        print(f"C{order} | planar point group size {size} | r={sorted(ranks)} | "
              f"spatial torsion (order, exponent)={base_torsion}")

    one_third = Fraction(1, 3)
    for order, rotation, plane, shift, expected in (
        (2, R2, I2, (HALF, 0, 0), (2, 2)),
        (2, R2, R4, ZERO, (2, 2)),
        (2, R2, R6, ZERO, (1, 1)),
        (3, power(R6, 2), I2, (one_third, one_third, 0), (1, 1)),
        (3, power(R6, 2), R6, ZERO, (1, 1)),
        (4, R4, R4, ZERO, (2, 2)),
        (4, R4, I2, (HALF, HALF, 0), (1, 1)),
        (6, R6, R6, ZERO, (1, 1)),
    ):
        screw = block(rotation, 1)
        holonomy = {power(screw, k): (0, 0, Fraction(k, order)) for k in range(order)}
        matrix = block(plane, 1)
        conjugates = defects(matrix, shift, holonomy)
        assert conjugates is not None and common_rank(holonomy, matrix) == 1
        target, delta = conjugates[screw]
        assert target == screw
        assert cyclic_torsion(order, plane, delta[:2]) == expected
    print("Cyclic mapping tori | 8 axis-preserving torsion witnesses")
    return {0, 1}


def hw_abelian_class(linear, translation):
    image = HW_GENERATORS[linear]
    for coefficient, axis in zip(translation, AXES, strict=True):
        image = add(image, tuple(2 * coefficient * value for value in HW_GENERATORS[axis]))
    return tuple(int(value) % 4 for value in image)


def hw_torsion(conjugates):
    relations = []
    for axis in AXES:
        target, delta = conjugates[axis]
        relations.append(add(hw_abelian_class(target, delta), HW_GENERATORS[axis], -1))
    return finite_quotient((4, 4), relations)


def check_hw():
    check_group(HW)
    for (left, p), (right, q) in product(HW.items(), repeat=2):
        combined = multiply(left, right)
        translation = add(add(p, act(left, q)), HW[combined], -1)
        total = add(HW_GENERATORS[left], HW_GENERATORS[right])
        assert hw_abelian_class(combined, translation) == tuple(value % 4 for value in total)
    groups = [linear_isometries(diagonal(*values))
              for values in ((1, 2, 3), (1, 1, 3), (1, 1, 1))]
    assert tuple(map(len, groups)) == (4, 8, 24)
    cubic = groups[-1]
    quarter_grid = list(product((0, QUARTER, HALF, 3 * QUARTER), repeat=3))
    permutation_matrices = {}
    for order in permutations(range(3)):
        permutation = transpose(tuple(tuple(int(i == j) for i in range(3)) for j in order))
        sign = determinant(permutation)
        for signs in product((1, -1), repeat=3):
            matrix = multiply(permutation, diagonal(*signs))
            assert (matrix in cubic) == (prod(signs) == sign)
            if matrix not in cubic:
                continue
            residue = 0 if sign == 1 else QUARTER
            expected = {shift for shift in quarter_grid
                        if all(value % HALF == residue for value in shift)}
            assert expected == {shift for shift in quarter_grid
                                if defects(matrix, shift, HW) is not None}
            assert common_rank(HW, matrix) == 0
            if signs == (1, 1, sign):
                permutation_matrices[order] = matrix
    for order, shift, expected in (
        ((0, 1, 2), ZERO, (16, 4)),
        ((1, 0, 2), (QUARTER,) * 3, (2, 2)),
        ((1, 2, 0), ZERO, (1, 1)),
    ):
        normalizer = defects(permutation_matrices[order], shift, HW)
        assert normalizer is not None
        assert hw_torsion(normalizer) == expected
    assert defects(permutation_matrices[(1, 0, 2)], ZERO, HW) is None
    print("Hantzsche-Wendt | point group sizes 4/8/24 | 1536 affine tests | r=0")
    print("Hantzsche-Wendt mapping tori | torsion (Z/4)^2, Z/2, and trivial")
    return {0}


def main():
    ranks = check_tori() | check_cyclic() | check_hw()
    assert ranks == {0, 1, 3}
    target_parameters = invert(TARGET)
    assert target_parameters == (3, 0, 0, 0, 0)
    for rank in sorted(ranks):
        check_form((0,) * rank, target_parameters)
        print(f"r={rank} | independent determinant {rank > 0} | "
              f"non-torsion gauge c1 with independent determinant {rank >= 2} | "
              "original character determinant False")


if __name__ == "__main__":
    main()
