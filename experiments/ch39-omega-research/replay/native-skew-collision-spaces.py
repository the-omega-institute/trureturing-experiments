"""Compute exactly which signed skew coordinates survive native trace collisions."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product

NATIVE = (
    tuple(tuple(int(axis == coordinate) for coordinate in range(4)) for axis in range(4))
    + tuple((1, *signs) for signs in product((-1, 1), repeat=3))
)


def reduce_rows(vectors, width):
    rows = [[Fraction(value) for value in vector] for vector in vectors]
    pivots = []
    for column in range(width):
        destination = len(pivots)
        pivot = next((index for index in range(destination, len(rows)) if rows[index][column]), None)
        if pivot is None:
            continue
        rows[destination], rows[pivot] = rows[pivot], rows[destination]
        scalar = rows[destination][column]
        rows[destination] = [entry / scalar for entry in rows[destination]]
        for index, row in enumerate(rows):
            if index == destination or not row[column]:
                continue
            factor = row[column]
            rows[index] = [
                entry - factor * base for entry, base in zip(row, rows[destination], strict=True)
            ]
        pivots.append(column)
    return rows[:len(pivots)], pivots


def kernel_basis(vectors, width):
    reduced, pivots = reduce_rows(vectors, width)
    basis = []
    for column in range(width):
        if column in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[column] = Fraction(1)
        for pivot, row in zip(pivots, reduced, strict=True):
            vector[pivot] = -row[column]
        basis.append(tuple(vector))
    return tuple(basis)


@lru_cache(None)
def nullspace(mask):
    vectors = [reference for i, reference in enumerate(NATIVE) if mask & (1 << i)]
    return kernel_basis(vectors, 4)


def pairing(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def skew_difference(left, right):
    return tuple(left[0] * right[i] + right[0] * left[i] for i in range(1, 4))


def projection_rows(left, right):
    tensors = [(pairing(u, v), skew_difference(u, v)) for u, v in product(left, right)]
    pivot = next(((weight, row) for weight, row in tensors if weight), None)
    for weight, row in tensors:
        if pivot is None:
            yield row
        else:
            first_weight, first_row = pivot
            yield tuple(first_weight * a - weight * b for a, b in zip(row, first_row, strict=True))


def add_to_row_space(rows, candidate):
    row = list(candidate)
    for leading, existing in rows:
        scalar = row[leading]
        if scalar:
            row = [a - scalar * b for a, b in zip(row, existing, strict=True)]
    for leading, value in enumerate(row):
        if value:
            scaled = tuple(Fraction(entry) / Fraction(value) for entry in row)
            rows.append((leading, scaled))
            rows.sort()
            return


def collision_space(selected):
    rows = []
    first, *rest = selected
    full_mask = sum(1 << i for i in selected)
    for choices in product((False, True), repeat=len(rest)):
        mask = (1 << first) + sum(1 << i for i, taken in zip(rest, choices, strict=True) if taken)
        for row in projection_rows(nullspace(mask), nullspace(full_mask ^ mask)):
            add_to_row_space(rows, row)
            if len(rows) == 3:
                return 3, ()
    if not rows:
        return 0, ()
    canonical, _ = reduce_rows([row for _, row in rows], 3)
    return len(rows), tuple(tuple(row) for row in canonical)


def main():
    expected = (
        {3: 12},
        {2: 4, 3: 62},
        {2: 40, 3: 180},
        {1: 6, 2: 182, 3: 307},
        {1: 72, 2: 416, 3: 304},
        {0: 16, 1: 240, 2: 504, 3: 164},
    )
    equality_plane_normals = {
        (0, 1, -1), (0, 1, 1), (1, -1, 0),
        (1, 0, -1), (1, 0, 1), (1, 1, 0),
    }
    diagonals = {(1, y, z) for y, z in product((-1, 1), repeat=2)}
    coordinate_rays = {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
    for count in range(1, 7):
        ranks = Counter()
        recoverable_rays = set()
        recoverable_plane_normals = set()
        for selected in combinations(range(len(NATIVE)), count):
            rank, canonical = collision_space(selected)
            ranks[rank] += 1
            if rank == 0:
                assert count == 6
                assert all(index >= 4 for index in selected)
                parities = [NATIVE[index][1] * NATIVE[index][2] * NATIVE[index][3] for index in selected]
                assert parities.count(1) == parities.count(-1) == 3
            if rank == 1:
                recoverable_plane_normals.add(canonical[0])
            if rank == 2:
                direction, = kernel_basis(canonical, 3)
                first = next(value for value in direction if value)
                recoverable_rays.add(tuple(value / first for value in direction))
        assert ranks == expected[count - 1]
        assert recoverable_plane_normals == (equality_plane_normals if count >= 4 else set())
        assert recoverable_rays == (
            diagonals | coordinate_rays if count >= 4 else diagonals if count >= 2 else set()
        )
        print(count, "reports. Collision ranks", sorted(ranks.items()), flush=True)


if __name__ == "__main__":
    main()
