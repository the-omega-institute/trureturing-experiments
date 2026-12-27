"""Kernels modulo 3 and 9 of the rank-three affine-plane system (Appendix O.2.4).

Coordinates: the 72 three-element subsets of the nine points of AG(2,3) that are not lines.
Equations: one signed deletion row for each of the 36 pairs and one signed extension row
for each of the 126 four-element subsets. All arithmetic is exact.
"""

from itertools import combinations

POINTS = range(9)  # point (x, y) has the number 3x + y
LINES = {
    t for t in combinations(POINTS, 3)
    if sum(p // 3 for p in t) % 3 == 0 and sum(p % 3 for p in t) % 3 == 0
}
BASES = [t for t in combinations(POINTS, 3) if t not in LINES]
INDEX = {t: i for i, t in enumerate(BASES)}
checks = 0


def check(name, got, expected):
    global checks
    if got != expected:
        raise SystemExit(f"FAIL {name}: got {got}, expected {expected}")
    checks += 1
    print(f"ok   {name}: {got}")


def deletion_row(pair):
    row = [0] * len(BASES)
    for i in POINTS:
        if i not in pair:
            t = tuple(sorted(pair + (i,)))
            if t in INDEX:
                row[INDEX[t]] = (-1) ** sum(j < i for j in pair)
    return row


def extension_row(four):
    row = [0] * len(BASES)
    for position, i in enumerate(four):
        t = tuple(j for j in four if j != i)
        if t in INDEX:
            row[INDEX[t]] = (-1) ** position
    return row


def smith_mod_9(matrix):
    """Numbers of diagonal entries that are units, 3 times a unit, and 0 modulo 9."""
    rows = [[a % 9 for a in row] for row in matrix]
    columns = len(rows[0])
    done_rows, done_columns, counts = set(), set(), []
    for level in (1, 3):
        count = 0
        while True:
            pivot = next(
                ((r, c) for r in range(len(rows)) if r not in done_rows
                 for c in range(columns) if c not in done_columns
                 and rows[r][c] and (rows[r][c] % 3 or level == 3)), None)
            if pivot is None:
                break
            r, c = pivot
            unit = rows[r][c] // level
            inverse = next(u for u in range(1, 9) if u * unit % 9 == 1)
            for s in range(len(rows)):
                if s != r and s not in done_rows and rows[s][c]:
                    factor = rows[s][c] // level * inverse % 9
                    rows[s] = [(a - factor * b) % 9 for a, b in zip(rows[s], rows[r])]
            # Every entry left in row r is a multiple of the pivot, so column
            # operations clear the row without touching the other open rows.
            done_rows.add(r)
            done_columns.add(c)
            count += 1
        counts.append(count)
    return counts[0], counts[1], columns - sum(counts)


def echelon_mod_3(matrix):
    rows = [[a % 3 for a in row] for row in matrix]
    pivots, r = [], 0
    for c in range(len(rows[0])):
        p = next((s for s in range(r, len(rows)) if rows[s][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        if rows[r][c] == 2:
            rows[r] = [2 * a % 3 for a in rows[r]]
        for s in range(len(rows)):
            if s != r and rows[s][c]:
                f = rows[s][c]
                rows[s] = [(a - f * b) % 3 for a, b in zip(rows[s], rows[r])]
        pivots.append(c)
        r += 1
    return rows[:r], pivots


def kernel_mod_3(matrix):
    rows, pivots = echelon_mod_3(matrix)
    basis = []
    for free in range(len(matrix[0])):
        if free not in pivots:
            v = [0] * len(matrix[0])
            v[free] = 1
            for row, p in zip(rows, pivots):
                v[p] = -row[free] % 3
            basis.append(v)
    return basis


def rank_mod_3(matrix):
    return len(echelon_mod_3(matrix)[1])


def main():
    pairs = list(combinations(POINTS, 2))
    fours = list(combinations(POINTS, 4))
    matrix = [deletion_row(p) for p in pairs] + [extension_row(f) for f in fours]
    check("omitted lines", len(LINES), 12)
    check("largest intersection of two lines",
          max(len(set(a) & set(b)) for a, b in combinations(LINES, 2)), 1)
    check("points common to all lines", len(set.intersection(*map(set, LINES))), 0)
    check("basis coordinates", len(BASES), 72)
    check("deletion equations", len(pairs), 36)
    check("extension equations", len(fours), 126)

    kernel = kernel_mod_3(matrix)
    check("rank modulo 3", len(BASES) - len(kernel), 61)
    check("dimension of the kernel modulo 3", len(kernel), 11)

    # First method: diagonal form over Z/9. The kernel is a sum of one cyclic factor of
    # order 9 for each zero and one of order 3 for each entry 3.
    check("units, threes and zeros in the diagonal form modulo 9", smith_mod_9(matrix), (61, 2, 9))

    # Second method: v in the kernel modulo 3 lifts to v + 3w modulo 9 exactly when
    # (M v)/3 lies in the column space of M modulo 3.
    defects = []
    for v in kernel:
        image = [sum(a * b for a, b in zip(row, v)) for row in matrix]
        assert all(a % 3 == 0 for a in image)
        defects.append([a // 3 % 3 for a in image])
    columns = [list(c) for c in zip(*matrix)]
    obstruction = rank_mod_3(columns + defects) - rank_mod_3(columns)
    check("dimension of the subspace that lifts modulo 9", len(kernel) - obstruction, 9)
    print(f"PASS {checks} checks")


if __name__ == "__main__":
    main()
