"""Verify Ricci reconstruction from seventeen strictly timelike probes."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parent.parent
full_fan = run_path(str(LAB / "timelike-riemann-fan" / "ch39-timelike-riemann-fan.py"))
dot = full_fan["dot"]
invert = full_fan["invert"]
minkowski = full_fan["minkowski"]
norm_infinity = full_fan["norm_infinity"]

AXES = tuple(tuple(int(i == j) for j in range(3)) for i in range(3))
MIXED = tuple(combinations(range(3), 2))
SYMMETRIC = tuple(combinations_with_replacement(range(3), 2))
RICCI = tuple(combinations_with_replacement(range(4), 2))
BIVECTORS = ((0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2))


def cross(left, right):
    return (
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    )


def design():
    for i, j in SYMMETRIC:
        x = AXES[i] if i == j else tuple(a + b for a, b in zip(AXES[i], AXES[j]))
        yield x, (0, 0, 0)

    for i, j in MIXED:
        for orientation in (1, -1):
            x = tuple(2 * (a + orientation * b) for a, b in zip(AXES[i], AXES[j]))
            y = tuple(a - orientation * b for a, b in zip(AXES[i], AXES[j]))
            yield x, y
            if (i, j, orientation) != (1, 2, -1):
                yield x, tuple(-c for c in y)


def endpoints(x, y):
    assert dot(x, y) == 0 and dot(x, x) > dot(y, y)
    u = tuple(Fraction(c, dot(x, x)) for c in cross(x, y))
    v = (1, *u)
    d = (4, *(4*a + b for a, b in zip(u, x)))
    w = tuple(a + b for a, b in zip(v, d))
    assert all(a[0] > 0 and minkowski(a, a) < 0 for a in (v, w, d))
    assert tuple(v[i] * w[j] - v[j] * w[i] for i, j in BIVECTORS) == x + y
    return v, w


def row(x, y):
    diagonal_blocks = tuple(
        (1 if i == j else 2) * z[i] * z[j]
        for z in (x, y) for i, j in SYMMETRIC
    )
    mixed_diagonal = tuple(2 * (x[i] * y[i] - x[2] * y[2]) for i in range(2))
    mixed_skew = tuple(x[i] * y[j] - x[j] * y[i] for i, j in MIXED)
    return diagonal_blocks + mixed_diagonal + mixed_skew


def blocks(entries):
    ur, vr = dict(zip(SYMMETRIC, entries[:6])), dict(zip(SYMMETRIC, entries[6:12]))
    u, v = (tuple(tuple(r[tuple(sorted((i, j)))] for j in range(3)) for i in range(3))
            for r in (ur, vr))
    first, second = entries[12:14]
    b = [[first, 0, 0], [0, second, 0], [0, 0, -first - second]]
    for (i, j), difference in zip(MIXED, entries[14:]):
        b[i][j] = Fraction(difference, 2)
        b[j][i] = -b[i][j]
    return u, v, b


def ricci(entries):
    u, v, b = blocks(entries)
    trace_u = sum(u[i][i] for i in range(3))
    trace_v = sum(v[i][i] for i in range(3))
    time_space = tuple(b[i][j] - b[j][i] for i, j in ((1, 2), (2, 0), (0, 1)))
    spatial = tuple(-u[i][j] - v[i][j] + (trace_v if i == j else 0)
                    for i, j in SYMMETRIC)
    return (trace_u, *time_space, *spatial)


def tensor(entries, hidden):
    u, v, b = blocks(entries)
    invisible = dict(zip(MIXED, hidden))
    mixed = tuple(tuple(b[i][j] + (0 if i == j else invisible[tuple(sorted((i, j)))])
                        for j in range(3)) for i in range(3))
    matrix = tuple(u[i] + mixed[i] for i in range(3)) + tuple(
        tuple(mixed[j][i] for j in range(3)) + v[i] for i in range(3)
    )
    slots = {pair: (i, 1) for i, pair in enumerate(BIVECTORS)}
    slots.update({(j, i): (index, -1) for index, (i, j) in enumerate(BIVECTORS)})

    def curvature(i, j, k, l):
        if i == j or k == l:
            return 0
        a, sa = slots[i, j]
        b, sb = slots[k, l]
        return sa * sb * matrix[a][b]

    return curvature


def main():
    probes = tuple(design())
    measurement = tuple(row(x, y) for x, y in probes)
    determinant, inverse = invert(measurement)
    assert len(probes) == len(set(probes)) == 17
    assert determinant == -3 * 2**27
    assert norm_infinity(measurement) == 36
    assert norm_infinity(inverse) == Fraction(15, 2)
    assert all(dot(row, column) == (i == j)
               for i, row in enumerate(measurement) for j, column in enumerate(zip(*inverse)))

    recover_ricci = tuple(zip(*(ricci(column) for column in zip(*inverse))))
    assert norm_infinity(recover_ricci) == 12
    entries = tuple(Fraction((-1)**i * (i + 2), i + 1) for i in range(17))
    expected = ricci(entries)
    readings = tuple(dot(coefficients, entries) for coefficients in measurement)
    assert tuple(dot(weights, readings) for weights in recover_ricci) == expected

    signed_metric = (-1, 1, 1, 1)
    slots = tuple(product(range(4), repeat=4))
    for hidden in ((0, 0, 0), (Fraction(2, 3), Fraction(-1, 5), Fraction(5, 7))):
        curvature = tensor(entries, hidden)
        assert all(curvature(i, j, k, l) + curvature(i, k, l, j) + curvature(i, l, j, k) == 0
                   for i, j, k, l in slots)
        direct_ricci = tuple(sum(signed_metric[a] * curvature(a, i, a, j) for a in range(4))
                             for i, j in RICCI)
        assert direct_ricci == expected
        for (x, y), observed in zip(probes, readings):
            v, w = endpoints(x, y)
            assert sum(curvature(i, j, k, l) * v[i] * w[j] * v[k] * w[l]
                       for i, j, k, l in slots) == observed

    print(f"17 timelike probes, quotient determinant {determinant}")
    print(f"Ricci reconstruction infinity norm {norm_infinity(recover_ricci)}")
    print(f"Quotient design infinity norm {norm_infinity(measurement)}, "
          f"inverse norm {norm_infinity(inverse)}")
    print("All ten Ricci components agree with direct contraction with both Weyl fixtures.")


if __name__ == "__main__":
    main()
