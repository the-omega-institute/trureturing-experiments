"""Integer replay for the Prym of t^3 = y - 1 + x/2 over y^2 = x^3 - x + 1."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt


def point_counts(p, degree):
    """Count E and the normalized cover over F_p or F_{p^2}."""
    nonsquare = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
    elements = list(product(range(p), range(p if degree == 2 else 1)))

    def multiply(left, right):
        a, b = left
        c, d = right
        return ((a * c + nonsquare * b * d) % p, (a * d + b * c) % p)

    square_roots = defaultdict(list)
    cube_counts = Counter()
    for value in elements:
        square = multiply(value, value)
        square_roots[square].append(value)
        cube_counts[multiply(square, value)] += 1

    inverse_two = pow(2, -1, p)
    branch_points = {
        ((0, 0), (1, 0)),
        ((pow(4, -1, p), 0), (7 * pow(8, -1, p) % p, 0)),
    }
    observed_branches = set()
    elliptic_count = 1
    # For u=-x/y at O, (ut)^3 has residue -1.
    infinity_count = cube_counts[(p - 1, 0)]
    cover_count = infinity_count
    for x in elements:
        x_cubed = multiply(multiply(x, x), x)
        rhs = ((x_cubed[0] - x[0] + 1) % p, (x_cubed[1] - x[1]) % p)
        for y in square_roots[rhs]:
            elliptic_count += 1
            f = ((y[0] - 1 + inverse_two * x[0]) % p, (y[1] + inverse_two * x[1]) % p)
            if f == (0, 0):
                observed_branches.add((x, y))
                cover_count += 1
            else:
                cover_count += cube_counts[f]
    assert observed_branches == branch_points
    assert infinity_count == (1 if degree == 1 else 3)
    return elliptic_count, cover_count


def frobenius(p, counts):
    (e1, sigma1), (e2, sigma2) = counts
    trace_e = p + 1 - e1
    assert p * p + 1 - e2 == trace_e**2 - 2 * p
    trace_prym = e1 - sigma1
    trace_prym_squared = e2 - sigma2
    middle, remainder = divmod(trace_prym**2 - trace_prym_squared, 2)
    assert remainder == 0
    return (1, -trace_e, p), (1, -trace_prym, middle, -p * trace_prym, p * p)


def opposite_trace_product(trace, p):
    """Product of the two elliptic-shaped quadratics with traces +/-trace."""
    return (1, 0, 2 * p - trace**2, 0, p * p)


def cartan_excess():
    def weights(color, weak):
        return (
            [a + b for a in color for b in weak],
            [-b for b in weak],
            [color[i] + color[j] for i in range(3) for j in range(i + 1, 3)],
            [-a for a in color],
            [sum(weak)],
        )

    def indices(color, weak):
        return tuple(
            3 * sum((1 + weight) ** 2 for weight in group)
            for group in weights(color, weak)
        )

    # Columns of the fifteen-row weight matrix, read on the five unit vectors.
    columns = []
    for i in range(5):
        color = [int(i == j) for j in range(3)]
        weak = [int(i == j) for j in range(3, 5)]
        columns.append([weight for group in weights(color, weak) for weight in group])
    assert [sum(column) for column in columns] == [3] * 5
    for i, left in enumerate(columns):
        for j, right in enumerate(columns):
            assert sum(a * b for a, b in zip(left, right)) == 1 + 4 * int(i == j)

    baseline = indices((0, 0, 0), (0, 0))
    witness = indices((1, -1, 0), (0, 0))
    excess = sum(witness) - sum(baseline)
    assert baseline == (18, 6, 9, 9, 3)
    assert witness == (30, 6, 15, 15, 3)
    assert excess == 12 * 2 == 24
    return baseline, witness, excess


def main():
    expected = {
        5: ((8, 8), (32, 44)),
        11: ((10, 10), (140, 152)),
        41: ((51, 51), (1683, 1847)),
    }
    polynomials = {}
    discriminant = -16 * (4 * (-1) ** 3 + 27)
    for p, expected_counts in expected.items():
        assert all(p % d for d in range(2, isqrt(p) + 1))
        assert p % 3 == 2 and discriminant % p != 0
        counts = tuple(point_counts(p, degree) for degree in (1, 2))
        assert counts == expected_counts
        elliptic, prym = frobenius(p, counts)
        assert elliptic[1] % p != 0
        polynomials[p] = elliptic, prym
        print(f"{p=} (E, Sigma) over F_p, F_p^2: {counts}; F_E={elliptic}; F_P={prym}")

    elliptic, prym = polynomials[5]
    assert abs(elliptic[1]) == 2 and prym == opposite_trace_product(2, 5)
    print("p=5: F_E divides F_P")

    elliptic, prym = polynomials[11]
    assert prym == opposite_trace_product(4, 11)
    assert elliptic[1] ** 2 - 4 * 11 == 4 * (-10)
    assert 4**2 - 4 * 11 == 4 * (-7)
    # The fields differ since 10/7 is not a rational square.
    assert isqrt(10 * 7) ** 2 != 10 * 7
    # The two E roots reduce to distinct residues, one zero and one nonzero.
    assert elliptic[2] == 11 and elliptic[1] % 11 != 0
    print("p=11: distinct quadratic fields and E slopes 0, 1 exclude all power overlaps")

    elliptic, prym = polynomials[41]
    assert prym == opposite_trace_product(0, 41)
    assert elliptic[2] == 41 and elliptic[1] % 41 != 0
    print("p=41: F_P=(T^2+41)^2; P slopes 1/2 and E slopes 0, 1")

    baseline, witness, excess = cartan_excess()
    print(f"Cartan {baseline=}; {witness=}; minimum positive {excess=}")


if __name__ == "__main__":
    main()
