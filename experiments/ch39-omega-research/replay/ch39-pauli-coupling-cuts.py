"""Exact feasibility comparison for the fixed-marginal Pauli coupling cuts."""

from fractions import Fraction
from itertools import combinations


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


# Four row budgets, then the upper and lower limits on the three splits.
NORMALS = (
    (1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1),
    (1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1),
)


def active_bases():
    """Precompute Cramer's rule for every independent triple of active constraints."""
    for i, j, k in combinations(range(len(NORMALS)), 3):
        a, b, c = NORMALS[i], NORMALS[j], NORMALS[k]
        cofactors = (cross(b, c), cross(c, a), cross(a, b))
        determinant = dot(a, cofactors[0])
        if determinant:
            sign = 1 if determinant > 0 else -1
            numerators = tuple(tuple(sign * dot(row, col) for col in cofactors)
                               for row in NORMALS)
            yield (i, j, k), abs(determinant), numerators


def primal_feasible(p, q, bases):
    """Search vertices of the bounded three-variable coupling polytope.

    p and q are integer counts for the same denominator. The three variables
    are twice the off-diagonal I-X, I-Y, I-Z weights on that count scale.
    """
    _, x, y, z = q
    bounds = (2*p[0], 2*p[1]-y-z, 2*p[2]-x-z, 2*p[3]-x-y, x, y, z, 0, 0, 0)
    for (i, j, k), determinant, numerators in bases:
        b0, b1, b2 = bounds[i], bounds[j], bounds[k]
        if all(c0*b0 + c1*b1 + c2*b2 <= determinant * bound
               for (c0, c1, c2), bound in zip(numerators, bounds)):
            return True
    return False


def cut_feasible(p, q, total):
    return all(total-q[0]-q[k] <= 2*min(p[0]+p[k], total-p[0]-p[k])
               for k in (1, 2, 3))


def probability_counts(total):
    for a in range(total + 1):
        for b in range(total - a + 1):
            for c in range(total - a - b + 1):
                yield a, b, c, total - a - b - c


def certify_cut_predicate(bases):
    checked = feasible = 0
    for total in range(1, 10):
        counts = tuple(probability_counts(total))
        for p in counts:
            grid_minimum = total
            for q in counts:
                primal = primal_feasible(p, q, bases)
                assert primal == cut_feasible(p, q, total), (total, p, q)
                checked += 1
                feasible += primal
                if primal and total % 4 == 0:
                    grid_minimum = min(grid_minimum, max(0, max(q) - total // 2))
            if total % 4 == 0:
                # These grids can realize the optimal star with integer edge weights.
                assert grid_minimum == max(0, 2*max(p) - 3*total // 2), (total, p)
    assert (checked, feasible) == (101958, 24860)
    print(f"Pauli cuts: {checked} grid pairs, {feasible} feasible, denominator 1 through 9")


def certify_separable_control(bases):
    c, d, skew = Fraction(3, 5), Fraction(17, 25), Fraction(8, 25)
    assert c*c + skew*skew == d*d and 2*d <= 1+c
    weights = ((1+c+2*d)/4, (1-c)/4, (1-c)/4, (1+c-2*d)/4)
    p = (37, 5, 5, 3)
    table = ((24, 5, 5, 3), (5, 0, 0, 0), (5, 0, 0, 0), (3, 0, 0, 0))
    assert tuple(Fraction(value, 50) for value in p) == weights
    assert tuple(map(sum, table)) == tuple(map(sum, zip(*table))) == p
    q = tuple(sum(table[i][i ^ k] for i in range(4)) for k in range(4))
    assert q == (24, 10, 10, 6)
    assert primal_feasible(p, q, bases) and cut_feasible(p, q, 50)
    correlations = tuple(Fraction(q[0]+q[k], 25)-1 for k in (1, 2, 3))
    assert correlations == (Fraction(9, 25), Fraction(9, 25), Fraction(1, 5))
    # Mix one separable two-eigenstate ensemble per axis, with white noise for the remainder.
    residual = 1 - sum(map(abs, correlations))
    assert residual == Fraction(2, 25)
    min_werner = max(Fraction(-1, 3), 2*d-1)
    assert min_werner == Fraction(9, 25) > Fraction(1, 3)
    print("separable Bell-diagonal correlation magnitudes:", ", ".join(map(str, correlations)),
          f"white noise = {residual}; minimum Werner parameter = {min_werner}")


def certify_minimum_negativity(bases):
    checked = separable = 0
    for counts in probability_counts(24):
        p = tuple(Fraction(value, 24) for value in counts)
        center = max(range(4), key=p.__getitem__)
        largest = p[center]
        off_diagonal_mass = min(Fraction(1, 4), 1 - largest)
        table = [[Fraction(0) for _ in p] for _ in p]
        if largest < 1:
            for label in range(4):
                if label != center:
                    edge = off_diagonal_mass * p[label] / (1 - largest)
                    table[center][label] = table[label][center] = edge
        for label in range(4):
            table[label][label] = p[label] - sum(table[label])
        assert all(entry >= 0 for row in table for entry in row)
        assert tuple(map(sum, table)) == tuple(map(sum, zip(*table))) == p
        q = tuple(sum(table[i][i ^ k] for i in range(4)) for k in range(4))
        assert primal_feasible(p, q, bases) and sum(q) == 1
        # For the singlet-labelled order, the two partial-transpose blocks
        # have diagonal (q_X+q_Y)/2 or (q_I+q_Z)/2 and the opposite difference.
        block_xy = (q[1] + q[2]) / 2
        block_iz = (q[0] + q[3]) / 2
        split_iz = (q[3] - q[0]) / 2
        split_xy = (q[2] - q[1]) / 2
        spectrum = (block_xy + split_iz, block_xy - split_iz,
                    block_iz + split_xy, block_iz - split_xy)
        assert sorted(spectrum) == sorted(Fraction(1, 2) - weight for weight in q)
        negativity = sum(-value for value in spectrum if value < 0)
        assert negativity == max(0, 2*largest - Fraction(3, 2)), p
        checked += 1
        separable += negativity == 0
    assert (checked, separable) == (2925, 2701)
    print(f"minimum Bell negativity: {checked} exact marginals, {separable} reach zero")


def joint_counts(total, cells):
    """Enumerate exact nonnegative count tables before testing their marginals."""
    if cells == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in joint_counts(total - first, cells - 1):
            yield (first, *tail)


def certify_unequal_marginals():
    table_count = margin_count = 0
    for total in (2, 4, 6, 8):
        enumerated = {}
        for table in joint_counts(total, 16):
            left = tuple(sum(table[4*i:4*i+4]) for i in range(4))
            right = tuple(sum(table[j::4]) for j in range(4))
            q = tuple(sum(table[4*i+(i ^ k)] for i in range(4)) for k in range(4))
            initial, witnesses = enumerated.setdefault((left, right), (q, [q] * 4))
            for k, witness in enumerate(witnesses):
                if q[k] < witness[k]:
                    witnesses[k] = q
            table_count += 1

        half = Fraction(total, 2)
        assert len(enumerated) == len(tuple(probability_counts(total))) ** 2
        for (left, right), (initial, witnesses) in enumerated.items():
            for k, witness in enumerate(witnesses):
                expected = max(0, max(left[i] + right[i ^ k] for i in range(4)) - total)
                assert witness[k] == expected, (total, left, right, k)
            dominant = max(range(4), key=initial.__getitem__)
            q = initial
            if initial[dominant] > half:
                witness = witnesses[dominant]
                if witness[dominant] > half:
                    q = witness
                else:
                    weight = (initial[dominant] - half) / (initial[dominant] - witness[dominant])
                    q = tuple((1-weight)*a + weight*b for a, b in zip(initial, witness))
                    assert q[dominant] == half
            expected = max(0, max(left) + max(right) - 3*half)
            assert max(0, max(q)-half) == expected, (total, left, right)
        margin_count += len(enumerated)

    assert (table_count, margin_count) == (548590, 35606)
    print(f"unequal Pauli marginals: {table_count} exact tables, {margin_count} marginal pairs")


def main():
    bases = tuple(active_bases())
    certify_separable_control(bases)
    certify_cut_predicate(bases)
    certify_minimum_negativity(bases)
    certify_unequal_marginals()


if __name__ == "__main__":
    main()
