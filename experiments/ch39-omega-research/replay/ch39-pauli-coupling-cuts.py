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
            for q in counts:
                primal = primal_feasible(p, q, bases)
                assert primal == cut_feasible(p, q, total), (total, p, q)
                checked += 1
                feasible += primal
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


def main():
    bases = tuple(active_bases())
    certify_separable_control(bases)
    certify_cut_predicate(bases)


if __name__ == "__main__":
    main()
