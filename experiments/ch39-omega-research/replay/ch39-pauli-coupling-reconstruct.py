"""Recover a rational Pauli-label joint table from its three prescribed laws."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement, product


LABELS = range(4)
CELLS = tuple(product(LABELS, repeat=2))
CUTS = tuple(tuple(j for j in LABELS if j not in (0, k)) for k in (1, 2, 3))
VERTICES = tuple(
    tuple(int(label == outcome) for outcome in (row, column, row ^ column) for label in LABELS)
    for row, column in CELLS
)


def facet_slacks(point, mass):
    """Use homogeneous slack so intermediate residual points need no division."""
    slacks = list(point)
    for outside in CUTS:
        s, t, u = (sum(point[offset + other] for other in outside) for offset in (0, 4, 8))
        slacks.extend((t + u - s, s + u - t, s + t - u, 2 * mass - s - t - u))
    return tuple(slacks)


VERTEX_SLACKS = tuple(facet_slacks(vertex, 1) for vertex in VERTICES)


def reconstruct(p, r, q):
    """Return the table as four rows of Fractions, or reject infeasible laws."""
    laws = tuple(tuple(Fraction(weight) for weight in law) for law in (p, r, q))
    if any(len(law) != 4 or sum(law) != 1 for law in laws):
        raise ValueError("Each probability law must have four entries summing to one")

    residual = tuple(weight for law in laws for weight in law)
    mass = Fraction(1)
    slacks = facet_slacks(residual, mass)
    if min(slacks) < 0:
        raise ValueError("The three laws violate a simplex or XOR inequality")

    weights = [Fraction(0) for _ in CELLS]
    # Each nonfinal step moves to a proper face of the nine-dimensional polytope.
    for _ in range(10):
        vertex_index = next(
            i for i, vertex_slacks in enumerate(VERTEX_SLACKS)
            if all(slack != 0 or vertex_slack == 0
                   for slack, vertex_slack in zip(slacks, vertex_slacks))
        )
        vertex = VERTICES[vertex_index]
        vertex_slacks = VERTEX_SLACKS[vertex_index]
        bound = min(
            slack / vertex_slack
            for slack, vertex_slack in zip(slacks, vertex_slacks)
            if vertex_slack > 0
        )
        coefficient = min(mass, bound)
        weights[vertex_index] += coefficient
        mass -= coefficient
        if mass == 0:
            return tuple(tuple(weights[offset:offset + 4]) for offset in (0, 4, 8, 12))

        residual = tuple(value - coefficient * entry for value, entry in zip(residual, vertex))
        slacks = facet_slacks(residual, mass)

    raise ArithmeticError("A nonzero residual remains after ten vertices")


def marginals(table):
    p = tuple(sum(row) for row in table)
    r = tuple(sum(table[i][j] for i in LABELS) for j in LABELS)
    q = tuple(sum(table[i][i ^ k] for i in LABELS) for k in LABELS)
    return p, r, q


def check_examples():
    def law(*integers):
        total = sum(integers)
        return tuple(Fraction(i, total) for i in integers)

    examples = (
        ("point mass", (law(0, 0, 1, 0), law(0, 0, 0, 1), law(0, 1, 0, 0)), 1),
        ("boundary with zero labels", (law(1, 1, 0, 0),) * 3, 4),
        ("unequal boundary", (law(8, 2, 0, 0), law(0, 1, 9, 0), law(0, 1, 7, 2)), 3),
    )
    for name, laws, expected_support in examples:
        table = reconstruct(*laws)
        assert marginals(table) == laws
        assert all(value >= 0 for row in table for value in row)
        support = sum(value > 0 for row in table for value in row)
        assert support == expected_support
        print(f"{name}: exact three-law recovery with {support} cells")

    cell_weights = law(1, 3, 17, 2, 5, 13, 7, 19, 11, 9, 8, 4, 13, 7, 15, 21)
    interior_table = tuple(cell_weights[start:start + 4] for start in (0, 4, 8, 12))
    laws = marginals(interior_table)
    assert min(facet_slacks(sum(laws, ()), 1)) > 0
    recovered = reconstruct(*laws)
    assert marginals(recovered) == laws
    assert all(value >= 0 for row in recovered for value in row)
    support = sum(value > 0 for row in recovered for value in row)
    assert support <= 10
    print(f"interior unequal laws: exact three-law recovery with {support} cells")

    half_supported = (law(1, 1, 0, 0),) * 3
    doubled_denominator = reconstruct(*half_supported)
    assert all(doubled_denominator[i][j] == Fraction(1, 4) for i, j in product(range(2), repeat=2))
    parity_lattice = (law(3, 1, 0, 0), law(1, 3, 0, 0), law(2, 2, 0, 0))
    same_denominator = reconstruct(*parity_lattice)
    assert marginals(same_denominator) == parity_lattice
    assert all((4 * value).denominator == 1 for row in same_denominator for value in row)
    print("denominator examples: doubling is sharp and parity can preserve the input denominator")

    p, r, q = law(6, 2, 1, 1), law(2, 6, 1, 1), law(4, 6, 5, 5)
    for k in LABELS:
        assert max(0, *(p[i] + r[i ^ k] - 1 for i in LABELS)) <= q[k]
        assert q[k] <= sum(min(p[i], r[i ^ k]) for i in LABELS)
    try:
        reconstruct(p, r, q)
    except ValueError:
        print("infeasible unequal laws rejected despite all coordinate bounds")
    else:
        raise AssertionError("an XOR cut violation went undetected")


def count_laws(indices):
    counts = [0] * 12
    for index in indices:
        row, column = divmod(index, 4)
        counts[row] += 1
        counts[4 + column] += 1
        counts[8 + (row ^ column)] += 1
    return tuple(counts)


def check_small_grids():
    for denominator in (1, 2, 3):
        distributions = sorted({
            count_laws(cells)[:4]
            for cells in combinations_with_replacement((0, 4, 8, 12), denominator)
        })
        integral = {count_laws(cells)
                    for cells in combinations_with_replacement(range(16), denominator)}
        doubled = {
            tuple(count // 2 for count in point)
            for cells in combinations_with_replacement(range(16), 2 * denominator)
            for point in (count_laws(cells),)
            if all(count % 2 == 0 for count in point)
        }
        recovered, requires_doubling = 0, 0
        for count_laws_on_grid in product(distributions, repeat=3):
            point = sum(count_laws_on_grid, ())
            laws = tuple(tuple(Fraction(count, denominator) for count in law)
                         for law in count_laws_on_grid)
            try:
                table = reconstruct(*laws)
            except ValueError:
                assert point not in doubled, (denominator, point)
                continue
            assert point in doubled and marginals(table) == laws
            assert sum(weight > 0 for row in table for weight in row) <= 10
            lattice = all(sum(point[offset + j] for offset in (0, 4, 8) for j in cut) % 2 == 0
                          for cut in CUTS)
            assert (point in integral) == lattice
            scale = denominator if lattice else 2 * denominator
            assert all((scale * weight).denominator == 1 for row in table for weight in row)
            recovered += 1
            requires_doubling += not lattice
        assert recovered == len(doubled)
        print(f"D={denominator}: {len(distributions)**3} triples, {recovered} feasible, "
              f"{requires_doubling} require denominator 2D")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("weights", nargs="*", metavar="WEIGHT",
                        help="Four weights each for p, r and q. Omit to replay the examples.")
    args = parser.parse_args()
    if not args.weights:
        check_examples()
        check_small_grids()
        return
    if len(args.weights) != 12:
        parser.error("supply exactly twelve rational weights")
    p, r, q = (args.weights[start:start + 4] for start in (0, 4, 8))
    try:
        table = reconstruct(p, r, q)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    for row in table:
        print(" ".join(map(str, row)))


if __name__ == "__main__":
    main()
