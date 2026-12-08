"""Verify the chronological phase identities entrywise for every coordinate rank choice."""

from itertools import combinations, product


def centered_exponent(coordinate, mask):
    return 1 if coordinate in mask else -1


def replay():
    active = {1, 2, 3}
    empty = {0}
    occupied_pairs = tuple(map(set, combinations(sorted(active), 2)))
    entries = [(0, 0), *product(sorted(active), repeat=2)]
    cases = 0

    for a_mask, target, (row, column) in product(occupied_pairs, sorted(active), entries):
        # All exponents are in units of half the desired marked phase.
        old = 2 * (int(row in a_mask) - 2 * int(row == 0))
        old -= 2 * (int(column == target) - int(column == 0))
        new = centered_exponent(row, a_mask)
        new += centered_exponent(column, active - {target})
        assert old == new
        cases += 1

    for left, right, (row, column) in product(sorted(active), sorted(active), entries):
        old = -2 * (int(row == left) - int(row in empty))
        old += 2 * (int(column == right) - int(column in empty))
        new = centered_exponent(row, active - {left})
        new -= centered_exponent(column, active - {right})
        assert old == new
        cases += 1

    print(f"Verified {cases} entrywise exponents for the two chronological updates.")


if __name__ == "__main__":
    replay()
