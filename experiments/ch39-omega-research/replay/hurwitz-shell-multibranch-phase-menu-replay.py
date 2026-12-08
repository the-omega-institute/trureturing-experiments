"""Check the full and rank-three phase-menu gaps as exact turn fractions."""

from fractions import Fraction


def phase_grids(max_branches, scales):
    for branch_count in range(1, max_branches + 1):
        for scale in scales:
            phase_count = scale * branch_count
            yield {Fraction(step, phase_count) for step in range(phase_count)}


def largest_gap(menu):
    turns = sorted(menu)
    assert turns[0] == 0
    return max(end - start for start, end in zip(turns, turns[1:] + [Fraction(1)]))


def replay(max_branches=64):
    full_menu = set()
    rank_three_menu = set()
    full_grids = iter(phase_grids(max_branches, (8, 12)))
    rank_three_grids = iter(phase_grids(max_branches, (2,)))
    for branch_count in range(1, max_branches + 1):
        full_menu.update(next(full_grids), next(full_grids))
        rank_three_menu.update(next(rank_three_grids))
        assert largest_gap(full_menu) == Fraction(1, 12 * branch_count)
        assert largest_gap(rank_three_menu) == Fraction(1, 2 * branch_count)
    print(f"Verified both sharp phase gaps through {max_branches} branches.")


if __name__ == "__main__":
    replay()
