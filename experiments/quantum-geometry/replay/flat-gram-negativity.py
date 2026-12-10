"""Check the exact constants in the real flat Gram negativity proof."""

from fractions import Fraction as F


def check_fifth_bound():
    assert F(73, 80) ** 2 < F(5, 6)
    assert F(49, 120) ** 2 > F(1, 6)
    symmetric_core = 2 * (1 - F(73, 80))
    cross_and_corner = F(5, 4) + F(49, 120)
    fifth_cap = 2 + symmetric_core + cross_and_corner
    assert fifth_cap == F(23, 6)

    crossing = (4 - fifth_cap) / 2
    assert 0 <= crossing <= 1
    prefix_cap = 16 + fifth_cap + crossing**2
    assert prefix_cap == 20 - 2 * crossing + crossing**2 == F(2857, 144)
    return prefix_cap - 10


def check_sixth_bound():
    # The root 10 - 4 sqrt(6) is in (0, 1) and solves e^2 - 20e + 4 = 0.
    assert F(9, 4) ** 2 < 6 < F(5, 2) ** 2
    rational_part, radical_part = 10, -4
    assert rational_part**2 + 6 * radical_part**2 - 20 * rational_part + 4 == 0
    assert 2 * rational_part * radical_part - 20 * radical_part == 0
    return 16 * 6  # Square of the raw negativity bound 4 sqrt(6).


def main():
    fifth_raw_bound = check_fifth_bound()
    sixth_raw_bound_squared = check_sixth_bound()
    assert 9**2 < sixth_raw_bound_squared < fifth_raw_bound**2 < 10**2
    assert fifth_raw_bound / 25 == F(1417, 3600)
    print("Exact arithmetic PASS")
    print("p5 <= 2857/144, p6 <= 12 + 4 sqrt(6)")
    print("Universal normalized negativity <= 1417/3600")


if __name__ == "__main__":
    main()
