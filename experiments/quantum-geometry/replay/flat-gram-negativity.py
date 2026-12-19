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


def check_joint_tail_bound():
    # Completing the square and intersecting the two fifth-prefix bounds.
    core_deficit_factor = F(4, 3)
    square_coefficient = 3 - core_deficit_factor
    fifth_increment = 12 + F(13, 4) + 1 / (4 * square_coefficient)
    assert fifth_increment == F(77, 5)
    crossing = (20 - (4 + fifth_increment)) / 2
    assert crossing == F(3, 10)
    fifth_prefix = 4 + fifth_increment + crossing**2
    assert fifth_prefix == 20 + crossing**2 - 2 * crossing == F(1949, 100)

    # At the crossover of the two projected-energy estimates for R_7.
    cap = F(3, 4)
    norm_bound = F(4, 3)
    eta_cutoff = F(1, 25)
    projection_square = cap / norm_bound
    assert projection_square == F(9, 16)
    assert norm_bound * (1 - projection_square) >= eta_cutoff * projection_square
    assert cap < F(13, 15) ** 2
    assert eta_cutoff * (1 - projection_square) < F(2, 15) ** 2

    epsilon_cutoff = F(1, 3)
    seventh_cap = 1 - eta_cutoff
    projection_limit = F(1, 3)
    assert epsilon_cutoff <= (1 - projection_limit) * seventh_cap
    assert seventh_cap * (1 - projection_limit) >= epsilon_cutoff * projection_limit
    # epsilon_min = (1 - 2 sqrt(2)/5)^2 / (2/3) = a - b sqrt(2).
    assert (2 * F(1, 5)) ** 2 * 2 == seventh_cap * projection_limit
    a = (1 + F(8, 25)) / (1 - projection_limit)
    b = F(4, 5) / (1 - projection_limit)
    assert a == F(99, 50) and b == F(60, 50)
    assert a**2 > 2 * b**2 > (a - epsilon_cutoff)**2
    sixth_prefix_constant = 22 - a
    sixth_raw_constant = sixth_prefix_constant - 12
    assert sixth_prefix_constant == F(1001, 50)
    assert sixth_raw_constant == F(401, 50)
    # Compare to the positive bounds by squaring just the radical terms.
    assert 2 * b**2 > (fifth_prefix - 10 - sixth_raw_constant) ** 2
    upper = F(389, 1000)
    assert 25 * upper > sixth_raw_constant
    assert (25 * upper - sixth_raw_constant)**2 > 2 * b**2
    assert upper < F(1417, 3600)


def main():
    if not __debug__:
        raise SystemExit("Run this exact replay with Python assertions enabled.")
    fifth_raw_bound = check_fifth_bound()
    sixth_raw_bound_squared = check_sixth_bound()
    assert 9**2 < sixth_raw_bound_squared < fifth_raw_bound**2 < 10**2
    assert fifth_raw_bound / 25 == F(1417, 3600)
    check_joint_tail_bound()
    print("Exact arithmetic PASS")
    print("p5 <= 1949/100, p6 <= (1001 + 60 sqrt(2))/50")
    print("Universal normalized negativity <= (401 + 60 sqrt(2))/1250 < 389/1000")


if __name__ == "__main__":
    main()
