from fractions import Fraction as Q


def tube_inverse(speed_ratio_squared, wave_speed_squared, momentum_imag_squared, atoms):
    return speed_ratio_squared - wave_speed_squared - speed_ratio_squared * sum(
        weight / (speed_ratio_squared - speed_squared + mass_squared / momentum_imag_squared)
        for mass_squared, speed_squared, weight in atoms
    )


def check_finite_budget():
    # The point masses of λ=μ/(1−c²) are 2^(−n−1), with sum 1/2.
    count = 12
    atoms = [
        (Q(n**2), 1 - Q(1, 2**n), Q(1, 2 * 4**n))
        for n in range(1, count + 1)
    ]
    budget = sum(weight / (1 - speed) for _, speed, weight in atoms)
    assert budget + Q(1, 2 ** (count + 1)) == Q(1, 2)
    assert sum(weight for _, _, weight in atoms) < Q(1, 6)
    for ratio in (Q(1025, 1024), Q(2)):
        assert tube_inverse(ratio, Q(1, 2), Q(1024**2), atoms) > 0


def check_underlying_finite_raw_mass():
    # The raw masses sum to 1/8, but every atom spends 1/8 of weighted budget.
    count = 5
    atoms = [
        (Q(n**2), 1 - Q(1, 2**n), Q(1, 8 * 2**n))
        for n in range(1, count + 1)
    ]
    raw_mass = Q(1, 8)
    assert sum(weight for _, _, weight in atoms) + Q(1, 8 * 2**count) == raw_mass
    assert sum(weight / (1 - speed) for _, speed, weight in atoms) == Q(count, 8)
    # The omitted positive terms can only decrease the inverse at the lower bracket.
    assert tube_inverse(Q(1025, 1024), Q(1, 2), Q(1024**2), atoms) < 0
    # At ratio squared 2, every term is bounded by twice its raw mass.
    assert 2 - Q(1, 2) - 2 * raw_mass > 0


if __name__ == "__main__":
    check_finite_budget()
    check_underlying_finite_raw_mass()
    print("Exact continuum budget tails and interior forward-tube sign bracket verified.")
