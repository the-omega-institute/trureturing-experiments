"""Exact finite-mode fixtures for the reference occupation thresholds."""

from fractions import Fraction as F
from itertools import permutations


def creation_path(occupation, order):
    """Return momentum transfers and the squared ladder factor."""
    counts = dict(occupation)
    momentum = counts[1] - counts[-1]
    path = [momentum]
    factor_squared = 1
    for k in order:
        counts[k] += 1
        factor_squared *= counts[k]
        momentum += k
        path.append(momentum)
    return tuple(path), factor_squared


def check_occupation(mass, n):
    for order in permutations((1, -1)):
        path, weight_squared = creation_path({1: n, -1: n}, order)
        assert path == (0, order[0], 0)
        assert weight_squared == (n + 1)**2

    # The M-scaled bare phase tends to half the signed-transfer curvature integral.
    # The opposite-transfer commutator has the difference of both phases.
    start, end = F(1, 16), F(1, 8)
    coefficient = (end - start) + (end**2 - start**2) / 2
    assert coefficient == F(35, 512)
    enhanced_leading_term = F(n + 1, mass) * coefficient
    return enhanced_leading_term


def check_spectator(mass):
    # In unit geometry q = 4/3 has Lorentz factor 5/3.
    momentum = F(4, 3) * mass
    kinetic = F(2, 3) * mass
    assert (mass + kinetic)**2 == mass**2 + momentum**2
    cases = (
        (F(1), F(1)), (F(1), F(mass, 2)), (F(1, mass), F(mass)),
        (F(0), F(mass)), (F(1), F(0)),
    )
    for occupation_budget, energy_budget in cases:
        weight = min(F(1), occupation_budget, energy_budget / kinetic)
        assert 0 <= weight <= occupation_budget
        assert weight * kinetic <= energy_budget
        # Even-parity current operators leave no cross term between
        # the vacuum and the one-particle spectator.
        vacuum_diagonal, spectator_diagonal = F(1, mass), F(7, 11)
        plus = (1 - weight) * vacuum_diagonal + weight * spectator_diagonal
        minus = (1 - weight) * vacuum_diagonal - weight * spectator_diagonal
        assert plus - minus == 2 * weight * spectator_diagonal
        assert max(abs(plus), abs(minus)) >= weight * abs(spectator_diagonal)
        if (occupation_budget, energy_budget) == (F(1), F(mass, 2)):
            assert weight == F(3, 4)


def main():
    for mass in (12, 48, 192, 768, 3072):
        fixed = check_occupation(mass, n=0)
        growing = check_occupation(mass, n=mass // 2 - 1)
        assert mass * fixed == F(35, 512)
        assert growing == F(35, 1024)
        check_spectator(mass)
        print(f"M={mass:4d}  fixed leading term={fixed}  linear occupation={growing}")
    print("Passed both signed paths at fixed and growing occupation, plus 25 spectator-budget fixtures.")


if __name__ == "__main__":
    main()
