"""Exact rational hold bounds for the eight-word tensor volume clock."""

from fractions import Fraction
from itertools import product
from math import isqrt


def square_energy_roots() -> list[int]:
    gaps = (106704, 426496, 482625)
    energies = [
        14400 + sum(gap for bit, gap in enumerate(gaps) if word & (1 << bit))
        for word in range(8)
    ]
    roots = [isqrt(energy) for energy in energies]
    assert all(root * root == energy for root, energy in zip(roots, energies))
    assert len(set(roots)) == 8
    return roots


def moment_frequencies(size: int) -> set[tuple[int, ...]]:
    pairs = {
        tuple(int(k == i) - int(k == j) for k in range(size))
        for i, j in product(range(size), repeat=2)
        if i != j
    }
    pair_sums = {
        tuple(a + b for a, b in zip(first, second))
        for first, second in product(pairs, repeat=2)
    }
    return (pairs | pair_sums) - {(0,) * size}


def main() -> None:
    roots = square_energy_roots()
    frequencies = moment_frequencies(len(roots))
    assert len(frequencies) == 868
    assert all(sum(n) == 0 and sum(map(abs, n)) <= 4 for n in frequencies)
    first_derivative = min(
        abs(sum(Fraction(weight, 2 * root) for weight, root in zip(n, roots)))
        for n in frequencies
    )
    assert first_derivative == Fraction(1, 730380)
    second_derivative = Fraction(2, 4 * min(roots) ** 3)
    mu = Fraction(1, 10**6)
    curvature_bound = Fraction(3, 10**7)
    assert second_derivative < curvature_bound
    assert first_derivative - curvature_bound > mu
    oscillatory_bound = 2 / mu + curvature_bound / mu**2
    pair_count = len(roots) * (len(roots) - 1) // 2
    delta = Fraction(1, 8 * pair_count)
    sufficient_hold = oscillatory_bound / delta
    assert sufficient_hold == 515_200_000
    assert Fraction(1, 2) - 2 * pair_count * delta == Fraction(1, 4)

    first, second = roots[-2:]
    pair_width_bound = (Fraction(1, first) - Fraction(1, second)) / 2
    assert pair_width_bound == Fraction(27, 975415)
    assert 113_000 * pair_width_bound < Fraction(157, 50)

    pair_phases = [roots[i | j] - roots[i] - roots[j] + roots[0]
                   for i, j in ((1, 2), (1, 4), (2, 4))]
    cubic_phase = roots[-1] - sum(roots[i] for i in (3, 5, 6)) + sum(
        roots[i] for i in (1, 2, 4)
    ) - roots[0]
    assert pair_phases == [-152, -156, -288]
    assert all(coefficient % 4 == 0 for coefficient in pair_phases)
    assert cubic_phase == 134 and cubic_phase % 4 == 2

    print(f"{len(frequencies)} nonzero moment frequencies")
    print(f"minimum derivative at zero shape energy: {first_derivative}")
    print(f"sufficient dimensionless hold: {sufficient_hold}")
    print(f"pair phase arc is shorter than pi at hold 113000: {pair_width_bound}")


if __name__ == "__main__":
    main()
