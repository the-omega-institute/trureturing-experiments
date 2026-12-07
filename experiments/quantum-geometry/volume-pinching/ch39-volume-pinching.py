"""Exact replay of the phase-grid support calculation."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt


def frequencies(size: int, prime: int) -> list[tuple[int, int]]:
    ordered = [
        ((i - j) % prime, (i**2 - j**2) % prime)
        for i, j in product(range(size), repeat=2)
        if i != j
    ]
    assert all(key[0] != 0 for key in ordered)
    assert len(set(ordered)) == size * (size - 1)
    return [
        ((i - j) % prime, (i**2 - j**2) % prime)
        for i, j in combinations(range(size), 2)
    ]


def check_grid_covariance(size: int, prime: int) -> None:
    coordinates = []
    for key in frequencies(size, prime):
        opposite = tuple(-component % prime for component in key)
        coordinates.append((False, ((key, 1), (opposite, 1))))
        # Imaginary part is i times (chi(-key) - chi(key))/2.
        coordinates.append((True, ((key, -1), (opposite, 1))))

    for index, (first_imaginary, first_terms) in enumerate(coordinates):
        assert all(key != (0, 0) for key, _ in first_terms)
        for other_index, (second_imaginary, second_terms) in enumerate(coordinates):
            character_sum = sum(
                weight * other_weight
                for (key, weight), (other_key, other_weight)
                in product(first_terms, second_terms)
                if all((a + b) % prime == 0 for a, b in zip(key, other_key))
            )
            if first_imaginary != second_imaginary:
                assert character_sum == 0
                continue
            factor = -1 if first_imaginary else 1
            covariance = Fraction(factor * character_sum, 4)
            expected = Fraction(1, 2) if index == other_index else Fraction(0)
            assert covariance == expected


def main() -> None:
    energies = [
        14400 + sum(gap for bit, gap in enumerate((106704, 426496, 482625))
                    if word & (1 << bit))
        for word in range(8)
    ]
    assert len(set(energies)) == 8
    assert all(isqrt(energy)**2 == energy for energy in energies)
    assert all(b - a for a, b in combinations(energies, 2))
    check_grid_covariance(size=8, prime=11)

    pairs = len(energies) * (len(energies) - 1) // 2
    assert 4 * pairs < 11**2  # 1/(2 sqrt(28)) > 1/11
    assert 2 * pairs + 1 == 57
    print("8 distinct radiative energies; 121 grid phases")
    print("isotropic 56-coordinate covariance I/2; hull radius > 1/11")
    print("at most 57 actual shape subpackets")


if __name__ == "__main__":
    main()
