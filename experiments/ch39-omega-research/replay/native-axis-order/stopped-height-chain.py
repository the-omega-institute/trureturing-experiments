"""Exact one-run distances for distributions on a Boolean cube of prime heights."""

from fractions import Fraction
from itertools import permutations, product
from math import comb


def upper_sums(mass):
    """z[T] is the sum of the signed weights of all supersets of T."""
    z = list(mass)
    for i in range((len(z) - 1).bit_length()):
        bit = 1 << i
        for mask in range(len(z)):
            if not mask & bit:
                z[mask] += z[mask | bit]
    return z


def chain_variation(z):
    """For balanced signed weights (z[0] == 0), maximize closed-chain variation."""
    best = [0] * len(z)
    for mask in range(1, len(z)):
        best[mask] = max(
            best[mask ^ bit] + abs(z[mask] - z[mask ^ bit])
            for bit in (1 << i for i in range(mask.bit_length())) if mask & bit
        )
    return best[-1] + abs(z[-1])


def stopping_variation(mass, order):
    """Twice the observed TV in the same units as the signed weights."""
    outcomes = [0] * (len(order) + 1)
    for mask, weight in enumerate(mass):
        stop = next((j for j, i in enumerate(order) if not mask & (1 << i)), len(order))
        outcomes[stop] += weight
    return sum(map(abs, outcomes))


def interval_norm(k, first, last):
    """L1 norm of the inverse zeta transform of consecutive occupied ranks."""
    total = 0
    for size in range(last + 1):
        weight = sum((-1)**(t - size) * comb(k - size, t - size)
                     for t in range(max(first, size), last + 1))
        total += comb(k, size) * abs(weight)
    return total


def check_small_laws(k):
    width = 1 << k
    orders = list(permutations(range(k)))
    tested = 0
    factor = max(2**(r - 1) * comb(k, r) for r in range(1, k + 1))
    for mass in product((-1, 0, 1), repeat=width):
        if sum(mass) or not any(mass):
            continue
        variation = chain_variation(upper_sums(mass))
        assert variation == max(stopping_variation(mass, order) for order in orders)
        assert sum(map(abs, mass)) <= factor * variation
        tested += 1
    return tested


def check_attainment(k, rank):
    # Summing even-minus-odd subset indicators over all rank-sized designs.
    signed = [(-1)**mask.bit_count() * comb(k - mask.bit_count(), rank - mask.bit_count())
              if mask.bit_count() <= rank else 0 for mask in range(1 << k)]
    positive_mass = sum(max(v, 0) for v in signed)
    assert sum(signed) == 0 and positive_mass == 2**(rank - 1) * comb(k, rank)
    z = upper_sums(signed)
    assert all(v == ((-1)**rank if mask.bit_count() == rank else 0)
               for mask, v in enumerate(z))
    variation = chain_variation(z)
    assert variation == 2
    return Fraction(variation, 2 * positive_mass)


def main():
    for k in range(1, 4):
        print(f"k={k}: {check_small_laws(k)} nonzero balanced ternary laws checked")
    for k in range(1, 25):
        peak, rank = max((2**r * comb(k, r), r) for r in range(1, k + 1))
        best_interval = max(interval_norm(k, a, b)
                            for a in range(1, k + 1) for b in range(a, k + 1))
        assert best_interval == peak
        if k <= 12:
            observed = check_attainment(k, rank)
            assert observed == Fraction(2, peak)
            print(f"k={k} rank={rank}: disjoint laws, optimal stopped TV={observed}")
    print("All rank-interval inverse norms checked through k=24.")


if __name__ == "__main__":
    main()
