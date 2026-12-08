from fractions import Fraction
from itertools import product
from math import prod


PRIMES = (2, 3, 5, 7, 11, 13)


def frequency(exponents):
    return prod(Fraction(p)**n for p, n in zip(PRIMES, exponents))


def cell_coefficient(exponents, signs):
    active = tuple(s for n, s in zip(exponents, signs) if n)
    # The coefficient of lambda**len(active) at this frequency.
    return Fraction(prod(active), 2**(len(PRIMES) + len(active)))


def check_address_frequencies():
    exponents = tuple(product((-1, 0, 1), repeat=len(PRIMES)))
    frequencies = {frequency(row): row for row in exponents}
    assert len(frequencies) == 3**6
    assert frequencies[max(frequencies)] == (1,) * 6
    assert max(frequencies) == 30030
    assert min(frequencies) == Fraction(1, 30030)

    odd_frequencies = {key: row for key, row in frequencies.items()
                       if sum(n != 0 for n in row) % 2}
    assert max(odd_frequencies) == 15015
    assert min(odd_frequencies) == Fraction(1, 15015)
    assert odd_frequencies[Fraction(15015)] == (0, 1, 1, 1, 1, 1)
    for signs in product((-1, 1), repeat=len(PRIMES)):
        complement = tuple(-s for s in signs)
        for key, row in frequencies.items():
            coefficient = cell_coefficient(row, signs)
            assert coefficient != 0
            difference = coefficient - cell_coefficient(row, complement)
            assert difference == (2 * coefficient if key in odd_frequencies else 0)
    print('PASS: 729 full frequencies, even-degree cancellation, and extremes 30030 and 15015.')


def check_random_odd_subset():
    indices = tuple(range(len(PRIMES)))
    odd_subsets = tuple(tuple(i for i, take in zip(indices, mask) if take)
                        for mask in product((0, 1), repeat=len(PRIMES)) if sum(mask) % 2)
    assert len(odd_subsets) == 32
    assert max(prod(PRIMES[i] for i in subset) for subset in odd_subsets) == 15015

    # Use nonuniform rational conditional means to compare the two exact laws.
    means = tuple(Fraction(p - 6, 15) for p in PRIMES)
    for signs in product((-1, 1), repeat=len(PRIMES)):
        direct_difference = (
            prod((1 + s*m)/2 for s, m in zip(signs, means))
            - prod((1 - s*m)/2 for s, m in zip(signs, means))
        )
        mean_score = sum(prod(signs[i] * means[i] for i in subset)
                         for subset in odd_subsets) / len(odd_subsets)
        assert mean_score == direct_difference
    print('PASS: an odd-subset score reproduces all 64 signed contrasts exactly.')

    attenuation = Fraction(3, 5)
    weights = [attenuation**len(subset) for subset in odd_subsets]
    amplitude = sum(weights) / 32
    assert amplitude == ((1 + attenuation)**6 - (1 - attenuation)**6) / 64
    assert all(amplitude * weight / sum(weights) == weight / 32 for weight in weights)
    print('PASS: importance weights attain the sharp uniform score amplitude.')


if __name__ == '__main__':
    check_address_frequencies()
    check_random_odd_subset()
