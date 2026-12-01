"""Exact finite checks for the prime-sum corrected shell phase argument."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, pairwise, product
from math import factorial, isqrt, prod


def verify_shell_square_classes():
    shell = {
        244: (4, (2, 13, 31, 61)),
        724: (28, (2, 7, 181)),
        804: (12, (2, 3, 37, 67)),
    }
    for chord, (square_root, primes) in shell.items():
        assert all(p > 1 and all(p % d for d in range(2, isqrt(p) + 1))
                   for p in primes)
        assert len(set(primes)) == len(primes)
        assert chord * (3468 - chord) == square_root**2 * prod(primes)
        assert (Fraction(2) - Fraction(chord, 867)).denominator > 1

    for chosen_count in range(1, 1 + len(shell)):
        for chosen in combinations(shell, chosen_count):
            exponents = Counter(p for chord in chosen for p in shell[chord][1])
            assert any(power % 2 for power in exponents.values())
    assert sum(Fraction(8**j, factorial(j)) for j in range(9)) > 1734
    return len(shell)


def verify_dirichlet_coefficients():
    prime_weights = {2: Fraction(1, 2), 3: Fraction(-2, 3),
                     5: Fraction(3, 5), 7: Fraction(-4, 7)}
    coefficient_counts = []
    for order in range(1, 7):
        coefficients = defaultdict(Fraction)
        multiplicities = Counter()
        for ordered_primes in product(prime_weights, repeat=order):
            index = prod(ordered_primes)
            coefficients[index] += prod(prime_weights[p] for p in ordered_primes)
            multiplicities[index] += 1

        assert max(coefficients) == max(prime_weights)**order
        assert sum(multiplicities.values()) == len(prime_weights)**order
        for index, coefficient in coefficients.items():
            remaining = index
            exponents = {}
            for prime in prime_weights:
                exponent = 0
                while remaining % prime == 0:
                    remaining //= prime
                    exponent += 1
                exponents[prime] = exponent
            assert remaining == 1 and sum(exponents.values()) == order
            multinomial = factorial(order) // prod(factorial(e) for e in exponents.values())
            assert multiplicities[index] == multinomial <= factorial(order)
            assert coefficient == multinomial * prod(prime_weights[p]**e
                                                      for p, e in exponents.items())

        diagonal = sum(value**2 for value in coefficients.values())
        upper_bound = factorial(order) * sum(value**2 for value in prime_weights.values())**order
        assert diagonal <= upper_bound
        coefficient_counts.append(len(coefficients))
    return coefficient_counts


def verify_fold_and_grid():
    step = Fraction(1, 4)
    image = [step * i for i in range(33)]
    image[13] = Fraction(5, 2)
    image[21] = Fraction(5)
    centers = tuple(Fraction(n, 8) for n in (9, 22, 24, 33, 40))
    radius = Fraction(1, 16)

    def in_tube(value):
        return min(abs(value - center) for center in centers) <= radius

    def tube_length(lo, hi):
        return sum(max(0, min(hi, center + radius) - max(lo, center - radius))
                   for center in centers)

    slopes = []
    signed_terms = []
    unsigned_times = []
    bad_cells = []
    good_hits = []
    bad_hits = []
    enlarged_radius = radius + 3 * step / 2
    for cell, (left, right) in enumerate(pairwise(image)):
        slope = (right - left) / step
        slopes.append(slope)
        if slope:
            lower, upper = sorted((left, right))
            time = tube_length(lower, upper) / abs(slope)
        else:
            time = step if in_tube(left) else Fraction(0)
        signed_terms.append(time * slope)
        unsigned_times.append(time)

        midpoint = (left + right) / 2
        if abs(slope - 1) > Fraction(1, 2):
            bad_cells.append(cell)
            if in_tube(midpoint):
                bad_hits.append(cell)
        elif in_tube(midpoint):
            good_hits.append(cell)
            nearest = min(centers, key=lambda center: abs(center - midpoint))
            assert max(abs(left - nearest), abs(right - nearest)) <= enlarged_radius

    signed_total = sum(signed_terms)
    assert signed_total == tube_length(image[0], image[-1])
    assert any(term < 0 for term in signed_terms)
    assert any(not slope and time == step for slope, time in zip(slopes, unsigned_times))
    assert good_hits == [4, 16] and bad_hits == [12, 13, 20]
    fold_error = sum(step * abs(slopes[cell] - 1) for cell in bad_cells)
    assert sum(unsigned_times) <= signed_total + sum(unsigned_times) / 2 + fold_error
    return signed_total, sum(unsigned_times), len(good_hits), len(bad_hits)


def verify_crossing_integral():
    # A counts ordered observations, with repeats. F_0(t)=t is the comparison count.
    observations = tuple(Fraction(n, 4) for n in (1, 1, 5, 16, 21, 28, 28))
    predictions = tuple(Fraction(n, 4) for n in (3, 7, 10, 18, 14, 22, 27))
    levels = tuple(Fraction(n, 2) for n in range(1, 2 * len(observations), 2))
    margins = tuple(2 * abs(height - level) for height, level in zip(predictions, levels))
    assert predictions[3] > predictions[4] and len(set(observations)) < len(observations)
    cuts = sorted({Fraction(0), Fraction(8), *observations, *predictions, *levels,
                   *(height - margin for height, margin in zip(predictions, margins)),
                   *(height + margin for height, margin in zip(predictions, margins))})

    far_integral = Fraction(0)
    residual_square = Fraction(0)
    directions = set()
    rows = tuple(zip(observations, predictions, levels, margins))
    for left, right in pairwise(cuts):
        midpoint = (left + right) / 2
        count = sum(height <= midpoint for height in observations)
        residual_square += ((right - count)**3 - (left - count)**3) / 3

        far_crossings = []
        for observed, predicted, level, margin in rows:
            if not (min(observed, predicted) < midpoint < max(observed, predicted)
                    and abs(midpoint - predicted) > margin):
                continue
            sign = 1 if predicted < observed else -1
            directions.add(sign)
            far_crossings.append(predicted)
            assert min(count, midpoint) < level < max(count, midpoint)
            assert sign * (midpoint - level) >= abs(midpoint - predicted) / 2
            far_integral += abs((right - predicted)**2 - (left - predicted)**2)
        residual = abs(midpoint - count)
        assert len(far_crossings) <= 2 * residual
        assert sum(2 * abs(midpoint - h) for h in far_crossings) <= 8 * residual**2

    squared_excess = sum(max(0, (observed - predicted)**2 - margin**2)
                         for observed, predicted, _, margin in rows)
    assert directions == {-1, 1}
    assert far_integral == squared_excess <= 8 * residual_square
    return far_integral, residual_square


def main():
    print("Verified shell square classes:", verify_shell_square_classes())
    print("Verified product counts by moment order:", verify_dirichlet_coefficients())
    signed, unsigned, good, bad = verify_fold_and_grid()
    print(f"Fold integral {signed}, unsigned time {unsigned}, good hits {good}, bad hits {bad}")
    far, residual = verify_crossing_integral()
    print(f"Far crossing integral {far}, squared count residual integral {residual}")


if __name__ == "__main__":
    main()
