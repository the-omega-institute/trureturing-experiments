"""Local stopping norm and interval antichain weights on a four-prime block."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import prod

primes = (13, 17, 29, 37)
next_prime = 41
product = {mask: prod(p for i, p in enumerate(primes) if mask & 1 << i) for mask in range(16)}
masks = sorted(product, key=product.get)
weight = lambda mask: 2 ** mask.bit_count()


def local_norm(family):
    """Extreme observations are differences of two increasing 0/1 functions."""
    def grow(indices, values):
        if not indices:
            yield values
            return
        mask, *others = indices
        if not any(v and n & mask == n for n, v in values.items()):
            yield from grow(others, {**values, mask: 0})
        yield from grow(others, {**values, mask: 1})

    inverses = []
    for values in grow(family, {}):
        masses = tuple(sum((-1) ** (n ^ m).bit_count() * value
                           for n, value in values.items() if n & m == m) for m in family)
        inverses.append(masses)
    return max(sum(abs(x - y) for x, y in zip(first, second))
               for first, second in combinations(inverses, 2))


@cache
def max_weight(family):
    if not family:
        return 0
    pivot, *rest = family
    compatible = tuple(mask for mask in rest if mask & pivot not in (mask, pivot))
    return max(max_weight(tuple(rest)), weight(pivot) + max_weight(compatible))


def leading(step_values):
    previous = 0
    total = Fraction()
    for x, value in step_values:
        total += Fraction(value - previous, x)
        previous = value
    return total * prod(Fraction(p, p + 2) for p in primes)


if __name__ == '__main__':
    upper = []
    for i, mask in enumerate(masks, 1):
        upper.append((product[mask], local_norm(masks[:i])))
    lower = []
    for t in sorted({x * c for x in product.values() for c in (1, next_prime)}):
        eligible = tuple(m for m in masks if product[m] <= t < next_prime * product[m])
        lower.append((t, max_weight(eligible)))
    print('local norms', [v for _, v in upper])
    print('upper and lower normalized weights', leading(upper), leading(lower))
    print('asymptotic ratio', leading(upper)/leading(lower))
