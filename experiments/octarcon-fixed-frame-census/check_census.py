"""Count all eight-label real fixed-frame components by dimension."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial

from inertia import check_inertia


def ranks():
    return sorted({Q(k, m) for m in range(2, 9) for k in range(1, m)})


def root_count(p, z):
    # z=(c/(1-c))² increases strictly from zero to infinity.
    fold = 4*p*(1-p)
    if z > 1:
        return 1
    if p >= Q(1, 2) or z < fold:
        return 0
    return 1 if z in (fold, 1) else 2


def positive_shifted_roots(p, z):
    # Substitute t=1+y. For nonzero discriminant, Vieta counts positive
    # y via product (1-sqrt(z))/p and sum (sqrt(z)-2p)/p.
    disc = z - 4*p*(1-p)
    if disc < 0:
        return 0
    positive_sum = z > 4*p*p
    if disc == 0:
        return int(positive_sum)
    if z > 1:
        return 1
    return int(positive_sum) * (1 if z == 1 else 2)


def egf(z):
    coefficients = {(s, 0): Q(2**s, factorial(s)) for s in range(9)}
    for p in ranks():
        for _ in range(root_count(p, z)):
            new = Counter(coefficients)
            for m in range(p.denominator, 9, p.denominator):
                k = int(p*m)
                dim = k*(m-k) - m + 1
                multiplicity = 2**(m-1) if min(k, m-k) == 1 else 1
                for (s, old_dim), weight in coefficients.items():
                    if s+m <= 8:
                        new[s+m, old_dim+dim] += weight*Q(multiplicity, factorial(m))
            coefficients = new
    result = Counter({dim: value*factorial(8) for (s, dim), value in coefficients.items() if s == 8})
    result[0] -= 1
    assert all(value.denominator == 1 for value in result.values())
    return result


def label_partitions():
    """Enumerate each set partition once by inserting labels in order."""
    blocks = []
    def visit(label):
        if label == 8:
            yield tuple(sorted(map(len, blocks)))
            return
        for block in blocks:
            block.append(label)
            yield from visit(label+1)
            block.pop()
        blocks.append([label])
        yield from visit(label+1)
        blocks.pop()
    return Counter(visit(0))


def count_partitions(z, profiles):
    @cache
    def assign(sizes, used):
        if not sizes:
            return Counter({0: 1})
        m, *rest = sizes
        if m == 1:
            return Counter({d: 2*n for d, n in assign(tuple(rest), used).items()})
        result = Counter()
        for k in range(1, m):
            p = Q(k, m)
            for index in range(positive_shifted_roots(p, z)):
                key = (p, index)
                if key in used:
                    continue
                ways = 2**(m-1) if k in (1, m-1) else 1
                dim = (k-1)*(m-k-1)
                for d, n in assign(tuple(rest), used | {key}).items():
                    result[d+dim] += ways*n
        return result

    result = Counter()
    for sizes, count in profiles.items():
        for d, n in assign(sizes, frozenset()).items():
            result[d] += count*n
    result[0] -= 1
    return result


def main():
    profiles = label_partitions()
    assert sum(profiles.values()) == 4140
    folds = sorted({4*p*(1-p) for p in ranks() if p < Q(1, 2)} | {Q(1)})
    previous = Q(0)
    cases = []
    for fold in folds:
        cases.extend([((previous+fold)/2, f"({previous},{fold})"), (fold, str(fold))])
        previous = fold
    cases.append((Q(2), "(1,infinity)"))
    for z, description in cases:
        assert all(root_count(p, z) == positive_shifted_roots(p, z) for p in ranks())
        counts = egf(z)
        assert counts == count_partitions(z, profiles)
        if z == 1:
            assert counts == {0: 49791, 2: 672, 3: 112, 4: 16, 5: 1, 6: 16, 8: 1}
            assert sum(counts.values()) == 50609
        histogram = {dimension: int(counts[dimension]) for dimension in sorted(counts)}
        print(f"z={description:>13}  components={sum(histogram.values()):>7}  dimensions={histogram}")
    diagonal_supports = sum(comb(8, size) for size in range(1, 9))
    grassmann = Counter(rank*(8-rank) for rank in range(1, 9))
    assert diagonal_supports == 255 and sum(grassmann.values()) == 8
    print(f"c=0: {diagonal_supports} nonempty diagonal supports")
    print(f"c=1: Grassmann components by dimension {dict(sorted(grassmann.items()))}")
    check_inertia()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
