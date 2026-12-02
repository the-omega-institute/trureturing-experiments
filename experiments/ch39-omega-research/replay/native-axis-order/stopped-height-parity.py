"""Exact parity transcripts for squarefree primitive heights on a common Hurwitz shell."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def parity_difference(k, chain):
    counts = Counter()
    for mask in range(1 << k):
        stop = next((j for j, required in enumerate(chain)
                     if required is None or required & mask != required), len(chain))
        counts[stop] += (-1) ** mask.bit_count()
    return Fraction(sum(map(abs, counts.values())), 1 << k)


def strict_chains(k, previous=0):
    yield ()
    for mask in range(previous + 1, 1 << k):
        if previous & mask == previous:
            for tail in strict_chains(k, mask):
                yield (mask,) + tail


def multiply(a, b):
    w, x, y, z = a
    t, i, j, k = b
    return (w*t-x*i-y*j-z*k, w*i+x*t+y*k-z*j,
            w*j-x*k+y*t+z*i, w*k+x*j-y*i+z*t)


def stopped_word(q, word):
    for index, (a, p) in enumerate(word):
        numerator = multiply(q, a)
        if any(x % p for x in numerator):
            return index
        q = tuple(x // p for x in numerator)
    return len(word)


def doubled_units():
    for index in range(4):
        for sign in (-2, 2):
            yield tuple(sign if i == index else 0 for i in range(4))
    yield from product((-1, 1), repeat=4)


def verify():
    for k in range(1, 7):
        full = (1 << k) - 1
        delta = Fraction(2, 1 << k)
        total = 0
        for chain in strict_chains(k):
            total += 1
            expected = delta if full in chain else 0
            assert parity_difference(k, chain) == expected
            assert parity_difference(k, chain + (None,)) == expected
        assert parity_difference(k, (full,)) == delta
        print(k, total, delta)

    primes = (13, 17, 29)
    one = (1, 0, 0, 0)
    word = [((2, 1, 0, 0), 13), ((1, 0, 1, 0), 17), (one, 29)]
    parents = list(doubled_units())
    assert len(set(parents)) == 24
    for unit in parents:
        counts = Counter()
        for mask in range(8):
            bits = tuple(bool(mask & (1 << i)) for i in range(3))
            d = 5 * prod(p for p, bit in zip(primes, bits) if bit)
            q = tuple(d*d*x for x in unit)
            assert tuple(bool(stopped_word(q, [(one, p)])) for p in primes) == bits
            for p, bit in zip(primes, bits):
                assert bool(stopped_word(q, [(one, p*p)])) == bit
            assert bool(stopped_word(q, [(one, prod(primes))])) == all(bits)
            counts[stopped_word(q, word)] += (-1) ** mask.bit_count()
        assert sum(map(abs, counts.values())) == 2
    print("24 directions, eight integral heights, exact word variation 1/4")


if __name__ == "__main__":
    verify()
