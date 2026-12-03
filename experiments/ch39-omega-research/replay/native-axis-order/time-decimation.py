"""Compute the laws of equal-length single and paired native quaternion increments."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb


PAIRS = tuple(permutations((1, 2, 3), 2))


def word(pair, returns):
    axes = list(pair)
    for back in returns:
        a, b = axes[-2:]
        axes.append(a if back else a ^ b)
    return tuple(axes)


def grouped(axes):
    return tuple(x ^ y for x, y in zip(axes[::2], axes[1::2], strict=True))


def local_patterns():
    returning = []
    for bits in product((0, 1), repeat=4):
        coarse = grouped(word((1, 2), bits))
        assert (coarse[0] == coarse[1]) == (bits[:2] == (1, 1))
        is_aba = coarse[0] == coarse[2] and coarse[0] != coarse[1]
        if is_aba:
            returning.append(bits)
        if sum(bits) <= 1:
            assert is_aba == bool(bits[0] or bits[3])
    assert set(returning) == {(0,0,0,1), (1,0,0,0), (0,1,0,1), (1,0,1,0)}


def distributions(length, numerator, denominator):
    fine, coarse = Counter(), Counter()
    # A common integer denominator for all words in each finite law.
    for paired, dist in ((False, fine), (True, coarse)):
        n = (2 if paired else 1)*length-2
        for bits in product((0,1), repeat=n):
            count=sum(bits)
            weight=numerator**count * (denominator-numerator)**(n-count)
            for pair in PAIRS:
                record = word(pair, bits)
                dist[grouped(record) if paired else record] += weight
        scale = 6 * denominator**n
        assert sum(dist.values()) == scale
        for item in dist:
            dist[item] = Fraction(dist[item], scale)
    return fine, coarse


def tv(a, b):
    return sum(abs(a.get(k,0)-b.get(k,0)) for k in a.keys() | b.keys()) / 2


def binomial(n, p):
    return {j: comb(n,j) * p**j * (1-p)**(n-j) for j in range(n+1)}


if __name__ == "__main__":
    local_patterns()
    for r in map(Fraction, ("0","1/20","1/4","3/4","1")):
        for m in range(2,8):
            fine, coarse = distributions(m,r.numerator,r.denominator)
            err = tv(fine,coarse)
            repetition = sum(p for pattern,p in coarse.items()
                             if any(x == y for x,y in zip(pattern,pattern[1:])))
            assert repetition == 1-(1-r*r)**(m-1) and err >= repetition
            near = tv(binomial(m-2,r), binomial(m-2,2*r-r*r))
            assert abs(err-near) <= ((m-1)+6*(m-2))*r*r
            if m in (3,5,7):
                print(f"return probability {r}, record length {m}, full TV {err}")
