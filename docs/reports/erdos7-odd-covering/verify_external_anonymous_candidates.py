#!/usr/bin/env python3
"""Exact-arithmetic checks for the anonymous candidate-lemma note on Erdos #7.

Claim 1's explicit instance is recomputed from scratch (standard library only).
Claims 2 and 3 check the stated inequalities against the exact rational values
quoted in the note; their sieving derivations are not re-derived here.
"""

from fractions import Fraction as F
from math import isqrt, log10, prod


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return [p for p in range(3, n + 1, 2) if sieve[p]]


def claim1():
    primes = primes_upto(997)
    assert len(primes) == 167, "expected 167 odd primes up to 997"
    s, T = len(primes), 180_000
    cutoff = 2 * s * (T + 2) ** (s - 1)
    widths = []
    for p in primes:
        lo, hi = 0, cutoff.bit_length()
        while lo < hi:
            mid = (lo + hi) // 2
            if p ** mid * (p - 1) >= cutoff:
                hi = mid
            else:
                lo = mid + 1
        assert (p - 1) * p ** (lo - 1) < cutoff <= (p - 1) * p ** lo
        widths.append(lo)
    assert 291 <= min(widths) and max(widths) <= 1834, "width range"
    X = (T + 1) ** s
    Y = prod(T + 1 + b for b in widths)
    ratio = F(Y - X, X)
    assert F(42245, 100000) < ratio < F(42246, 100000), "A/X interval"

    tags = [p for p in primes_upto(T) if p > 997]
    assert len(tags) == 16174, "external prime count"
    scale = 10 ** 18
    lower = F(sum(scale // p for p in tags), scale) - F(len(tags), T + 1)
    upper = lower + F(len(tags), scale)
    assert F(46702, 100000) < lower <= upper < F(46703, 100000), "packing capacity interval"
    assert lower > ratio, "packing capacity must dominate A/X"

    log_threshold = 180_000 * sum(log10(p) for p in primes) + log10(2)
    assert 7.45e7 < log_threshold < 7.49e7, "order of log10(2 Q^180000)"
    return dict(width_min=min(widths), width_max=max(widths), A_over_X=str(ratio),
                capacity_lower=str(lower), log10=log_threshold)


def claim2():
    head = F(76565460527103695067864, 10 ** 23)
    tail = F(1704283052759679898018, 10 ** 23)
    leftovers = 1 - head - tail
    assert head < F(765655, 10 ** 6), "head bound"
    assert tail < F(17043, 10 ** 6), "tail bound"
    assert leftovers > F(2173, 10 ** 4), "leftover bound"
    return dict(head=str(head), tail=str(tail), leftover=str(leftovers))


def claim3():
    gap = F(49911714691425186291070629769769080225753,
            35337583604502720000000000000000000000000000)
    pair = F(49911714691425186291070629769769080225753,
             578970969776172564480000000000000000000000000000)
    assert gap > F(14124, 10 ** 7), "protected gap"
    assert pair > F(1, 12_000_000), "per-pair weight"
    return dict(protected_gap=str(gap), pair_weight=str(pair))


def main():
    result = {"claim1": claim1(), "claim2": claim2(), "claim3": claim3()}
    print("PASS")
    for name, values in result.items():
        print(name, values)


if __name__ == "__main__":
    main()
