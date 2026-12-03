# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.8.0"]
# ///
"""Verify the sharp weighted gap and four shortest equal-weight zero prefixes."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

gate = run_path(str(Path(__file__).with_name("zero-clock-orthogonal-support.py")))


def verify_gap():
    pairs = {(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (0, 6), (3, 6), (0, 12)}
    pairs |= {(b, a) for a, b in pairs}
    levels = sorted(10*a+7*b for a, b in pairs)
    assert levels == [0, 7, 10, 14, 17, 20, 24, 27, 42, 60, 72, 81, 84, 120]
    intervals = []
    for a, b in combinations(pairs, 2):
        slope = (a[0]-a[1]) - (b[0]-b[1])
        offset = a[1]-b[1]
        if slope:
            intervals.append(sorted((( F(3, 17)-offset)/slope,
                                     (-F(3, 17)-offset)/slope)))
    endpoints = sorted({F(1, 2), F(1)} | {v for interval in intervals for v in interval
                                          if F(1, 2) <= v <= 1})
    assert all(any(lo < (a+b)/2 < hi for lo, hi in intervals)
               for a, b in zip(endpoints, endpoints[1:]))
    assert [t for t in endpoints if not any(lo < t < hi for lo, hi in intervals)] == [F(10, 17)]
    print("Unique optimal weight ratios 10:7 and 7:10, minimum gap", F(3, 272))


def cut_periods():
    clocks = []
    for j, prime in enumerate((2, 3, 5, 7, 11, 13)):
        side, axis = divmod(j, 3)
        for harmonic in (1, 2):
            period = arb.pi()/(harmonic*arb(prime).log())
            clocks.append((period, 6*side + 3*(harmonic-1) + axis))
    return clocks


def measure(height, clocks, jitter):
    address = 0
    safe = True
    for period, bit in clocks:
        phase = height/period
        n = int(phase.floor().unique_fmpz())
        offset = (phase-n-arb(1)/2)*period
        assert offset < 0 or offset > 0
        positive = (offset < 0) == (n % 2 == 0)
        if not positive:
            address |= 1 << bit
        distance = abs(offset)
        assert distance < jitter or distance > jitter
        safe = safe and distance > jitter
    return address, safe


def verify_prefix():
    ctx.prec = 128
    clocks = cut_periods()
    labels = [gate["rotor_class"](i) for i in range(4096)]
    classes = {label for label in labels if label is not None}
    assert len(classes)==32 and sum(prod(c)==1 for c in classes)==16
    for i, label in enumerate(labels):
        if label is not None:
            assert all(labels[i^(1<<q)] is None for q in range(12))
    first = {}
    separate = {}
    counts = (Counter(), Counter())
    cutoff = arb(1)/100
    previous = arb(0)
    for start in range(1, 2505, 100):
        number = min(100, 2505-start)
        for i, zero in enumerate(acb.zeta_zeros(start, number), start):
            height = zero.imag
            assert height > previous
            previous = height
            address, safe = measure(height, clocks, cutoff)
            label = labels[address]
            if label is None:
                continue
            for margin in (0, 1):
                if margin and not safe:
                    continue
                row = counts[margin]
                row[label] += 1
                for parity in (-1, 1):
                    key = margin, parity
                    if key not in separate and all(row[c] for c in classes if prod(c)==parity):
                        separate[key] = i
                    if key not in first and all(row[c] >= (10 if prod(c)==parity else 7)
                                                for c in classes):
                        first[key] = i
    assert first == {(0, -1):2026, (0, 1):2132, (1, -1):2504, (1, 1):2421}
    assert separate == {(0, -1):384, (0, 1):294, (1, -1):384, (1, 1):562}
    print("First separate-observation prefixes", separate)
    print("First equal-weight prefixes by hundredths of height error and ten-node parity", first)


if __name__ == "__main__":
    verify_gap()
    verify_prefix()
