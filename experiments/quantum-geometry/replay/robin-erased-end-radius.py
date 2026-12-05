"""Certify the noise radii for a three-frame Robin reading with either end erased.

Run with python-flint 0.9.0. The promise is ray minimum <= 1/2 or >= 2.
The arithmetic addresses include the sentinel 1.
"""

from array import array
from bisect import bisect_left
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SIZE = 64**3
ctx.prec = 124
C = arb.const_euler().exp()
H = arb(64).log()


def odd_divisor_sums():
    sigma = array("I", [0]) * (2 * SIZE)
    for divisor in range(1, 2 * SIZE, 2):
        for n in range(divisor, 2 * SIZE, 2 * divisor):
            sigma[n] += divisor
    return sigma


def ray_parameters(q, sigma):
    odd = q // (q & -q)
    return arb(q).log(), arb(2 * sigma[odd]) / odd, arb(sigma[odd]) / q


def classify(sigma):
    # For k >= 1 the increase in C log(log q + kh) is at least
    # Ch/(log(2*SIZE)+(k+1)h). The divisor increase is at most
    # (1+log(2*SIZE))/64**k by the harmonic-sum bound for D(odd q).
    # The second bound falls by 64 each step; the first falls by less than two.
    top = arb(2 * SIZE).log()
    assert C * H / (top + 2 * H) > (1 + top) / 64
    labels = bytearray(SIZE)
    for q in range(SIZE, 2 * SIZE):
        y, ceiling, defect = ray_parameters(q, sigma)
        r0 = C * y.log() - ceiling + defect
        r1 = C * (y + H).log() - ceiling + defect / 64
        if r0 < arb(1) / 2 or r1 < arb(1) / 2:
            labels[q - SIZE] = 1
        elif r0 > 2 and r1 > 2:
            labels[q - SIZE] = 2
        else:
            assert r0 > arb(1) / 2 and r1 > arb(1) / 2 and (r0 < 2 or r1 < 2)
    assert Counter(labels) == {0: 40185, 1: 71, 2: 221888}
    return labels


def verify_sequential_memory(labels, sigma, readings, raw_gaps, threshold):
    """Certify pooled records for each register and distinguish its first-gate states."""
    cases = (
        ((0x7d6e6b7e4be74577, 0x82809481b408a288, 0x0011000000101800),
         (7, 12, 30), (62, 62, 8), (156, 36)),
        ((0x95f542bdcb3b371b, 0x680a2d4220c0c8e4, 0x0200100014040000, 0x0000800000000000),
         (16, 47, 57, 62), (52, 62, 62, 52, 30, 7), (215, 41)),
    )
    forced_original = {
        (7, 62): (294840, 418302), (30, 8): (385560, 385578),
        (30, 47): (388080, 388038), (52, 16): (498960, 476199),
        (52, 57): (478800, 478821), (62, 16): (458640, 517158),
    }
    for record, (low, high) in forced_original.items():
        for q, expected in ((low, 1), (high, 2)):
            assert labels[q - SIZE] == expected
            ends = ((q - SIZE) // 64, (q - SIZE) % 4096)
            assert 64 * record[0] + record[1] in ends
        yl, hl, dl = ray_parameters(low, sigma)
        yh, hh, dh = ray_parameters(high, sigma)
        # Each variable term stays between its k=1 value and zero for k>=1.
        log_term = C * ((yh + H) / (yl + H)).log()
        defect_term = (dh - dl) / 64
        difference = hl - hh + arb(0).union(log_term) + arb(0).union(defect_term)
        assert abs(difference) < arb("1.50285")

    scale = 10**12
    boundary = int((scale * threshold).ceil().unique_fmpz()) + 2
    bins = {SIZE + i: tuple(int((r * scale).floor().unique_fmpz()) for r in readings(SIZE + i))
            for i, label in enumerate(labels) if label}

    def separates(lows, highs, k):
        # Pairs outside this range of integer bins are strictly farther than the threshold.
        ordered = sorted((bins[q][k], q) for q in highs)
        for low in lows:
            lower = bisect_left(ordered, (bins[low][k] - boundary, 0))
            upper = bisect_left(ordered, (bins[low][k] + boundary + 1, 0))
            for _, high in ordered[lower:upper]:
                if (low, high, k) == (504000, 274488, 0):
                    continue
                gap = abs(readings(low)[k] - readings(high)[k])
                if gap < threshold:
                    return False
                assert gap > threshold
        return True

    for reverse, (masks, clique, suffixes, expected) in enumerate(cases):
        state = {}
        for i, mask in enumerate(masks):
            for gate in range(64):
                if mask & (1 << gate):
                    assert gate not in state
                    state[gate] = i
        assert len(state) == 64
        pools = [[(set(), set()) for _ in range(64)] for _ in masks]
        for q in bins:
            for word in {(q - SIZE) // 64, (q - SIZE) % 4096}:
                first, second = divmod(word, 64)
                if reverse:
                    first, second = second, first
                pools[state[first]][second][labels[q - SIZE] - 1].add(q)
        counts = [0, 0]
        for row in pools:
            for lows, highs in row:
                k = 0 if separates(lows, highs, 0) else 1
                if k:
                    assert separates(lows, highs, 1)
                counts[k] += 1
        assert tuple(counts) == expected

        # Each pair in the clique has a common second gate forcing opposite probes.
        for (left, right), second in zip(combinations(clique, 2), suffixes, strict=True):
            records = [(second, a) if reverse else (a, second) for a in (left, right)]
            demands = []
            for record in records:
                original = record in forced_original
                if not original:
                    assert raw_gaps[64 * record[0] + record[1]] < arb("1.144")
                demands.append(original)
            assert demands[0] != demands[1]
        print("Reverse order" if reverse else "Forward order",
              "memory states:", len(masks), "pooled choices k=0 / k=1:", *counts)


def certify():
    sigma = odd_divisor_sums()
    labels = classify(sigma)

    @cache
    def readings(q):
        y, ceiling, defect = ray_parameters(q, sigma)
        return C * y.log() - ceiling + defect, C * (y + H).log() - ceiling + defect / 64

    fixed_witnesses = ((3646, 495495, 495488), (314, 282240, 348474))
    fixed_gaps = [abs(readings(low)[k] - readings(high)[k])
                  for k, (_, low, high) in enumerate(fixed_witnesses)]
    adaptive_gap = abs(readings(504000)[0] - readings(274488)[0])
    pair_count = 0
    raw_gaps = {}
    distinct_pairs = set()
    strategy = Counter()
    free_choices = 0
    for record in range(64**2):
        parents = {SIZE + 64 * record + i for i in range(64)}
        parents.update(SIZE + 64**2 * i + record for i in range(64))
        lows = [q for q in parents if labels[q - SIZE] == 1]
        highs = [q for q in parents if labels[q - SIZE] == 2]
        if not lows or not highs:
            continue
        gaps = [arb(100), arb(100)]
        for low in lows:
            for high in highs:
                pair_count += 1
                distinct_pairs.add((low, high))
                for k in (0, 1):
                    gap = abs(readings(low)[k] - readings(high)[k])
                    if (record, low, high) != fixed_witnesses[k]:
                        assert gap > fixed_gaps[k]
                    if k == 0 and (record, low, high) != fixed_witnesses[0]:
                        assert gap > arb("0.00217847")
                    if k == 0 and record == 192 and (low, high) != (504000, 274488):
                        assert gap > adaptive_gap
                    if gap < gaps[k]:
                        gaps[k] = gap
                    else:
                        assert gap > gaps[k]
        raw_gaps[record] = gaps[0]
        if gaps[0] > gaps[1]:
            k = 0
        else:
            assert gaps[1] > gaps[0]
            k = 1
        strategy[k] += 1
        if record == 192:
            assert k == 0 and gaps[k].overlaps(adaptive_gap)
        else:
            assert gaps[k] > adaptive_gap
        if gaps[1 - k] > adaptive_gap:
            free_choices += 1
        else:
            assert gaps[1 - k] < adaptive_gap

    assert (pair_count, len(distinct_pairs)) == (14967, 14966)
    assert strategy == {0: 89, 1: 53} and free_choices == 7

    # For the fixed-probe witness, all three terms of R(high)-R(low)
    # are positive. The log ratio and the scaled defect decrease with k.
    ylo, hlo, elo = ray_parameters(282240, sigma)
    yhi, hhi, ehi = ray_parameters(348474, sigma)
    assert yhi > ylo and hlo > hhi and ehi > elo
    fixed_tail = hlo - hhi + C * ((yhi + 2 * H) / (ylo + 2 * H)).log() + (ehi - elo) / 4096
    assert 0 < fixed_tail < fixed_gaps[1] and fixed_gaps[0] < fixed_gaps[1]

    # In record 3|0, bound the same pair at every k>=1. Its log term
    # is negative and its defect term positive; both shrink in magnitude.
    ylo, hlo, elo = ray_parameters(504000, sigma)
    yhi, hhi, ehi = ray_parameters(274488, sigma)
    assert ylo > yhi and hlo > hhi and ehi > elo
    assert hlo - hhi + C * ((yhi + H) / (ylo + H)).log() > 0
    assert hlo - hhi + (ehi - elo) / 64 < adaptive_gap
    verify_sequential_memory(labels, sigma, readings, raw_gaps, adaptive_gap)

    delta = arb(1) / 1024
    record, low, high = fixed_witnesses[0]
    left = readings(low)[0] - delta
    right = readings(high)[0] + delta
    assert left < right and fixed_gaps[1] > 2 * delta
    parents = {SIZE + 64 * record + i for i in range(64)}
    parents.update(SIZE + 64**2 * i + record for i in range(64))
    for q in parents - {low, high}:
        r = readings(q)[0]
        assert r + delta < left or r - delta > right
    assert (low - SIZE) // 64 == (high - SIZE) // 64 == record
    assert (low - SIZE) % 4096 != record and (high - SIZE) % 4096 != record
    tomography = run_path(str(Path(__file__).with_name("robin-erasure-tomography.py")))
    area = sum(tomography["geometry"]["effect"](tomography["vertices"](q))[0] for q in (low, high))
    extra_rate = area / (8 * arb.pi())
    assert arb("5.75382433e-7") < extra_rate < arb("5.75382435e-7")
    print("Worst extra-query probability per full-sphere preparation at error 1/1024:", extra_rate)
    print("Addresses low / high / between:", 71, 221888, 40185)
    print("Mixed records / record-pairs / distinct pairs:", sum(strategy.values()),
          pair_count, len(distinct_pairs))
    print("Best k=0 / k=1 records:", strategy[0], strategy[1])
    for description, gap in zip(("original", "fixed optimum", "record-dependent and all queries"),
                                (*fixed_gaps, adaptive_gap)):
        print(description, "gap =", gap, "noise-radius supremum =", gap / 2)


if __name__ == "__main__":
    certify()
