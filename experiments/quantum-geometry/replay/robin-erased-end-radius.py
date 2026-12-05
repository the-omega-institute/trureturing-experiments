"""Certify the noise radii for a three-frame Robin reading with either end erased.

Run with python-flint 0.9.0. The promise is ray minimum <= 1/2 or >= 2.
The arithmetic addresses include the sentinel 1.
"""

from array import array
from collections import Counter
from functools import cache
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
