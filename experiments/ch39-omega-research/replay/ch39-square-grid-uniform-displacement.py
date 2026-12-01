"""Recheck the frozen count grids using only the Python standard library."""

from base64 import b64decode
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, repeat
import json
from math import isqrt
from pathlib import Path
import re
from zlib import decompress

T = 32768
A = T // 2
Q = 2**20
STEPS = 16
ROWS = (3*T - A)*STEPS
REPORTS = (
    (
        "ch39-rational-prime-grid-height-block.md",
        "af62ef130a210ecfdef2fb753e341a4244dda6e5154cfbfa761bacc10a329484",
        "9ec3c6083932c448ec6b2ec336fce2f80faf9cdede1335852845406c52c8a606",
        "0f5400462e8074164cda669ed14789766413843ccf13eb8c0eefa653e24cc311",
    ),
    (
        "ch39-prime-square-count-grid.md",
        "826a7d4eb4c5c27a120f7afbcc7e4bb2bf84e93ed1d318a47ccc5e0151e6a356",
        "92cc0a44532a1eb81858a104556442698b87290b37623f42b8da7aae658a3539",
        "8e359a6d38872e26c39fa327d7f18777dbf1a56050366cf6cb5a715193c02dfc",
    ),
)
FIFTH_FIRST, FIFTH_LAST = 76153, 77152
FIFTH_HEIGHT_HASHES = (
    "c254e6b084345005048f4565e48d25fdb600204fe3ea84c13928585e7a611fac",
    "b8e747356ce41bb2ecd2c18ea178093aa6cd04f7ef22bd4608008128cf980163",
)


def log_bounds(value):
    ratio = (Fraction(value) - 1) / (Fraction(value) + 1)
    lower = 2 * sum(ratio**(2*k + 1) / (2*k + 1) for k in range(16))
    upper = lower + 2*ratio**33 / (33*(1 - ratio**2))
    return lower, upper


def rational_constants():
    # pi < 22/7 follows from the positive integral in the proof.
    log2 = log_bounds(2)
    theta = (11*log2[0] + log_bounds(Fraction(14, 11))[0])/2
    theta -= Fraction(3, 16*(A//2)**2)
    prime = sum(
        log_bounds(p)[1] / Fraction(isqrt(p*2**32), 2**16)
        for p in (2, 3, 5)
    )
    # All terms are bounded using y >= 8192.
    base_slope = Fraction(20887, 10000)
    square_slope = Fraction(17421, 10000)
    assert theta - prime > base_slope > 2
    assert theta - prime - log2[1]/2 > square_slope > 0

    # Upper sum for arccos(1-d/1734) on d in [244,804].
    angle = sum(Fraction(112, isqrt(d*(3468 - d))) for d in range(244, 804, 112))
    assert angle < Fraction(1, 2)
    return {
        "pi_times_derivative_strict_lower": [str(base_slope), str(square_slope)],
        "continuous_clamped_inverse_strict_upper": str(1/(4*base_slope)),
        "two_clock_angle_difference_upper": str(angle),
    }


def verify_rounding_edges():
    for n in (17905, 76290, 135460):
        half = Fraction(1, 2)
        k = Q*n - Q//2
        threshold = (k - half)/Q
        for delta, expected in ((-1, n-1), (0, n), (1, n)):
            value = threshold + Fraction(delta, 8*Q)
            fine_input = Q*value + half
            fine = fine_input.numerator // fine_input.denominator
            coarse = (fine + Q//2)//Q
            assert coarse == expected
            assert (coarse < n) == (value < threshold)


def load_column(report, report_hash, histogram_hash, count_hash):
    raw = Path(__file__).with_name(report).read_bytes()
    assert sha256(raw).hexdigest() == report_hash, report
    matches = re.findall(rb"^`{3}json\n(.*?)^`{3}$", raw, re.M | re.S)
    assert len(matches) == 1, report
    record = json.loads(matches[0])
    assert record.get("T", record.get("count_grid_T")) == T
    grid = record["grid"]
    histogram = decompress(b64decode(grid["histogram_u8_zlib_b64"], validate=True))
    assert sha256(histogram).hexdigest() == histogram_hash == grid["histogram_sha256"]
    low, high = grid["min_count"], grid["max_count"]
    assert (low, high) == (17905, 135459)
    assert len(histogram) == high-low+1 and histogram[0] and histogram[-1]
    assert sum(histogram) == ROWS

    counts = []
    stream = sha256()
    for count, frequency in enumerate(histogram, low):
        counts.extend(repeat(count, frequency))
        stream.update(f"{count}\n".encode("ascii") * frequency)
    assert stream.hexdigest() == count_hash == grid["integer_count_ascii_sha256"]
    return histogram, counts


def boundary_record(n, base_prefix, square_prefix):
    return [n, base_prefix, square_prefix,
            A*STEPS + base_prefix, A*STEPS + square_prefix]


def main():
    verify_rounding_edges()
    constants = rational_constants()
    (base_hist, base), (square_hist, square) = [load_column(*spec) for spec in REPORTS]
    low, high = base[0], base[-1]

    # Scan row pairs separately from the histogram prefix calculation.
    gain, loss = Counter(), Counter()
    for j, (old, new) in enumerate(zip(base, square, strict=True)):
        assert j < 2 or base[j-2] <= new
        assert j+2 >= ROWS or new <= base[j+2]
        assert abs(old-new) <= 1
        if new < old:
            gain[old] += 1
        elif old < new:
            loss[new] += 1

    distribution, fifth = Counter(), Counter()
    first, last = {}, {}
    height_hashes = [sha256(), sha256()]
    signed_rows = sha256()
    bounds = {}
    for n, k0, k1 in zip(range(low, high+2), accumulate(base_hist, initial=0),
                         accumulate(square_hist, initial=0), strict=True):
        assert (k0, k1) == (bisect_left(base, n), bisect_left(square, n))
        shift = k1-k0
        assert abs(shift) <= 2
        assert (gain[n], loss[n]) == (max(shift, 0), max(-shift, 0))
        record = boundary_record(n, k0, k1)
        if n in (low, low+1, high, high+1, 76290):
            bounds[n] = record
        if low < n <= high:
            assert 0 < k0 < ROWS and 0 < k1 < ROWS
            distribution[shift] += 1
            first.setdefault(shift, record)
            last[shift] = record
            signed_rows.update(f"{n}\t{k0}\t{k1}\t{shift}\n".encode("ascii"))
        if FIFTH_FIRST <= n <= FIFTH_LAST:
            fifth[shift] += 1
            for digest, tick in zip(height_hashes, record[3:], strict=True):
                digest.update((tick << 76).to_bytes(16, "big", signed=True))

    gains, losses = sum(gain.values()), sum(loss.values())
    fifth_gains = sum(gain[n] for n in range(FIFTH_FIRST, FIFTH_LAST+1))
    fifth_losses = sum(loss[n] for n in range(FIFTH_FIRST, FIFTH_LAST+1))
    assert tuple(h.hexdigest() for h in height_hashes) == FIFTH_HEIGHT_HASHES
    assert distribution == {-2: 455, -1: 32386, 0: 52031, 1: 32227, 2: 455}
    assert (gains, losses) == (33137, 33296)
    assert (fifth_gains, fifth_losses) == (276, 268)
    assert fifth == {-1: 268, 0: 461, 1: 266, 2: 5}
    assert sum(abs(d)*frequency for d, frequency in distribution.items()) == gains+losses
    assert sum(abs(d)*frequency for d, frequency in fifth.items()) == fifth_gains+fifth_losses
    assert bounds[low][1:3] == [0, 0]
    assert bounds[high+1][1:3] == [ROWS, ROWS]
    assert first[-2] == [17922, 210, 208, 262354, 262352]
    assert first[2] == [17965, 755, 757, 262899, 262901]

    result = {
        "rows_per_column": ROWS,
        "constants": constants,
        "count_range": [low, high],
        "non_saturated_range": [low+1, high],
        "non_saturated_count": sum(distribution.values()),
        "full_displacement_distribution": sorted(distribution.items()),
        "first_by_shift": [first[d] for d in sorted(first)],
        "last_by_shift": [last[d] for d in sorted(last)],
        "boundary_records": list(bounds.values()),
        "all_threshold_gain_loss_rows": [gains, losses],
        "fifth_threshold_gain_loss_rows": [fifth_gains, fifth_losses],
        "fifth_absolute_threshold_changes": fifth_gains + fifth_losses,
        "fifth_distinct_rows_crossing_thresholds": fifth_gains + fifth_losses,
        "fifth_distribution": sorted(fifth.items()),
        "fifth_height_i128be_sha256": FIFTH_HEIGHT_HASHES,
        "non_saturated_n_k0_k1_shift_tsv_sha256": signed_rows.hexdigest(),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
