"""Minimum number of fair bits to preselect two count rules capped at 3008 exposures.

Run from the replay directory using python-flint 0.9.0 and
    python3 native-binary-decisions/shell_triangle_count_bits.py .
"""
from math import comb

import shell_triangle_fair_budget as bounds

calibration = bounds.certificate
MAX_EXPOSURES = 3008
TICKETS = 32


def conditional_readings():
    weighted_rates = []
    readings = []
    for tickets, length, count in [(29, 3008, 18), (3, 2978, 17)]:
        def likelihood(p):
            return p ** (length - count) * (1 - p) ** count

        grid = [likelihood(p) for p, _ in calibration.data]
        discrete = sum(prior * likelihood(p) for prior, p, _ in calibration.atoms)
        rate = comb(length, count) * (calibration.Fourier(grid, length) + discrete)
        assert rate > 0
        weighted_rates.append(tickets * rate)
        readings.append(calibration.read(length - count, count, True))
    total = sum(weighted_rates)
    for j, ((lo, hi), pair) in enumerate(zip(calibration.limits, zip(*readings))):
        value = sum(w * x for w, x in zip(weighted_rates, pair)) / total
        display = value.sqrt() if j < 3 else value
        print("reading", j, display.lower().str(24), display.upper().str(24), flush=True)
        assert lo < value < hi
    acceptance = total / 32
    print("acceptance", acceptance.lower().str(20), acceptance.upper().str(20), flush=True)


def ticket_range(first, second):
    """Tickets for the first arm consistent with all strict upper-bound tests."""
    low, high = 0, TICKETS
    for x, y in zip(first, second):
        # The mixed score times 32 is bounded above by (x-y)*m + 32*y.
        delta = x - y
        if delta > 0:
            low = max(low, (-TICKETS * y) // delta + 1)
        elif delta < 0:
            high = min(high, (TICKETS * y - 1) // (-delta))
        elif y <= 0:
            return range(0)
        if low > high:
            return range(0)
    return range(low, high + 1)


def check_all_partners(rows):
    while len(rows) > MAX_EXPOSURES + 1:
        rows = bounds.reduce_degree(rows)
    assert len(rows) == MAX_EXPOSURES + 1
    positive_counts = [k for k, row in enumerate(rows) if row[-1] > 0]
    assert positive_counts == [18]
    first = rows[18]
    candidates = []
    checked = 0
    while rows:
        n = len(rows) - 1
        if n < MAX_EXPOSURES:
            assert all(row[-1] <= 0 for row in rows)
        for k, partner in enumerate(rows):
            checked += 1
            candidates.extend((n, k, m) for m in ticket_range(first, partner))
        rows = bounds.reduce_degree(rows)
    assert checked == (MAX_EXPOSURES + 1) * (MAX_EXPOSURES + 2) // 2
    # A successful mixture needs at least one positive separating score.
    # Its unique possible first arm has 3008 trials and 18 destructive reports.
    assert candidates == [(2978, 17, 29)], candidates
    # Every probability obtainable with at most four fair bits has even numerator.
    assert candidates[0][2] % 2 == 1
    print("partner settings", checked, "feasible ticket assignment", candidates[0])


if __name__ == "__main__":
    conditional_readings()
    check_all_partners([bounds.base_scores(k) for k in range(bounds.BOUND + 1)])
