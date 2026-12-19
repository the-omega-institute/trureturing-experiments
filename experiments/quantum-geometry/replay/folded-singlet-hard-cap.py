"""Exact Neyman–Pearson converse for the folded sparse-test classes."""

from fractions import Fraction as Q
from itertools import product
from math import comb, floor
from pathlib import Path
from runpy import run_path


def raw_laws():
    registered = run_path(str(Path(__file__).with_name("folded-singlet-herald-transport.py")))
    p = Q(16, 25)
    signal_rows = registered["check_fixed_sample_projection"](p)
    # Use the same survivals and coherences, except set Im(c_+) to zero.
    null_rows = registered["completed_quadrature_rows"](
        p, ((Q(1, 2), 1, (Q(4, 5), 0)), (1, 1, (Q(396, 625), -Q(1413, 2500))))
    )
    outcomes = (*product((1, -1), repeat=2), None)
    score = registered["sparse_projection_score"]
    assert registered["SPARSE_DESIGN"] == (1662, 132, 80)
    ratios = {1: Q(7, 5), -1: Q(3, 5), 0: Q(1)}
    reduced = [{t: Q(0) for t in (1, -1, 0)} for _ in (0, 1)]
    for basis, null, signal in zip(("X", "Y"), null_rows, signal_rows, strict=True):
        assert null[-1] == signal[-1] == Q(12, 25)
        joint_rows = tuple(tuple(mass / 2 for mass in row) for row in (null, signal))
        print(basis, "joint P0:", *joint_rows[0], "joint P1:", *joint_rows[1])
        for outcome, m0, m1 in zip(outcomes, *joint_rows, strict=True):
            t = score(basis, outcome)
            assert m0 > 0 and m1 / m0 == ratios[t]
            reduced[0][t] += m0
            reduced[1][t] += m1

    assert tuple(reduced[0].values()) == (Q(5, 100), Q(5, 100), Q(90, 100))
    assert tuple(reduced[1].values()) == (Q(7, 100), Q(3, 100), Q(90, 100))
    assert (p - Q(13, 25)) / Q(12, 25) == Q(1, 4)  # Heralded among erasures.


def sign_tails(k, first):
    """Sum C(k,a) times the null and signal sign weights for a >= first."""
    null_weight, signal_weight = 5**k, 7**k
    null_total = signal_total = 0
    for a in range(k, first - 1, -1):
        null_total += null_weight
        signal_total += signal_weight
        if a > first:
            # Descend via C(k,a-1)/C(k,a). Here a > 0, so 7 divides signal_weight.
            divisor = k - a + 1
            null_weight = null_weight * a // divisor
            signal_weight = (signal_weight // 7) * 3 * a // divisor
    return null_total, signal_total


def np_at_one_percent(n):
    """Fill size 1/100 by decreasing likelihood, using an exact [1,2) band."""
    fives, sevens, threes = ([base**k for k in range(n + 1)] for base in (5, 7, 3))
    above_null = above_signal = 0
    band = []
    for k in range(n + 1):
        # Conditional on k informative attempts, L(a) = 7^a*3^(k-a)/5^k.
        # Each step in a multiplies L by 7/3, so at most one a lies in [1,2).
        lo, hi = 0, k + 1
        while lo < hi:
            mid = (lo + hi) // 2
            if sevens[mid] * threes[k - mid] >= fives[k]:
                hi = mid
            else:
                lo = mid + 1
        if lo > k:
            continue
        arrival = comb(n, k) * 90**(n - k)
        likelihood_num = sevens[lo] * threes[k - lo]
        if likelihood_num < 2 * fives[k]:
            weight = arrival * comb(k, lo)
            band.append((likelihood_num * fives[n - k], lo, k - lo,
                         weight * fives[k], weight * likelihood_num))
            lo += 1
        tail0, tail1 = sign_tails(k, lo)
        above_null += arrival * tail0
        above_signal += arrival * tail1

    total = 100**n
    budget = total // 100
    assert above_null < budget
    for _, a, b, mass0, mass1 in sorted(band, reverse=True):
        if above_null + mass0 >= budget:
            coin = Q(budget - above_null, mass0)
            return (a, b), coin, (above_signal + coin * mass1) / total
        above_null += mass0
        above_signal += mass1
    raise AssertionError("The likelihood band did not exhaust the size budget.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    raw_laws()
    scale = 10**12
    for n, feasible in ((1281, False), (1282, True)):
        boundary, coin, power = np_at_one_percent(n)
        assert 0 < coin < 1
        lower = floor(power * scale)
        assert Q(lower, scale) < power < Q(lower + 1, scale)
        if feasible:
            assert Q(lower, scale) > Q(99, 100)
        else:
            assert Q(lower + 1, scale) < Q(99, 100)
        coin_lower = floor(coin * scale)
        assert Q(coin_lower, scale) < coin < Q(coin_lower + 1, scale)
        print(f"n={n}, boundary (a,b)={boundary}, "
              f"size=1/100, power in ({lower},{lower + 1})/{scale}, "
              f"boundary coin in ({coin_lower},{coin_lower + 1})/{scale}")
