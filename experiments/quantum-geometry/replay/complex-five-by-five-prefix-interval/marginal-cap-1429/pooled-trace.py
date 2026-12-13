"""Replay the pooled-trace inequalities using exact rational arithmetic."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


def check_pooled_trace():
    directory = Path(__file__).resolve().parent
    expected_extension = "8c539e8895624fd597f7ce13c81bb632245f118b4d5e340745a4c1166da36798"
    assert sha256((directory / "wide-tail-extension.py").read_bytes()).hexdigest() == expected_extension

    mass, pooled = Q(1429, 100), Q(4013, 250)
    y_lo, y_hi = Q(147, 500), Q(153, 500)
    z_lo, z_hi = Q(11, 200), Q(13, 200)
    trace_lo = mass / 5 - y_hi + z_lo
    trace_hi = mass / 5 - y_lo + z_hi
    assert (trace_lo, trace_hi) == (Q(2607, 1000), Q(2629, 1000))

    deficit = 6 * mass / 5 - pooled
    assert deficit > 0
    reserve = Q(25, 24) * (Q(71, 125)**2 + y_hi**2) - Q(25, 72) * deficit**2
    beta = Q(355, 9936)
    head, small_tail, split_tail = Q(97, 100), Q(3, 80), Q(1, 4)
    assert 0 <= trace_lo - 1 - head <= trace_hi - 1 - head <= head <= 1
    assert 1 + 2 * head - trace_hi > 0
    assert 0 < small_tail < split_tail < (trace_lo - 2) / 2

    head_bound = 2 * (1 - head) * (2 + head - trace_hi)
    middle_tail_bound = 2 * small_tail * (trace_lo - 2 - small_tail)
    large_tail_bound = split_tail**2
    assert min(head_bound, middle_tail_bound, large_tail_bound) > reserve

    a0 = head**2 * (trace_lo - 2)
    a1 = head**2 + 1 + 2 * (trace_hi - 2 * head)
    g0 = mass + trace_lo - pooled
    assert a0 - a1 * small_tail > 0
    assert g0 - 2 * small_tail > 0
    slope = 2 * (trace_lo - 2 - small_tail) - beta * (2 * a0 + a1 * g0)
    assert slope > 0
    assert beta * a0 * g0 - reserve > Q(7, 10000)

    rank_three = (1, 1, trace_lo - 2, 0, 0)
    assert sum(rank_three) == trace_lo
    assert trace_lo**2 - sum(square**2 for square in rank_three) - 4 * trace_lo + 6 == 0
    profile = (pooled / 6,) * 3 + ((2 * mass - pooled) / 4,) * 2
    assert sum(profile) == mass
    physical_spread = sum((entry - mass / 5)**2 for entry in profile)
    assert 2 * physical_spread == Q(5, 12) * deficit**2
    assert physical_spread >= Q(5, 4) * y_hi**2
    assert reserve > 0


if __name__ == "__main__":
    check_pooled_trace()
    print("Exact pooled physical marginal trace certificate verified.")
