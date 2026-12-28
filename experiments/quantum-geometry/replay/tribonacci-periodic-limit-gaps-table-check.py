#!/usr/bin/env python3
"""Every row of a table written by tribonacci_periodic_limit_gaps_chat_bounds.py, recomputed in a different arithmetic
(note tribonacci-periodic-limit-gaps.md, Section 4).

A row is  a, b, nu, lower, upper, level  (tab separated).  The program checks that the table lists exactly the labels with
0 <= a <= R, |b| <= R (b >= 1 when a = 0; (-a,-b) has the same |c|), and that for each of them the enclosure [lo, hi] computed by the
second reader's module tribonacci_periodic_limit_gaps_second_reader_chat.py (integers, no ball arithmetic) satisfies
0 < lower <= lo and hi <= upper as exact rational numbers.  Hence the true |c(nu)| lies between the two printed decimals.
nu is printed rounded; it is checked to one unit in its twelfth decimal.

usage: tribonacci-periodic-limit-gaps-table-check.py R TABLE      reads TABLE, writes no file; about 3 ms per row"""
import sys
import time
from fractions import Fraction as Q

sys.dont_write_bytecode = True
from tribonacci_periodic_limit_gaps_second_reader_chat import chat
from tribonacci_periodic_limit_gaps_second_reader_fx import ONE

R, t0 = int(sys.argv[1]), time.time()
want = {(a, b) for a in range(R + 1) for b in range(-R, R + 1) if a > 0 or b > 0}
seen, bad, slack = set(), 0, None
with open(sys.argv[2]) as f:
    assert f.readline().split() == ["a", "b", "nu", "lower", "upper", "level"]
    for line in f:
        a, b, nu, lower, upper, _ = line.split("\t")
        key = (int(a), int(b))
        assert key not in seen
        seen.add(key)
        n, lo, hi, _ = chat(*key)
        lower, upper = Q(lower), Q(upper)
        ok = 0 < lower <= Q(lo, ONE) and Q(hi, ONE) <= upper and abs(Q(nu) - Q(n, ONE)) <= Q(1, 10**12)
        if not ok:
            bad += 1
            print("BAD", line.rstrip())
        w = (upper - lower) / lower
        slack = w if slack is None or w > slack else slack
print(f"{len(seen)} rows, the {len(want)} expected labels: {'yes' if seen == want else 'NO'}; rows whose printed interval misses the value: {bad}")
print(f"largest relative width of a printed interval {float(slack):.2e}; {time.time() - t0:.0f} s")
good = bad == 0 and seen == want
print("RESULT: every printed interval contains |c(nu)|" if good else "RESULT: FAILED")
sys.exit(0 if good else 1)
