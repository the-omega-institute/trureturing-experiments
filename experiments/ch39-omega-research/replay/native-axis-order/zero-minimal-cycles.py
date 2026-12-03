# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify shortest successful three-cycle intervals for the prime-2 phase."""
from bisect import bisect_right
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parent


def minimal_paths(m):
    if m < 4:
        raise ValueError("at least four ticks are required")
    d = (m // 4).bit_length()
    level = [(4,)]
    for _ in range(d):
        level = [path + (child,) for path in level
                 for child in (2*path[-1]-3, 2*path[-1])]
    return [path for path in level if path[-1] > m]


def interval(path, m, rate):
    """Keep the first fraction of a cell for a return, in local frame coordinates."""
    left, width = Fraction(0), Fraction(1)
    for gate in range(3, 2*m+1):
        lower_width = width * rate
        if gate in path:
            width = lower_width
        else:
            left += lower_width
            width -= lower_width
    return left, left + width


def cells(m, rate):
    paths = minimal_paths(m)
    local = [interval(set(path), m, rate) for path in paths]
    intervals = sorted(((frame+a)/6, (frame+b)/6) for a,b in local for frame in range(6))
    assert intervals[0][0] > 0 and intervals[-1][1] < 1
    assert all(a[1]<b[0] for a,b in zip(intervals,intervals[1:]))
    k = len(paths[0])
    expected = rate**k * (1-rate)**(2*m-2-k) / 6
    assert all(b-a==expected for a,b in intervals)
    return intervals


def certified_counts(intervals, bins, denominator):
    starts = [a for a,_ in intervals]
    hits = [0]*len(starts)
    for cell in bins:
        lo,hi = Fraction(cell,denominator),Fraction(cell+1,denominator)
        i=bisect_right(starts,lo)-1
        if i>=0 and lo<intervals[i][1]:
            assert hi<=intervals[i][1], "phase bin crosses the end of a shortest cylinder"
            hits[i]+=1
        elif i+1<len(starts):
            assert hi<=starts[i+1], "phase bin crosses the start of a shortest cylinder"
    return sum(hits),sum(n>0 for n in hits)


def verify_words():
    native = run_path(str(source/"time-decimation.py"))
    align = run_path(str(source/"pathwise-discrepancy.py"))["alignment"]
    for m in range(4,9):
        support = {tuple(path) for path in minimal_paths(m)}
        k = (m//4).bit_length()+1
        found=set()
        for bits in product((0,1),repeat=2*m-2):
            if sum(bits)>k:
                continue
            permutation=align(native["word"]((1,2),bits))
            if permutation and all(axis!=value for axis,value in enumerate(permutation,1)):
                found.add(tuple(gate for gate,back in enumerate(bits,3) if back))
        assert found==support


if __name__=="__main__":
    verify_words()
    seed_bins=run_path(str(source/"phase-word-horizon.py"))["seed_bins"]
    depth=40
    discrepancy,bins=seed_bins(384,depth)
    print("Circular discrepancy",discrepancy.str(20))
    for m in (4,6,8,12,16,32,64):
        for rate in (Fraction(1,4),Fraction(1,8),Fraction(1,16)):
            family=cells(m,rate)
            hits,occupied=certified_counts(family,bins,6*4**depth)
            print(m,rate,len(family),hits,occupied)
