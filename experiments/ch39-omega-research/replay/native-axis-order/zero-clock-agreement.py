# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Certify complete clock-agreement counts for one prime phase per positive ordinate."""
from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parent
phase_bins = run_path(str(source/"phase-word-horizon.py"))["seed_bins"]
pairs = run_path(str(source/"time-decimation.py"))["PAIRS"]
perms = tuple(permutations((1,2,3)))


def sample_bin(cell, width, denominator, ticks):
    pair, remainder = divmod(cell, width)
    axes = list(pairs[pair])
    lo,hi,scale = remainder,remainder+1,width
    available = perms
    no_return = True
    for j in range(1,ticks+1):
        while len(axes)<2*j:
            # Rescale the entire certified half-open phase bin into the chosen child.
            lo *= denominator
            hi *= denominator
            if hi<=scale:
                axis=axes[-2]
                no_return=False
            elif lo>=scale:
                axis=axes[-2]^axes[-1]
                lo-=scale
                hi-=scale
                scale*=denominator-1
            else:
                raise ArithmeticError("phase enclosure straddles a decision boundary")
            assert 0<=lo<hi<=scale
            axes.append(axis)
        c=axes[2*j-2]^axes[2*j-1]
        available=tuple(p for p in available if p[c-1]==axes[j-1])
        if not available:
            assert not no_return
            return
        assert j==1 or len(available)==1
        yield j,available,no_return


def summarize(bins, width, denominator):
    ticks=(denominator//2, denominator, 2*denominator, 3*denominator)
    data={j:Counter() for j in ticks}
    for cell in bins:
        for j,labels,no_return in sample_bin(cell,width,denominator,ticks[-1]):
            if j in data:
                data[j]["adaptive"]+=1
                data[j]["uninterrupted"]+=no_return
                data[j].update(labels)
    for j,counts in data.items():
        assert counts["adaptive"]==sum(counts[p] for p in perms)
        assert counts["adaptive"]>=counts["uninterrupted"]
        print(denominator,j,counts["uninterrupted"],counts["adaptive"],
              max(counts[p] for p in perms), tuple(counts[p] for p in perms))


if __name__=="__main__":
    depth=40
    discrepancy,bins=phase_bins(384,depth)
    assert len(bins)==384
    print("Prime 2 circular discrepancy",discrepancy.str(20))
    print("Axis permutations in lexical order",perms)
    for k in (4,16,64):
        summarize(bins,4**depth,k)
