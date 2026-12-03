# /// script
# requires-python = ">=3.12"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Optimize one common additive offset for nested native histories of actual positive zeta zeros."""
from bisect import bisect_right
from fractions import Fraction
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path


def partition(depth, scale):
    denom = 6 * 4**depth
    assert scale % denom == 0
    widths = [scale // denom * 3**(depth-word.bit_count())
              for _ in range(6) for word in range(2**depth)]
    boundaries = [0, *accumulate(widths)]
    assert boundaries[-1] == scale
    return widths, boundaries[:-1]


class OffsetSweep:
    def __init__(self, bins, fine, depths):
        self.depths = tuple(depths)
        self.scale = 6 * 4**max(depths)
        self.fine = fine
        self.count = len(bins)
        self.denominator = self.count * self.scale
        self.seed_bins = tuple(bins)
        self.levels = [partition(depth, self.scale) for depth in depths]
        self.crossings = {}
        for level, (widths, boundaries) in enumerate(self.levels):
            for j, bound in enumerate(boundaries):
                self.crossings.setdefault(bound, []).append((level, (j - 1) % len(widths), j))
        # Each integer m certifies x in [m/(S*f),(m+1)/(S*f)).
        # A crossing at b/S - x lies in a width-one bracket in the fine units.
        remainders = sorted(m % fine for m in bins)
        assert remainders[0] > 0 and remainders[-1] < fine-1
        assert all(b-a >= 2 for a,b in pairwise(remainders))
        period = self.scale * fine
        self.events = sorted(((b*fine-m-1) % period, b)
                             for m in bins for b in self.crossings)
        assert self.events[0][0] > 0 and self.events[-1][0]+1 < period
        assert all(a[0]+1 < b[0] for a,b in pairwise(self.events))

    def counts_at(self, offset):
        counts = [[0]*len(w) for w, _ in self.levels]
        period = self.scale * self.fine
        for m in self.seed_bins:
            u = ((m + offset) % period) // self.fine
            for out, (_, starts) in zip(counts, self.levels):
                out[bisect_right(starts, u)-1] += 1
        return counts

    def deficits(self, counts):
        return tuple(sum(max(0, self.count*w-self.scale*n) for w,n in zip(widths, row))
                     for (widths, _),row in zip(self.levels, counts))

    def sweep(self):
        counts = self.counts_at(0)
        initial = self.deficits(counts)
        scores = list(initial)
        yield 0, initial
        for lower, b in self.events:
            for level, old, new in self.crossings[b]:
                widths = self.levels[level][0]
                for index, change in ((old, -1), (new, 1)):
                    row=counts[level]
                    before = self.count*widths[index] - self.scale*row[index]
                    row[index] += change
                    assert row[index] >= 0
                    scores[level] += max(0, before - self.scale*change) - max(0, before)
            yield lower+1, tuple(scores)
        assert tuple(scores) == initial and counts == self.counts_at(0)


def optimize(model):
    first = model.deficits(model.counts_at(0))
    mins = list(first)
    maxs = list(first)
    witnesses = [0] * len(mins)
    for angle, scores in model.sweep():
        for j, s in enumerate(scores):
            if s < mins[j]:
                mins[j],witnesses[j] = s,angle
            maxs[j] = max(maxs[j],s)
    best = model.denominator + 1
    for angle,scores in model.sweep():
        regret = max(score-low for score,low in zip(scores,mins))
        if regret < best:
            best, compromise, joint_scores = regret, angle, scores
    for j, a in enumerate(witnesses):
        assert model.deficits(model.counts_at(a))[j] == mins[j]
    assert model.deficits(model.counts_at(compromise)) == joint_scores
    return mins,maxs,best,compromise,joint_scores


if __name__ == "__main__":
    depth, isolation_depth = 6, 36
    parent = run_path(str(Path(__file__).with_name("phase-word-horizon.py")))
    _, phases = parent["seed_bins"](384, isolation_depth)
    model = OffsetSweep(phases, 4**(isolation_depth-depth), (0,2,4,6))
    mins,maxs,best,angle,scores = optimize(model)
    print("Certified distinct boundary crossings:",len(model.events))
    witness = Fraction(995,8192)
    offset_units = witness * model.scale * model.fine
    assert offset_units.denominator == 1
    certified_scores = model.deficits(model.counts_at(offset_units.numerator))
    assert max(x-y for x,y in zip(certified_scores,mins)) == best

    excesses = [Fraction(score-low,model.denominator) for score,low in zip(certified_scores,mins)]
    assert excesses[2] == Fraction(23,1536) and excesses[3] == Fraction(61,4096)

    def q(integer_score):
        return Fraction(integer_score, model.denominator)
    print("depth  minimum  maximum  common-offset error")
    for k,low,high,value in zip(model.depths,mins,maxs,certified_scores):
        print(k,q(low),q(high),q(value))
    print("Minimum worst additive regret:",q(best))
    print("Certified common offset:",witness)
