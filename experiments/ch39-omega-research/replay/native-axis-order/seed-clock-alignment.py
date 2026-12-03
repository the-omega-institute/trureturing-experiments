"""Check the seed-only obstruction and the shortest cumulative-endpoint calibrations."""
from collections import Counter
from fractions import Fraction
from itertools import accumulate, product
from operator import xor
from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parent
native = run_path(str(source / "time-decimation.py"))


def matches(xs, ys):
    shifts = {x ^ y for x, y in zip(xs, ys, strict=True)}
    return len(shifts) == 1


def levels(m):
    step = 3
    while step <= m:
        yield step
        step *= 2


def endpoint_counts(m):
    counts = Counter()
    for bits in product((0,1),repeat=2*m-2):
        axes = native["word"]((1,2),bits)
        coarse = native["grouped"](axes)
        assert matches(axes[:m],coarse) == (m==1)
        ends = matches(accumulate(axes[:m],xor),accumulate(coarse,xor))
        assert ends == (coarse[1:]==axes[1:m])
        if ends:
            assert all(any(bits[n-3] for n in range(step+1,2*step+1)) for step in levels(m))
            counts[sum(bits)] += 1
    return counts


def sparse_word(m):
    # At j=2 choose both continuations without returning.
    axes = [1,2,3,1][:2*m]
    for j in range(3,m+1):
        previous, current = axes[j-2:j]
        axes.extend((previous,previous^current))
    return tuple(axes)


def prob(counts,m,r):
    return sum(n*r**k*(1-r)**(2*m-2-k) for k,n in counts.items())


if __name__ == "__main__":
    for m in range(1,129):
        axes = sparse_word(m)
        assert all(a!=b for a,b in zip(axes,axes[1:]))
        assert native["grouped"](axes)[1:]==axes[1:m]
        returns = {n for n in range(3,2*m+1) if axes[n-1]==axes[n-3]}
        assert returns=={2*step for step in levels(m)}
    for m in range(1,10):
        counts=endpoint_counts(m)
        blocks=list(levels(m))
        assert min(counts)==len(blocks)
        for r in (Fraction(1,4),Fraction(1,8),Fraction(2,3)):
            mass=prob(counts,m,r)
            bound=Fraction(1)
            for size in blocks:
                bound*=1-(1-r)**size
            assert r**len(blocks)*(1-r)**(2*m-2-len(blocks))<=mass<=bound
            if m<=3:
                assert mass==(1,1-r,r*(1-r)**2)[m-1]
        print(m,min(counts),counts[min(counts)],prob(counts,m,Fraction(1,4)))
