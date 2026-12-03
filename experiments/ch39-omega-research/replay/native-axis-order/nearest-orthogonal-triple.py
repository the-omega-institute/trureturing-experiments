"""Exact tolerance law for repeated Hurwitz gates, with the ray chosen per gate."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

model = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))
mul = model["multiply"]
first = [(1, *v) for v in product((-1, 1), repeat=3)]
axes = {tuple(sign*2*int(i==j) for i in range(4)) for j in range(4) for sign in (-1, 1)}
halves = set(product((-1, 1), repeat=4))
units = axes | halves


def normalized_step(gate, state):
    product4 = mul(gate, state)
    assert all(q%2 == 0 for q in product4)
    result = tuple(q//2 for q in product4)
    assert result in units
    return result


def verify():
    outcomes = {}
    for x in units:
        outcomes[x] = tuple(normalized_step(g, x) for g in first)
        on_axis = sum(y in axes for y in outcomes[x])
        assert on_axis == (0 if x in axes else 4)
    # Absolute unit scalar types are 0, 1/2 and 1. For at least one axis
    # factor, either the endpoint or the two fixed scalar overlaps give the optimum.
    labels = [Fraction(0), Fraction(1,2), Fraction(1)]
    threshold = {}
    for a,b in product(labels, repeat=2):
        m, slope, c = a*b, 4*a*b, 1-2*(a*a+b*b)
        halfs = (a==labels[1]) + (b==labels[1])
        expected = 1 - Fraction(halfs,2)
        if a==1 or b==1:
            assert max(abs(m), abs(slope*m+c))==expected
        elif a==0 or b==0:
            assert c>=0 and c==expected
        else:
            assert c==0 and abs(m)**2 <= (1-a*a)*(1-b*b) and expected==0
        threshold[a,b] = expected
    distribution = Counter({(2,0,0,0):1})
    for depth in range(11):
        axis_count = sum(n for x,n in distribution.items() if x in axes)
        total = 8**depth
        axis_mass = (1+2*Fraction(-1,2)**depth)/3
        assert Fraction(axis_count,total)==axis_mass
        pair_counts = Counter()
        for x,n in distribution.items():
            for y,k in distribution.items():
                key=threshold[Fraction(abs(x[0]),2),Fraction(abs(y[0]),2)]
                pair_counts[key]+=n*k
        assert pair_counts[0]==(total-axis_count)**2
        assert pair_counts[Fraction(1,2)]==2*axis_count*(total-axis_count)
        assert pair_counts[1]==axis_count**2
        if depth==2:
            assert (pair_counts[0],pair_counts[Fraction(1,2)],pair_counts[1])==(1024,2048,1024)
        updated=Counter()
        for x,n in distribution.items():
            for dst in outcomes[x]:
                updated[dst]+=n
        distribution=updated
    print("Hurwitz transition rows",len(outcomes),"native steps",len(first))
    print("Depth-two counts for tolerance 0, 1/2, 1:",1024,2048,1024)
    print("All word counts verified through depth 10")


if __name__ == "__main__":
    verify()
