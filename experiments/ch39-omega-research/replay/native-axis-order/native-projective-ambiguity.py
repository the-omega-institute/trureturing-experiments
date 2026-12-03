"""Exact native-gate overlap classes and six-prime word counts."""
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

mul = run_path(str(Path(__file__).with_name("even-depth-frame-harmonics.py")))["multiply"]
steps = [(1,*v) for v in product((-1,1),repeat=3)]
identity = (2,0,0,0)
units = [tuple(2*int(i==j) for i in range(4)) for j in range(4)] + steps
half = Fraction(1,2)


def projective(q):
    if next(x for x in q if x) < 0:
        return tuple(-x for x in q)
    return tuple(q)


def successor(g,s):
    scaled = mul(g,s)
    assert all(k%2==0 for k in scaled)
    return projective(tuple(k//2 for k in scaled))


def readings(l,r,x):
    conj = (r[0], *(-i for i in r[1:]))
    scale = sum(i*i for i in x)
    point = x
    values = [Fraction(1)]
    for _ in range(12):
        point = mul(mul(l,point),conj)
        scale *= 4
        values.append(Fraction(abs(sum(i*j for i,j in zip(x,point))),scale))
    return values


def verify():
    kinds = {}
    for left,right in product(units,repeat=2):
        for x in [(1,0,0,0),(0,1,0,0),(1,-1,2,0),(-2,-1,1,3),(1,0,-1,2)]:
            values = readings(left,right,x)
            a,b,c = values[1:4]
            assert values[0:7] == [1,a,b,c,b,a,1]
            assert values[:7] == values[6:13]
            family = ((b==1 and c==a) or (b==a and c==1) or
                      (b==half and c==0 and 4*a*a<=3))
            assert family
        a,b,c = readings(left,right,(1,0,0,0))[1:4]
        kinds[(left,right)] = c if a==b==half else None
    witness_half = (1,-1,1,1)
    assert kinds[(witness_half,steps[-1])] == 1
    assert kinds[((0,2,0,0),steps[-1])] == 0

    distribution = Counter({identity:1})
    for k in range(1,41):
        new = Counter()
        for s,count in distribution.items():
            for g in steps:
                new[successor(g,s)] += count
        distribution = new
        pk = (1+2*Fraction(-1,2)**k)/3
        assert all(Fraction(distribution[s],8**k)==(pk/4 if s not in steps else (1-pk)/8) for s in units)
        total = Counter()
        for pair,kind in kinds.items():
            if kind is not None:
                total[kind] += distribution[pair[0]]*distribution[pair[1]]
        assert Fraction(total[0],64**k) == 3*pk*(1-pk)/2
        assert Fraction(total[1],64**k) == (1-pk)/2
        if k==2:
            assert total == {0:1536, 1:1024}
    print("144 pairs, five initial vectors, 12 lags; exact branch counts through word depth 40")

if __name__ == "__main__":
    verify()
