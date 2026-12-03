"""Real-valued exposure resonances and simultaneous axis and scalar error."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

classifier = runpy.run_path(str(Path(__file__).with_name("prime-weighted-taiji-route-classifier.py")))


def logs(primes):
    with localcontext() as ctx:
        ctx.prec = 70
        result = []
        for p in primes:
            value = Decimal(p).ln()
            result.append((Fraction(value.next_minus()), Fraction(value.next_plus())))
        return result


def linear_form(coefficients, intervals):
    low = sum(c * pair[0 if c >= 0 else 1] for c, pair in zip(coefficients, intervals))
    high = sum(c * pair[1 if c >= 0 else 0] for c, pair in zip(coefficients, intervals))
    return low, high


def axes(q):
    qbar = (q[0], *(-t for t in q[1:]))
    mul = classifier["hamilton"]
    norm = sum(x*x for x in q)
    entries = [t for e in ((0,1,0,0),(0,0,1,0)) for t in mul(mul(q,e),qbar)[1:]]
    assert all(t % norm == 0 for t in entries)
    return tuple(t // norm for t in entries)


def squared_distance(u,v):
    return sum((x-y)**2 for x,y in zip(u,v))


def resonances(regs, gates, first, last):
    pairs = classifier["aliases"](gates)
    active = [(i,p) for i,p in enumerate(regs) if 2 < p <= first]
    primes = [p for i,p in active]
    intervals = logs(primes)
    masks = Counter()
    for g,h in pairs:
        mask = tuple((h[i]-g[i])//2 for i,p in active)
        leading = next(n for n in mask if n)
        masks[tuple(leading * n for n in mask)] += 1
    roots = []
    for mask,count in masks.items():
        b = linear_form(mask, intervals)
        a = linear_form([Fraction(v,p) for v,p in zip(mask,primes)],intervals)
        assert a[0]*a[1] > 0
        if sum(bool(c) for c in mask) == 1:
            # For a single sign there is no cancellation before or after its prime.
            root = next(p for p,c in zip(primes,mask) if c)
            assert root <= first
            continue
        candidates = [u/v for u,v in product(b,a)]
        lo,hi = min(candidates),max(candidates)
        if hi < first or lo > last:
            continue
        assert first < lo <= hi < last
        roots.append((lo,hi,mask,count))
    roots.sort()
    assert all(a[1]<b[0] for a,b in zip(roots,roots[1:]))
    return roots


def scan(regs, gates, first, last):
    represented = [[axes(classifier["ray"](g,route)) for g in gates]
                   for route in (classifier["OUTER"],classifier["S_ARC"])]
    outer,s_arc = represented
    assert {squared_distance(u,v) for u,v in product(outer,s_arc)} == {0,4,8}
    assert min(squared_distance(u,v) for u,v in zip(outer,s_arc)) == 4
    return resonances(regs,gates,first,last)


def main():
    all_gates = list(product((-1,1),repeat=6))
    original = [g for g in all_gates if g[0]==1]
    assert not scan(classifier["REGISTERS"],original,7,11)
    roots = scan(classifier["EXTENDED"],all_gates,13,17)
    expected = [
        ("13.7983637775","13.7983637777",(1,-1,-1,1,1),1),
        ("14.2687251188","14.2687251190",(0,1,-1,-1,-1),2),
        ("14.7547125723","14.7547125725",(1,-1,0,-1,-1),2),
        ("15.7066261770","15.7066261772",(0,1,-1,-1,0),4),
        ("16.7481688251","16.7481688253",(1,-1,0,-1,0),2),
    ]
    assert len(roots)==len(expected)
    for (lo,hi,mask,count),(left,right,pattern,number) in zip(roots,expected):
        assert Fraction(left)<lo<=hi<Fraction(right)
        assert mask==pattern and count==number
        print(left,right,mask,count)
    print("Squared six-axis-coordinate distances in both protocols: 0, 4, 8.")


if __name__ == "__main__":
    main()
