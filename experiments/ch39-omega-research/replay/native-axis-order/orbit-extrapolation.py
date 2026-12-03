"""Exact rational checks of sharp signed orbit extrapolation and one projected separation."""
from fractions import Fraction
from itertools import combinations
from math import prod
from flint import arb, ctx


def chebyshev(n, x):
    if n == 0:
        return 1
    previous, current = 1, x
    for _ in range(1, n):
        previous, current = current, 2*x*current - previous
    return current


def factor(n):
    return Fraction(n*n*(n*n-1)*(n*n-4),360)


def difference(n, nodes, weights):
    return sum(w*chebyshev(n,x) for x,w in zip(nodes,weights))


def compare_nodes(nodes):
    raw = [1/prod(x-y for y in nodes if x!=y) for x in nodes]
    positive = sum(w for w in raw if w>0)
    weights = [w/positive for w in raw]
    assert sum(weights) == 0 and sum(w for w in weights if w>0) == 1
    assert difference(1,nodes,weights) == difference(2,nodes,weights) == 0
    third = abs(difference(3,nodes,weights))
    assert third > 0
    for n in range(3,19):
        assert abs(difference(n,nodes,weights)) <= third*factor(n)


if __name__ == "__main__":
    grid = [Fraction(i,4) for i in range(-4,5)]
    sets = list(combinations(grid,4))
    for nodes in sets:
        compare_nodes(nodes)
    for n in (3,4,5,7,10,16):
        for m in (4,16,64,256):
            delta = Fraction(1,m)
            nodes = [1-j*delta for j in range(4)]
            weights = [Fraction(i,4) for i in (1,-3,3,-1)]
            assert difference(3,nodes,weights) == 6*delta**3
            ratio = difference(n,nodes,weights) / (6*delta**3)
            assert abs(ratio) <= factor(n)
    ctx.prec = 192
    n = 128
    delta = arb.pi()**2/(2*n*n)
    values = [chebyshev(n,arb(1)), *[(n*(1-j*delta).acos()).cos() for j in (1,2,3)]]
    left, right = (values[0]+3*values[2])/4, (3*values[1]+values[3])/4
    assert abs(abs(left)-abs(right)) > arb(1)/4
    limit_left = (1+3*(arb.pi()*arb(2).sqrt()).cos())/4
    limit_right = (-3+(arb.pi()*arb(3).sqrt()).cos())/4
    assert abs(abs(limit_left)-abs(limit_right)) > arb(1)/4
    print(len(sets),"four-node sets and 16 horizons, all exact bounds passed")
    print("absolute reading gap at lag 128 and in the limit",
          abs(abs(left)-abs(right)),abs(abs(limit_left)-abs(limit_right)))
