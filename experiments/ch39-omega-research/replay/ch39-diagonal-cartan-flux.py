"""对四种实际色型精确枚举双球面 Cartan 通量的面积比与正负三指标。"""
from fractions import Fraction
from itertools import combinations, pairwise, product
from math import ceil, floor, isqrt

profiles = ((-2,-2,4), (-9,4,5), (-8,4,4), (-6,1,5))


def index(row, first):
    return sum(m*(r-m) for r,m in zip(row, first, strict=True))


def ground(row, t):
    targets = [t*r for r in row]
    ranges = [range(floor(x), ceil(x)+1) for x in targets]
    candidates = {m: sum((x-a)**2 for x,a in zip(m, targets, strict=True))
                  for m in product(*ranges) if sum(m) == 0}
    best = min(candidates.values())
    return {index(row,m) for m,value in candidates.items() if value == best}


def all_aspects(row):
    periods = {abs(r) for r in row} | {abs(a-b) for a,b in combinations(row, 2)}
    nodes = sorted({Fraction(i,k) for k in periods if k for i in range(k+1)})
    probes = set(nodes[1:-1]) | {(a+b)/2 for a,b in pairwise(nodes)}
    return sorted(set.union(*(ground(row,t) for t in probes)))


def at_index(row, target):
    size = sum(k*k for k in row) - 4*target
    if size < 0:
        return []
    radius = isqrt(size)
    solutions = []
    for p,q in product(range(-radius,radius+1),repeat=2):
        x = (p,q,-p-q)
        if sum(k*k for k in x) != size:
            continue
        if all((k-r)%2 == 0 for k,r in zip(x,row,strict=True)):
            m = tuple((k+r)//2 for k,r in zip(x,row,strict=True))
            assert sum(m) == 0 and index(row,m) == target
            solutions.append(m)
    return solutions


def verify():
    expected = (([0,4,6], (0,0)), ([0,12,21,27,30], (0,4)),
                ([0,10,18,22,24], (0,0)), ([0,9,14,15], (2,4)))
    for row, (allowed, counts) in zip(profiles, expected, strict=True):
        aspects = all_aspects(row)
        assert aspects == allowed and ground(row, Fraction(1,2)) == {allowed[-1]}
        print("色型、等面积及全部正面积比下的最低作用指标", row, ground(row,Fraction(1,2)), aspects)
        for target, count in zip((3,-3), counts, strict=True):
            choices = at_index(row,target)
            assert len(choices) == count
            print("目标、达到数、首例",target,len(choices),choices[:1])


if __name__ == "__main__":
    verify()
