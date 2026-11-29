"""只用原球半径和42条已标号短边长度，唯一恢复十九站三维 Gram 矩阵。"""
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb,acb,ctx

directory = Path(__file__).parent


def dot(x,y):
    return sum(u*v for u,v in zip(x,y,strict=True))


def cross(x,y):
    a,b,c = x
    d,e,f = y
    return b*f-c*e,c*d-a*f,a*e-b*d


def completions(radius2,graph,anchor):
    # The three vectors select a representative of their known Gram matrix.
    rows = dict(anchor)
    for i,x in rows.items():
        assert dot(x,x)==radius2
        for j,y in rows.items():
            if i!=j:
                assert dot(x,y)==graph[i][j]
    assert dot(rows[6],cross(rows[9],rows[14]))!=0
    remaining = set(range(len(graph)))-rows.keys()
    order = []
    while remaining:
        options = []
        for k in sorted(remaining):
            neighbors = sorted(set(graph[k])-remaining)
            pairs = [(i,j) for i,j in combinations(neighbors,2) if i in graph[j]]
            if pairs:
                options.append((len(neighbors),len(pairs),-k,pairs[0],neighbors))
        assert options
        _,_,minus_k,pair,neighbors = max(options)
        k = -minus_k
        remaining.remove(k)
        order.append((k,*pair,neighbors))

    counts = [0]*(len(order)+1)
    solutions = []

    def extend(depth):
        counts[depth] += 1
        if depth==len(order):
            solutions.append([[dot(rows[i],rows[j]) for j in range(len(graph))]
                              for i in range(len(graph))])
            return
        k,i,j,neighbors = order[depth]
        a,b,c = graph[i][j],graph[k][i],graph[k][j]
        den = radius2**2-a*a
        determinant = radius2**3+2*a*b*c-radius2*(a*a+b*b+c*c)
        height = isqrt(determinant)
        assert den>0 and height>0 and height*height==determinant
        x,y = rows[i],rows[j]
        axis = cross(x,y)
        for sign in (1,-1):
            z = tuple(Fraction(1,den)*((radius2*b-a*c)*u+(radius2*c-a*b)*v+sign*height*w)
                      for u,v,w in zip(x,y,axis,strict=True))
            assert dot(z,z)==radius2
            if all(dot(z,rows[t])==graph[k][t] for t in neighbors):
                rows[k]=z
                extend(depth+1)
                del rows[k]

    extend(0)
    return solutions,counts


def verify():
    voronoi = run_path(str(directory/"ch39-voronoi-shell-threshold.py"))
    geo = run_path(str(directory/"ch39-arc-relative-determinant.py"))
    ctx.prec = 256
    radius2 = geo["R"]
    sites = geo["sites"]
    graph = [dict() for _ in sites]
    for i,j,_ in voronoi["conductances"](17,sites):
        dist = sum((a-b)**2 for a,b in zip(sites[i],sites[j],strict=True))
        graph[i][j] = graph[j][i] = radius2-dist//2
        assert dist%2==0
    assert sum(map(len,graph))==84
    anchor = {6:(13,13,23),9:(7,17,23),14:(17,17,17)}
    solutions,counts = completions(radius2,graph,anchor)
    assert counts==[1,2,4,8,12,24,4,8,12,24,4,8,16,1,1,2,1]
    G, = solutions
    assert all(G[i][j]==dot(sites[i],sites[j]) for i,j in combinations(range(19),2))
    outer = [i for i,row in enumerate(graph) if len(row)==3]
    inner = [i for i,row in enumerate(graph) if len(row)==4]
    assert len(outer)==6 and len(inner)==3

    def arc(value):
        return (arb(value.numerator)/(value.denominator*radius2)).acos()

    pairs = []
    for i in outer:
        ordered = sorted((G[i][j] for j in inner),reverse=True)
        assert [2*(radius2-x) for x in ordered]==[244,724,804]
        nearest,middle,farthest = map(arc,ordered)
        pairs.append((middle-nearest,farthest-nearest))
    for n in (1,19,35,11430,11431,11432,964890,27804036):
        height = acb.zeta_zero(n).imag
        ref = geo["phases"](height)
        for a,b in pairs:
            assert acb(0,height*a).exp().overlaps(ref[724])
            assert acb(0,height*b).exp().overlaps(ref[804])
    print("短边、全部三维标号 Gram 完成、外内距离平方、实际零点数",42,len(solutions),[244,724,804],8)


if __name__=="__main__":
    verify()
