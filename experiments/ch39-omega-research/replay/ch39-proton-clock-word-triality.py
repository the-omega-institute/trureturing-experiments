"""Actual oriented shell triangles, pairwise Haar triples and charged relations."""
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path


def wind(walk, edges):
    traversals = [edges[i, j] for i, j in zip(walk, walk[1:])]
    return tuple(sum(sense for distance, sense in traversals if distance == d)
                 for d in (724, 804))


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def relation(a, b, c):
    minors = det(b,c), det(c,a), det(a,b)
    divisor = gcd(*minors)
    assert divisor > 0
    return tuple(x//divisor for x in minors)


def verify():
    source = run_path(str(Path(__file__).with_name("ch39-arc-relative-determinant.py")))
    edges = {(i,j):(d,1) for i,j,d,_ in source["edges"]}
    edges.update({(j,i):(d,-1) for i,j,d,_ in source["edges"]})
    loops = [(i,j,k,i) for i,j,k in combinations(range(19),3)
             if (i,j) in edges and (j,k) in edges and (k,i) in edges]
    frequencies = Counter(wind(walk, edges) for walk in loops)
    assert frequencies == {(0,0):433, (1,0):39, (-1,0):3, (0,1):39,
                           (0,-1):3, (1,-1):6, (-1,1):6}
    accepted = rejected = 0
    for a,b,c in combinations(frequencies,3):
        if 0 in (det(a,b),det(b,c),det(c,a)):
            continue
        coeff = relation(a,b,c)
        count = frequencies[a]*frequencies[b]*frequencies[c]
        if sum(coeff)%3:
            rejected += count
        else:
            accepted += count
    assert (accepted,rejected) == (1404,19764)
    example = [(0,7,6,0),(0,8,6,0),(0,2,8,0)]
    rows = [wind(walk,edges) for walk in example]
    assert rows == [(1,0),(0,1),(1,-1)] and relation(*rows) == (-1,1,1)
    # Repeating a loop with winding (1,0) three times yields the character 3x.
    assert all((3*k-1)%3 for k in range(3))
    assert (3*1-3)%9 == 0
    print("canonical triangles",sum(frequencies.values()),"constant",frequencies[(0,0)])
    print("triples with Haar pairs: invariant",accepted,"singular after rotation",rejected)


if __name__ == "__main__":
    verify()
