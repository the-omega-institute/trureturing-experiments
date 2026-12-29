from itertools import product
from math import gcd
from functools import reduce
from sympy import Matrix
total = 0
for q,L in product(range(1,10),range(2,9)):
    cells = [(j,k,s) for j,k,s in product(range(q),range(L),(0,1))]
    labels = lambda j,k,s: ((j,k),(j,(k+1-s)%L), j if s else j-1 if j and k==0 else q-1)
    labels_of = {p:labels(*p) for p in cells}
    assert len(set(labels_of.values())) == len(cells)
    rows = [(t,a) for t in range(3) for a in sorted({v[t] for v in labels_of.values()})]
    A = Matrix([[int(labels_of[p][t]==a) for p in cells] for t,a in rows])
    g = [L**j if s else -L**j for j,k,s in cells]
    assert reduce(gcd,g) == 1 and A * Matrix(g) == Matrix.zeros(A.rows,1)
    assert len(A.nullspace()) == 1
    assert sum(max(x,0) for x in g) == L * sum(L**j for j in range(q))
    # Full coordinatewise flat-meet closure, obtained by meeting arbitrary original subsets.
    # Three coordinates: all closure points can be discovered by repeated pairwise means.
    F = set(labels_of.values())
    while True:
        N = F | {tuple(x if x==y else None for x,y in zip(a,b)) for a in F for b in labels_of.values()}
        if N == F: break
        F = N
    assert {v for v in F if None not in v} == set(labels_of.values())
    total += 1
print('rank-one, primitive degree, singleton triple uniqueness and exact meet-zero pass:', total, 'parameter pairs')
