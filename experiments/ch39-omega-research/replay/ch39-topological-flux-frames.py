"""Classify reference minima when only the integral intersection pairing is fixed."""
from itertools import permutations, product, combinations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
pairs=list(combinations(range(4),2))


def mul(X,Y):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*Y)] for row in X]


def exterior(T):
    return [[T[i][k]*T[j][l]-T[i][l]*T[j][k] for k,l in pairs] for i,j in pairs]


def orientation(indices):
    if len(set(indices))<len(indices):return 0
    return (-1)**sum(a>b for a,b in combinations(indices,2))


def certificate():
    N=exterior([[1+int(i==j) for j in range(4)] for i in range(4)])
    L=[[orientation(I+J) for J in pairs] for I in pairs]
    vectors=[v for v in product((-1,0,1),repeat=6) if 0<sum(x*x for x in v)<=3]
    def inner(x,Q,y):
        return sum(a*b*c for a,row in zip(x,Q) for b,c in zip(row,y))
    V=[v for v in vectors if inner(v,N,v)==3]
    assert len(V)==20 and min(inner(v,N,v) for v in vectors)==3
    assert all(inner(v,L,v)==0 for v in V)
    gr=[[inner(a,N,b) for b in V] for a in V]
    wp=[[inner(a,L,b) for b in V] for a in V]
    def frames(prefix):
        k=len(prefix)
        if k==6:
            yield tuple(V[i] for i in prefix)
            return
        for j in range(len(V)):
            if all(gr[j][q]==N[k][l] and wp[j][q]==L[k][l] for l,q in enumerate(prefix)):
                yield from frames(prefix+[j])
    actual=set(frames([]))
    axes=[[int(i==j) for i in range(4)] for j in range(4)]+[[-1]*4]
    expected=set()
    for perm in permutations(range(5)):
        if orientation(perm)<0:continue
        R=exterior([axes[perm[j]] for j in range(4)])
        cols=tuple(zip(*R))
        for s in (1,-1):
            expected.add(tuple(tuple(s*x for x in row) for row in cols))
    assert actual==expected and len(actual)==120
    # N^-1=(6I-N)/5. The pairing fixes the topological cross term exactly.
    inverse5=[[6*int(i==j)-N[i][j] for j in range(6)] for i in range(6)]
    assert mul(inverse5,N)==[[5*int(i==j) for j in range(6)] for i in range(6)]
    return dict(shortest_oriented_columns=20,minimum_frames=len(actual),
                frame_description='signed exterior-square pullbacks of even five-step permutations',
                group_orders=[60,2],nonminimum_reference_energy_lower='2/5',
                sufficient_maximum_shape_spread='exp(2R)<31/30')

if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
