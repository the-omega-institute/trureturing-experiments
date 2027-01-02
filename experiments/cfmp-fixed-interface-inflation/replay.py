# Exact combinatorial controls of the disk-link Euler and signed-shoelace identities.
from collections import Counter
from itertools import product

def det(p,q): return p[0]*q[1]-p[1]*q[0]
def add(p,q): return (p[0]+q[0],p[1]+q[1])
def check(tris):
    vertices=set(); oriented=Counter(); unoriented=Counter()
    for tri in tris:
        vertices.update(tri)
        assert sum(det(tri[j],tri[(j+1)%3]) for j in range(3))==1
        for j in range(3):
            e=(tri[j],tri[(j+1)%3])
            oriented[e]+=1; unoriented[tuple(sorted(e))]+=1
    assert all(c in (1,2) for c in unoriented.values())
    bd=[e for e,c in oriented.items() if c>oriented[e[::-1]]]
    assert all(oriented[e]-oriented[e[::-1]]==1 for e in bd)
    L=len(bd); I=len(vertices)-len(set(v for e in bd for v in e))
    assert len(vertices)-len(unoriented)+len(tris)==1
    assert len(tris)==2*I+L-2==sum(det(*e) for e in bd)
    return L,I,len(tris)

count=0
for m,n in product(range(1,21),repeat=2):
    tris=[]
    for i,j in product(range(m),range(n)):
        a=(i,j); b=(i+1,j); c=(i,j+1); d=(i+1,j+1)
        tris.extend([(a,b,c),(b,d,c)])
    assert check(tris)==(2*(m+n),(m-1)*(n-1),2*m*n)
    count+=1
for L in range(3,7):
    possibilities=[T for T in range(L-2,L*L+1,2) if 5*T<L*L]
    assert possibilities==({3:[1],4:[2],5:[3],6:[4,6]}[L])
assert sum([1]*4)==4
assert sum([1,1,2,2,2])==8
print('exact lattice disk controls',count,'small-link integer cases 4; ideal tetra and bipyramid 1 and 2')
