from fractions import Fraction as Q
from itertools import combinations, permutations, product

V=set(range(4))
E=list(combinations(range(4),2))
triangles=[V-{i} for i in V]
pairs=triples=quad=0
for a,b in combinations(triangles,2):
    assert len(a&b)==2
    assert len([e for e in E if set(e)<=a&b])==1
    pairs+=1
for a,b,c in combinations(triangles,3):
    assert len(a&b&c)==1
    triples+=1
assert not set.intersection(*triangles)
quad+=1
pagepairs=list(combinations(range(3),2))
for a,b in combinations(pagepairs,2):
    assert len(set(a)&set(b))==1
assert not set.intersection(*map(set,pagepairs))
loops=paths=panels=0
for degrees in product((6,7),repeat=6):
    angle=dict(zip(E,[Q(d-2,d) for d in degrees]))
    def A(i,j): return angle[tuple(sorted((i,j)))]
    for n in (3,4):
        for cyc in permutations(range(4),n):
            assert sum(A(cyc[i],cyc[(i+1)%n]) for i in range(n))>=2
            loops+=1
    for i in V:
        for a,b in combinations(V-{i},2):
            assert A(a,i)+A(i,b)>1
            paths+=1
    panels+=1
for z in range(2,102):
    r=Q(z+1,z-1)
    assert (r+1/r)/2==Q(z*z+1,z*z-1)
    assert 2*((r+1/r)/2-1)==Q(4,z*z-1)
print('PASS',dict(pairs=pairs,triples=triples,quad=quad,panels=panels,loops=loops,paths=paths,basmajian=100))
