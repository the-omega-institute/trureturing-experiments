#!/usr/bin/env python3
"""Exact angular and incidence controls for the finite-defect HIIP obstruction.
Angles are integer multiples of pi/16. The surrounding regular {5,4}
hyperbolic tiling, its topology, and the finite convex hull argument are
proved in the companion document, not inferred from this finite test.
"""
from itertools import combinations
from collections import Counter, defaultdict
from fractions import Fraction

def edge(a,b): return tuple(sorted((a,b)))
def edges(face): return [edge(a,b) for a,b in zip(face,face[1:]+face[:1])]

v='v'
w=[f'w{i}' for i in range(4)]
r=[f'r{i}' for i in range(4)]
a=[f'a{i}' for i in range(4)]
b=[f'b{i}' for i in range(4)]
base=[[v,w[i],a[i],b[i],w[(i+1)%4]] for i in range(4)]
cap=r[:]
modified=[[r[i],w[i],a[i],b[i],w[(i+1)%4],r[(i+1)%4]] for i in range(4)]
faces=[cap]+modified
old_edges={e for F in base for e in edges(F)}
new_edges={e for F in faces for e in edges(F)}
cut={edge(r[i],w[i]) for i in range(4)}
inner=set(edges(cap))
assert len(old_edges)==16 and len(new_edges)==20
assert len(cut)==len(inner)==4 and not (cut&inner)
assert len({x for e in cut for x in e})==8
shared=defaultdict(list)
for i,F in enumerate(faces):
    assert len(set(F))==len(F)
    for e in edges(F):shared[e].append(i)
assert max(map(len,shared.values()))==2
for i,j in combinations(range(len(faces)),2):
    assert len(set(edges(faces[i]))&set(edges(faces[j])))<=1
    if i and j:
        if (i-j)%4 in (1,3):
            assert len(set(edges(faces[i]))&set(edges(faces[j])))==1
            assert next(iter(set(edges(faces[i]))&set(edges(faces[j])))) in cut
        else:
            assert not (set(edges(faces[i]))&set(edges(faces[j])))
assert all(len(shared[e])==2 and 0 not in shared[e] for e in cut)
assert all(len(shared[e])==2 and 0 in shared[e] for e in inner)
# Outside edges of the local star are unchanged and completed by the
# original degree-four pentagon tessellation. Count how many outside
# incidences each surviving old vertex requires.
neighbors=defaultdict(set)
for u,vv in new_edges:
    neighbors[u].add(vv);neighbors[vv].add(u)
assert all(len(neighbors[x])==3 for x in r)
assert all(len(neighbors[x])==3 for x in w)
assert all(len(neighbors[x])==2 for x in a+b)
for rotation in range(4):
    angles={e:(12 if e in inner else 8) for e in new_edges}
    F=modified[rotation]
    cycle=edges(F)
    assert len(cycle)==6 and cycle[0] in cut and cycle[4] in cut
    delta={e:(-1 if i%2==0 else 1) for i,e in enumerate(cycle)}
    assert set(delta)&cut=={cycle[0],cycle[4]}
    assert set(delta)&inner=={cycle[5]}
    for e,d in delta.items():angles[e]+=d
    # Every vertex on the hexagon receives one +1 and one -1
    for x in F:
        assert sum(d for e,d in delta.items() if x in e)==0
    for x in r:
        assert sum(angles[edge(x,y)] for y in neighbors[x])==32
    for x in w+a+b:
        assert sum(angles[edge(x,y)] for y in neighbors[x])+8*(4-len(neighbors[x]))==32
    assert min(angles.values())==7 and max(angles.values())==13
    cap_sum=sum(angles[e] for e in edges(cap))
    assert cap_sum==49
    ordinary=[sum(angles[e] for e in edges(face)) for face in modified]
    assert all(s<=64-3 for s in ordinary) # required stronger bound c=pi/32
    cut_sum=sum(angles[e] for e in cut)
    assert cut_sum==30 and cut_sum<32
    # Every untouched ordinary pentagon had theta sum 40 units; even
    # an arbitrary +/-1 change on all five leaves sum at most45<45.5.
    assert Fraction(5*(8+1))<=Fraction(5-2)*16-Fraction(5,2)
    print('rotation',rotation,'cap',cap_sum,'hexagons',ordinary,
          'cut',cut_sum,'min/max',min(angles.values()),max(angles.values()))
print('4 rotations, 5 local face cycles, 20 edges; exact cut=15*pi/8, PASS')
