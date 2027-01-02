#!/usr/bin/env python3
"""Exact controlled-Fourier rank-six five-outcome graph exhaustion."""
from collections import Counter
from itertools import permutations, combinations
from math import comb

N = 5
profiles = [(0,) + p for p in permutations(range(1,N))]
assert len(profiles) == len(set(profiles)) == 24
pairs = [(a,b) for a in range(N) for b in range(N) if a!=b]
assert len(pairs)==20
def transport(f,g):
    inv = {v:i for i,v in enumerate(f)}
    return {(a,t):(inv[(f[a]+g[a]-g[t]) % N],a) for a,t in pairs}
def cycles(T):
    assert set(T)==set(T.values())==set(pairs)
    remaining=set(T)
    result=[]
    while remaining:
        start=min(remaining)
        p=start
        cycle=[]
        while p in remaining:
            remaining.remove(p)
            cycle.append(p)
            p=T[p]
        assert p==start
        result.append(tuple(cycle))
    assert sum(map(len,result))==20
    return result
def parity(p):
    return sum(p[a]>p[b] for a,b in combinations(range(len(p)),2)) % 2

maps={}
even={}
sparse={}
types=Counter()
for j,f in enumerate(profiles):
    for k,g in enumerate(profiles):
        T=transport(f,g)
        maps[j,k]=T
        C=cycles(T)
        if j==k:
            assert sorted(map(len,C))==[5]*4
        E=[c for c in C if len(c)%2==0]
        typ=tuple(sorted(map(len,E)))
        even[j,k]=typ
        if j<k:
            types[typ]+=1
        if typ==(2,2):
            support=set()
            swaps=[]
            for cycle in E:
                (a,b),(c,d)=cycle
                assert (c,d)==(b,a)
                support.update((a,b))
                swaps.append((a,b))
            assert len(support)==4
            m,=set(range(N))-support
            sparse[j,k]=m
            p=list(range(N+1))
            for a,b in swaps+[(m,N)]:
                p[a],p[b]=p[b],p[a]
            assert sorted(p)==list(range(N+1))
            assert all(p[p[i]]==i and p[i]!=i for i in range(N+1))
            assert parity(p)==1
assert len(maps)==576
assert types==Counter({(2,2):120,(2,2,2,4,4):120,
                       (4,4,4,4,4):24,(2,)*10:12})
assert len(sparse)==240
# Verify literal reverse-transport conjugacy: T_kj(reverse(T_jk(p)))=reverse(p).
for j,k in maps:
    for p,q in maps[j,k].items():
        assert maps[k,j][q[::-1]]==p[::-1]
    assert even[j,k]==even[k,j]
    assert sparse.get((j,k))==sparse.get((k,j))

sets=pass_labels=0
triangles=Counter()
for J in combinations(range(24),6):
    sets+=1
    if any(len(labels)!=len(set(labels))
           for j in J
           for labels in [[sparse[j,k] for k in J if (j,k) in sparse]]):
        continue
    pass_labels+=1
    count=sum(all((j,k) in sparse for j,k in combinations(Q,2))
              for Q in combinations(J,3))
    triangles[count]+=1
    assert count>0
assert sets==comb(24,6)==134596
assert pass_labels==62016
assert triangles==Counter({2:25600,4:31680,10:4608,20:128})

# Independent mask-based graph check; collisions at a given vertex/label
# are equivalent to containing at least one forbidden triple.
bad_triples=set()
triangle_triples=set()
for Q in combinations(range(24),3):
    if any((j,k) in sparse and (j,l) in sparse and
           sparse[j,k]==sparse[j,l]
           for j,k,l in [(Q[0],Q[1],Q[2]),(Q[1],Q[0],Q[2]),(Q[2],Q[0],Q[1])]):
        bad_triples.add(Q)
    if all((j,k) in sparse for j,k in combinations(Q,2)):
        triangle_triples.add(Q)
masks=lambda Q:sum(1<<i for i in Q)
bad_masks={masks(Q) for Q in bad_triples}
triangle_masks={masks(Q) for Q in triangle_triples}
control=Counter()
for J in combinations(range(24),6):
    subs=[masks(Q)for Q in combinations(J,3)]
    if any(q in bad_masks for q in subs):continue
    count=sum(q in triangle_masks for q in subs)
    control[count]+=1
assert control==triangles
print("PASS actual normalized profile and sparse graph enumeration")
print("profiles",len(profiles),"ordered transports",len(maps),"ordered-pair entries",len(maps)*20)
print("unordered even-cycle types",dict(types),"sparse directed pairs",len(sparse))
print("six-profile subsets",sets,"distinct defect passes",pass_labels,"triangles",dict(triangles))
print("independent forbidden-triple control",dict(control),"bad triples",len(bad_triples),"sparse triangles",len(triangle_triples))

# Rank-eight exact closure and covering, separately implemented.
from itertools import combinations,permutations
from math import comb
from collections import Counter
N=5
F=[(0,)+p for p in permutations(range(1,N))]
fi={f:i for i,f in enumerate(F)}
def transport(f,g):
 inv={v:i for i,v in enumerate(f)}
 return {(a,b):(inv[(f[a]+g[a]-g[b])%N],a)for a in range(N)for b in range(N)if a!=b}
def cycles(T):
 assert set(T)==set(T.values())
 R=set(T);out=[]
 while R:
  p=min(R);c=[];q=p
  while q in R:
   c.append(q);R.remove(q);q=T[q]
  assert q==p;out.append(tuple(c))
 return out
C={(j,k):cycles(transport(f,g))for j,f in enumerate(F)for k,g in enumerate(F)}
actions=set()
for p in permutations(range(5)):
 for a in range(1,5):
  pmap=tuple(fi[tuple(a*(f[p[j]]-f[p[0]])%N for j in range(N))]for f in F)
  assert sorted(pmap)==list(range(24))
  actions.add(pmap)
assert len(actions)==480

# An independently written explicit class-partition propagation.
# A class is represented by its least vertex, with immutable sets of actual vertices.
# Orthogonality relation is represented by unordered pairs of original vertices.
def closure(J,initial=()):
 r=len(J);n=r*5
 classes=[frozenset([i])for i in range(n)]
 orth=set()
 blocks=[]
 def op(x,y):
  return (min(x,y),max(x,y))
 for j in range(r):
  orth.update(op(5*j+a,5*j+b)for a,b in combinations(range(5),2))
 for a in range(5):
  orth.update(op(5*j+a,5*k+a)for j,k in combinations(range(r),2))
 for j,k in combinations(range(r),2):
  for cycle in C[J[j],J[k]]:
   pairs=[(5*j+a,5*k+b)for a,b in cycle]
   if len(cycle)%2:orth.update(op(x,y)for x,y in pairs)
   else:blocks.append(pairs)
 for x,y in initial:
  idx={i:c for c in classes for i in c}
  A,B=idx[x],idx[y]
  if A!=B:classes.remove(A);classes.remove(B);classes.append(A|B)
 iterations=0
 while True:
  iterations+=1
  idx={i:c for c in classes for i in c}
  # Compute orthogonality of whole classes from any actual orthogonal pair.
  class_o=set()
  for x,y in orth:
   a,b=min(idx[x]),min(idx[y])
   if a==b:return False,'self-orthogonality',iterations
   class_o.add(op(a,b))
  equalities=[]
  new_orth=set()
  for block in blocks:
   eq=any(idx[x]==idx[y]for x,y in block)
   zero=any(op(min(idx[x]),min(idx[y]))in class_o for x,y in block)
   if eq and zero:return False,'transport equal/zero',iterations
   if eq:equalities.extend((x,y)for x,y in block if idx[x]!=idx[y])
   if zero:new_orth.update(op(x,y)for x,y in block)
  # Every outcome column is a complete orthonormal basis.
  for cl in classes:
   x=min(cl)
   for a in range(5):
    options=[5*j+a for j in range(r)
             if op(x,min(idx[5*j+a]))not in class_o]
    if not options:return False,'column exhausted',iterations
    if len(options)==1 and idx[options[0]]!=cl:
     equalities.append((x,options[0]))
  new_orth-=orth
  if not equalities and not new_orth:return True,'stable',iterations
  orth|=new_orth
  # Merge all equalities via original vertex subsets, recomputing ownership.
  for x,y in equalities:
   idx={i:c for c in classes for i in c}
   A,B=idx[x],idx[y]
   if A!=B:
    classes.remove(A);classes.remove(B);classes.append(A|B)

def bitmask(J):return sum(1<<j for j in J)
seen=set();count=0;fail=Counter();iterations=0
for J in combinations(range(24),8):
 mask=bitmask(J)
 if mask in seen:continue
 seen.update(bitmask(p[j]for j in J)for p in actions)
 count+=1
 feasible,reason,it=closure(J);iterations+=it
 if not feasible:
  fail['root:'+reason]+=1;continue
 excluded=False
 for j,k in combinations(range(8),2):
  e=[c for c in C[J[j],J[k]]if len(c)%2==0]
  if tuple(sorted(map(len,e)))!=(2,2):continue
  results=[]
  for cycle in e:
   (a,b),(c,d)=cycle
   assert (c,d)==(b,a)
   f,r,it=closure(J,[(5*j+a,5*k+b),(5*j+b,5*k+a)])
   iterations+=it;results.append((f,r))
  if not any(f for f,r in results):
   fail['sparse branches:'+','.join(sorted(r for f,r in results))]+=1
   excluded=True;break
 if not excluded:
  fail['stable']+=1;print('survivor',J,flush=True);break
assert count==1701 and len(seen)==comb(24,8)==735471
assert not fail['stable']
print('PASS independent explicit partition closure',count,'covered',len(seen),'reasons',dict(fail),'rounds',iterations)
