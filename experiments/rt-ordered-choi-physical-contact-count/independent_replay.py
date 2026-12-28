#!/usr/bin/env python3
"""Independent exact controls for ordered Choi gauge and integer-cap obstruction."""
from fractions import Fraction as F
from itertools import product, combinations
from random import Random
rng=Random(2929)
gauge_cases=gram_cases=pair_cases=narrow_tests=0
def components(n,edges):
  todo=set(range(n)); ans=[]
  while todo:
    v=todo.pop(); seen={v}; queue=[v]
    while queue:
      v=queue.pop()
      for w in list(todo):
        if tuple(sorted((v,w))) in edges:
          todo.remove(w);seen.add(w);queue.append(w)
    ans.append(seen)
  return ans
for r in [F(99,100),F(999,1000),F(199,200),F(1001,1002)]:
  D0=r*r-r+1
  t=r**4/D0; U=1/(r*r*D0); a=(1-r)**2/D0; D=1+a-t; C=U-t; R=U/t
  assert D==(1-r)*(r+2) and C>2*D and R==r**-6
  assert (r+2)*(1+2*r**4)>1+r+r*r+r**3
  for m in range(4,9):
    for _ in range(100):
      # Rational, non-grid gauge levels sampled in [1,R], with both endpoints separately forced.
      hs=sorted([F(1)]+[1+(R-1)*F(rng.randrange(0,1001),1000) for _ in range(m-1)])
      if rng.randrange(2):hs[-1]=R
      if rng.randrange(4)==0:hs=[F(1)]*m
      if rng.randrange(4)==0:hs=[F(1)]*rng.randrange(1,m)+[R]*(m-1) # trim to m
      hs=hs[:m]
      edges=set()
      for i,j in combinations(range(m),2):
        u=U*hs[i]/hs[j]; l=t*hs[j]/hs[i]
        assert min(u,l)>=t
        if u>t and l>t:edges.add((i,j))
      small=all(len(x)<=3 for x in components(m,edges))
      assert small==(len(set(hs))==1 or set(hs)=={F(1),R})
      gauge_cases+=1
  # Integer mixed-rank cap obstruction. Test narrow necessary branch ratio, not a sampled price.
  for ni in range(1,101):
    for nj in range(ni+1,151):
      ratio=F(nj,ni)
      for k in (1,2,5,ni,nj,nj+1):
        pi_min=F(k)/(r*r*min(ni,k))
        if ratio<F(k)/(r*r*min(nj,k)):continue
        cap=nj*min(nj,k)*D+k*ni*C
        if pi_min*ratio<r**-6:
          assert nj>1/(1-r**4)
          assert cap>(r+2)*(1+2*r**4)/(1+r+r*r+r**3)>1
          narrow_tests+=1
        if cap<=1:assert pi_min*ratio>=r**-6
        pair_cases+=1
# Exact squared normalized Gram overlap test; avoid square roots.
for m in range(4,10):
  for _ in range(150):
    vecs=[]
    for a in range(15):
      inds=rng.sample(range(m),rng.randrange(1,4))
      vecs.append([rng.randrange(1,11) if i in inds else 0 for i in range(m)])
    L=[[sum(v[i]*v[j] for v in vecs) for j in range(m)] for i in range(m)]
    active=[i for i in range(m) if L[i][i]>0]
    c=F(99,100)
    edges={(i,j) for i,j in combinations(active,2) if L[i][j]**2>=c*c*L[i][i]*L[j][j]}
    assert all(len(x)<=3 for x in components(m,edges))
    gram_cases+=1
print(dict(gauge_cases=gauge_cases,gram_cases=gram_cases,pair_cases=pair_cases,narrow_tests=narrow_tests))
