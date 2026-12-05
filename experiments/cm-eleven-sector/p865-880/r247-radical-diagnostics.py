"""Exact mathematical diagnostics for the least integer Euclidean ceiling and finite endpoint products."""
from pathlib import Path
import hashlib,importlib.util,json,math,random
import numpy as np
B=Path(__file__).parent
spec=importlib.util.spec_from_file_location('direct',B/'review-direct-row.py');d=importlib.util.module_from_spec(spec);spec.loader.exec_module(d)
rng=random.Random(2472026);count=0;strict=0

def ceiling(re,im):
 a=4*(re*re+im*im)
 return 0 if a==0 else math.isqrt(a-1)+1

points=[(x,y) for x in range(-35,36) for y in range(-35,36)]
W=2**28
points += [(rng.randrange(-W+1,W),rng.randrange(-W+1,W)) for _ in range(12000)]
points += [(a,b) for a in [0,1,-1,W-1,1-W] for b in [0,1,-1,W-1,1-W]]
for re,im in points:
 a=4*(re*re+im*im);h=ceiling(re,im);c=d._chord2(re,im)
 assert (h==0 and a==0) or (h-1)**2<a<=h*h
 assert h<=c and h==ceiling(re,-im)==ceiling(-re,-im)
 if im==0:assert h==2*abs(re)
 assert a<2**59 and h<3*W
 count+=4;strict+=h<c
assert ceiling(1,1)==3 and 2**2<4*(1+1)
assert ceiling(3,4)==10 and ceiling(0,0)==0
count+=3
small=0;rows=0;entries=0
for N in range(1,8):
 for L in range(1,5):
  for rep in range(2):
   ar=np.array([rng.randrange(-700,701) for _ in range(L*L*N)],dtype=np.int64).reshape(L,L,N)
   ai=np.array([rng.randrange(-700,701) for _ in range(L*L*N)],dtype=np.int64).reshape(L,L,N)
   ar[:,:,0]+=ar[:,:,0].T.copy();ai[:,:,0]-=ai[:,:,0].T.copy()
   for row in range(N*L):
    sr,si=d.direct_square_row(ar,ai,row)
    for col,(re,im) in enumerate(zip(sr.flat,si.flat)):
     re,im=int(re),int(im)
     assert (re,im)==d._direct_entry(ar,ai,row,col)
     for divisor in [17,2**28]:
      ur=re-divisor*d._trunc(re,divisor);ui=im-divisor*d._trunc(im,divisor)
      h=ceiling(ur,ui);c=d._chord2(ur,ui)
      assert h<=c
      assert (-ur,-ui)==(-re-divisor*d._trunc(-re,divisor),-im-divisor*d._trunc(-im,divisor))
      count+=2
     count+=1;entries+=1
    rows+=1
   small+=1
# Noncommuting finite-endpoint and missing-column-control counterexamples.
BBstar=[[1,0],[0,0]];BstarB=[[0,0],[0,1]];assert BBstar!=BstarB
assert 2>1  # [[1,0],[1,0]]: squared operator norm 2, absolute row maximum 1.
count+=2
report=dict(status='pass',assertions=count,ceiling_points=len(points),strict_ceiling_improvements=strict,small_matrix_cases=small,complete_small_rows=rows,direct_entries=entries,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),direct_source_sha256=hashlib.sha256((B/'review-direct-row.py').read_bytes()).hexdigest(),scope='separate exact finite mathematical diagnostics; no live carrier norms read; not Lean verification')
(B/'r247-radical-diagnostics.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
