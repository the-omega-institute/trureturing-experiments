"""Exact homogeneous factorizations for the full complex-modulus chords.
Supporting finite diagnostics, not Lean compilation or independent full numerical audit.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent

def product(a,b):
 return [a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[1]*b[1]]

specs=[((10,2),5,(0,8),(5,-12)),
       ((7,4),4,(-5,12),(3,-4)),
       ((53,46),35,(-3,4),(697,-696))]
identities=[]
for num,d,a,c in specs:
 lhs=product(num,num)
 lhs[0]-=4*d*d;lhs[2]-=4*d*d
 assert lhs==product(a,c)
 identities.append(dict(numerator=num,denominator=d,factors=[a,c],difference_coefficients=lhs))
checks=0;branch_counts=[0,0,0]
for x in range(513):
 for y in range(x+1):
  branch=0 if 12*y<=5*x else 1 if 4*y<=3*x else 2
  num,d,a,c=specs[branch]
  left=a[0]*x+a[1]*y;right=c[0]*x+c[1]*y
  assert left>=0 and right>=0
  v=num[0]*x+num[1]*y
  upper=(v+d-1)//d
  assert upper*d>=v and (upper-1)*d<v
  assert v*v-4*d*d*(x*x+y*y)==left*right>=0
  assert upper*upper>=4*(x*x+y*y)
  branch_counts[branch]+=1;checks+=4
# Exact knot values and explicit zero case: no division by x.
for x,y in [(0,0),(12,5),(4,3),(1,1),(35,35),(10**15,10**15-1)]:
 branch=0 if 12*y<=5*x else 1 if 4*y<=3*x else 2
 num,d,a,c=specs[branch];v=num[0]*x+num[1]*y
 assert v*v>=4*d*d*(x*x+y*y)
checks+=6
report=dict(status='pass',identities=identities,supporting_assertions=checks,
 branch_counts=branch_counts,grid='all integers 0<=y<=x<=512',
 input_size=513*514//2,universal_proof='Displayed polynomial identities and branch inequalities; finite grid is supporting only',
 implementation_changed=False,lean_compiled=False,
 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/'r243-chord-factorization.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
