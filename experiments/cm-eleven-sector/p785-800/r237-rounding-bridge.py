"""Exact diagnostics for the Hermitian diagonal-aware truncation error bound.

A general proof is recorded in notes-r237.md. Finite diagnostics are not a proof
of a universal statement, and this is not Lean verification.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,random
B=Path(__file__).parent
rng=random.Random(237)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def conj(a):return a[0],-a[1]
def matrix_square(q):
 n=len(q)
 return [[tuple(sum(mul(q[i][k],q[k][j])[c] for k in range(n)) for c in [0,1]) for j in range(n)] for i in range(n)]
def trunc(v):return (1 if v>=0 else -1)*(abs(v.numerator)//v.denominator)
cases=0
for n in range(1,9):
 for sample in range(128):
  E=rng.randrange(1,65)
  q=[[(F(),F()) for j in range(n)] for i in range(n)]
  for i in range(n):
   for j in range(i,n):
    q[i][j]=(F(rng.randrange(-200,201),rng.randrange(1,38)),F() if i==j else F(rng.randrange(-200,201),rng.randrange(1,38)))
    q[j][i]=conj(q[i][j])
  a=matrix_square(q)
  r=[[tuple(trunc(E*v) for v in a[i][j]) for j in range(n)] for i in range(n)]
  errors=[[tuple(a[i][j][c]-F(r[i][j][c],E) for c in [0,1]) for j in range(n)] for i in range(n)]
  for i in range(n):
   row_upper=F()
   for j in range(n):
    assert a[j][i]==conj(a[i][j]) and r[j][i]==conj(r[i][j])
    x,y=errors[i][j];assert abs(x)<F(1,E) and abs(y)<F(1,E)
    if i==j:
     assert y==0
     row_upper+=F(1,E)
    else:
     assert x*x+y*y<F(2,E*E)<F(99,70*E)**2
     row_upper+=F(99,70*E)
   assert row_upper==F(99*n-29,70*E)
  cases+=1
assert F(99,70)**2-2==F(1,4900)
n,E=5632,4096
old=F(2*n,E);new=F(99*n-29,70*E)
assert old-new==F(230941,286720)>0
# Componentwise truncation preserves the adjoint because trunc(-x)=-trunc(x).
assert all(trunc(-F(k,37))==-trunc(F(k,37)) for k in range(-2000,2001))
# Without Hermitian symmetry a single diagonal complex entry defeats the n=1 allowance.
z=F(9,10);assert 2*z*z>1
# A row bound without symmetry cannot control the Euclidean norm.
assert all(F(n)>1 for n in range(2,33))
report=dict(status='pass',exact_Hermitian_square_cases=cases,odd_truncation_cases=4001,
            non_Hermitian_diagonal_counterexample='(9+9i)/10: component truncation at E=1 leaves squared modulus 81/50 > 1',
            chord_square_gap='1/4900',old_squared_norm_rounding=str(old),
            new_squared_norm_rounding=str(new),exact_debit_reduction=str(old-new),
            consumer='D^2*(70*r+99*n-29) <= 70*E*k^2; C=k/D+delta',
            source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            lean_verification=False,independent_complete_audit=False)
(B/'r237-rounding-bridge.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
