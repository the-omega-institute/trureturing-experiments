"""Independent exact algebra checks; no carrier norm receipts are read."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
B=Path(__file__).parent
checks=0
def check(x):
 global checks
 assert x
 checks+=1
# Full complex modulus chord upper bounds: concave squared surplus.
for a,b,lo,hi in [(F(2),F(2,5),F(0),F(5,12)),(F(7,4),F(1),F(5,12),F(3,4)),(F(53,35),F(46,35),F(3,4),F(1))]:
 check(b*b-4<0)
 for r in [lo,hi]:check((a+b*r)**2-4*(1+r*r)>=0)
check(F(99,70)**2-2==F(1,4900))
check((F(53,35)+F(46,35))**2-8==F(1,1225))
n,E,D=5632,4096,2**20
check((1+(n-1)*F(99,70))/E==F(99*n-29,70*E)==F(557539,286720))
check(44*322*(F(200,2**25)+F(2,D))==F(58443,524288))
loss=F(45056021,172032000)/2+F(97,24)
check(loss==F(1435648021,344064000))
check(F(2057305236341,409600000000)-loss==F(7312209438161,8601600000000)>F(17,20))
# Before-arithmetic implication for the native first-square chord numerators.
check(F(99*6*512*11,512**2*11)*2**62<2**63)
# Before-arithmetic implication for the complete rounded fourth rows.
check(F(6,8)*2**61<2**63)
check(F(198*n,8*n*n)*2**61<2**63)
# Ordered noncommutative endpoint identity, including q(0) Hermitian.
def add(A,B):return [[A[i][j]+B[i][j] for j in range(2)] for i in range(2)]
def neg(A):return [[-x for x in row] for row in A]
def mul(A,B):return [[sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
def adj(A):return [[A[j][i].conjugate() for j in range(2)] for i in range(2)]
Z=[[0,0],[0,0]]
for N in range(2,10):
 qpos=[[[0,1],[1,0]]]+[[[d+1,2*d+1],[1-d,2-d]] for d in range(1,N)]
 def q(d):return qpos[d] if d>=0 else adj(qpos[-d])
 def S(i,j):
  v=Z
  for k in range(N):v=add(v,mul(q(k-i),q(j-k)))
  return v
 for i in range(N-1):
  for j in range(N-1):
   check(add(S(i+1,j+1),neg(S(i,j)))==add(mul(q(-i-1),q(j+1)),neg(mul(q(N-1-i),q(j-N+1)))))
# A scalar convolution substitute really loses the order information.
Q=[[0,1],[0,0]]
check(mul(Q,adj(Q))!=mul(adj(Q),Q))
# Row control alone fails for a non-Hermitian operator.
check(1**2+1**2>1)
# Real diagonal is necessary for its 1/E truncation allowance.
check(F(3,4)**2+F(3,4)**2>1)
result=dict(status="pass",assertions=checks,carrier_norm_receipts_read=False,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(B/"r243-review-algebra.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
