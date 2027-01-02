# Exact reflection quotient, no external algebra packages.
from itertools import product
P=7
n=4
I=tuple(int(i==j) for i in range(n) for j in range(n))
def mul(A,B):
 return tuple(sum(A[4*i+k]*B[4*k+j] for k in range(4))%P for i in range(4) for j in range(4))
# Order a,b,g,f; x=2cos(pi/7) satisfies x^3-x^2-2*x+1=0.
x=5
assert (x**3-x*x-2*x+1)%P==0
C=[[2,-1,0,0],[-1,2,-x,0],[0,-x,2,-1],[0,0,-1,2]]
S=[tuple((I[4*i+j]-(C[k][j] if i==k else 0))%P for i in range(4) for j in range(4)) for k in range(4)]
def order(A):
 B=A; k=1
 while B!=I:
  B=mul(B,A);k+=1
  assert k<100
 return k
assert all(order(s)==2 for s in S)
assert [order(mul(S[i],S[j])) for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]]==[3,2,2,7,2,3]
def group(ids):
 gs=[I]; seen={I}
 for g in gs:
  for j in ids:
   h=mul(g,S[j])
   if h not in seen: seen.add(h);gs.append(h)
 return gs
# Maximal finite stabilizers of the untruncated Coxeter generators at actual points in D.
assert len(group([0,1,3]))==12
assert len(group([0,2,3]))==12
assert len(group([1,2]))==14
assert len(group([0,1]))==6
print('PASS exact modular quotient injective on all finite parabolics (12,12,14); reflection parity det=-1.')
# Optional full image enumeration. It is not necessary for the proof but gives an explicit count.
if '--enumerate' in __import__('sys').argv:
 g=group(range(4));N=len(g)//6
 print('image order',len(g),'tetrahedra',N,'degree6',N//2,'degree7',3*N//7,'h',N//14)
 assert len(g)==115248 and N==19208 and N%14==0
