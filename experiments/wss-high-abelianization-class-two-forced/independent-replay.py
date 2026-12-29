from itertools import product
from random import Random
rng=Random(1631664)
checks=0; nonzero=0
def identity():
 return tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
def mul(a,b,p):
 return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(4))%p for j in range(4)) for i in range(4))
def powm(a,n,p):
 r=identity()
 while n:
  if n&1:r=mul(r,a,p)
  a=mul(a,a,p);n//=2
 return r
def inv(a,p):
 # (I+N)^-1=I-N+N^2-N^3
 I=identity();N=tuple(tuple((a[i][j]-I[i][j])%p for j in range(4)) for i in range(4))
 N2=mul(N,N,p);N3=mul(N2,N,p)
 return tuple(tuple((I[i][j]-N[i][j]+N2[i][j]-N3[i][j])%p for j in range(4)) for i in range(4))
def comm(a,b,p):
 return mul(mul(mul(a,b,p),inv(a,p),p),inv(b,p),p)
def matrix(vals):
 out=[list(row) for row in identity()]
 for (i,j),v in zip([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],vals):out[i][j]=v
 return tuple(map(tuple,out))
for p in [3,7,11,13]:
 for e in [2,3,4]:
  P=p**e; I=identity()
  assert P*(P-1)//2%P==0
  for _ in range(80):
   x=matrix([rng.randrange(P) for _ in range(6)]); y=matrix([rng.randrange(P) for _ in range(6)])
   c=comm(x,y,P); a=comm(x,c,P); b=comm(y,c,P)
   assert powm(c,P,P)==I and powm(a,P,P)==I and powm(b,P,P)==I
   assert comm(x,b,P)==I and comm(y,b,P)==I
   for n in [0,1,2,3,5,p,P,P+1]:
    assert comm(x,powm(y,n,P),P)==mul(powm(c,n,P),powm(b,n*(n-1)//2,P),P)
    checks+=1
   assert comm(x,powm(y,P,P),P)==I
   for k in range(1,p):
    assert (powm(a,k,P)==I)==(a==I)
    assert (powm(b,k,P)==I)==(b==I)
   nonzero+=(a!=I or b!=I)
print("PASS",checks,"class-three exact power identities,",nonzero,"nonabelian class-three controls")
