"""Exact rational/cyclotomic controls of the witness-balancing proof."""
from fractions import Fraction as F
from random import Random
from itertools import product
def eye(d):return [[F(i==j) for j in range(d)] for i in range(d)]
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(A,c):return [[x*c for x in a] for a in A]
def trprod(A,B):return sum(A[i][j]*B[j][i] for i in range(len(A)) for j in range(len(A)))
def zero(d):return scale(eye(d),0)
def summ(A,d):
 r=zero(d)
 for a in A:r=add(r,a)
 return r
def outer(v):return [[x*y for y in v] for x in v]
def psdshift(A,c): # sufficient Gershgorin control for generated symmetric matrices
 return all(A[i][i]+c>=sum(abs(A[i][j]) for j in range(len(A)) if j!=i) for i in range(len(A)))
rng=Random(20270102); panels=effects=decoders=0
for d,m,b,h in [(2,2,2,1),(2,2,2,7),(3,3,2,4),(4,2,3,2),(3,4,4,6)]:
 for z in range(8):
  Fs=[[outer([F(rng.randint(-4,4),rng.randint(1,5)) for _ in range(d)]) for _ in range(b)] for y in range(m)]
  # simple valid assemblage with identical marginal I/d, noncommuting PSD witnesses
  tau=scale(eye(d),F(1,d));sigmas=[]
  for y in range(m):
   weights=[rng.randint(1,5) for _ in range(b)];sigmas.append([scale(tau,F(w,sum(weights))) for w in weights])
  S=[summ(row,d) for row in Fs];q=b+h
  G=[row+[scale(S[y],-F(1,h)) for _ in range(h)] for y,row in enumerate(Fs)]
  c=F(1,h)+max(sum(abs(x) for x in row) for A in S for row in A)/h
  assert all(psdshift(A,c) for row in G for A in row[b:]) # original Fs actual outer-product PSD
  M=[[[scale(add(G[y][(x+j)%q],scale(eye(d),c)),1/(m*q*c)) for j in range(q)] for y in range(m)] for x in range(q)]
  for x in range(q):assert summ((M[x][y][j] for y,j in product(range(m),range(q))),d)==eye(d);effects+=m*q
  W=sum(trprod(sigmas[y][k],Fs[y][k]) for y,k in product(range(m),range(b)))
  pad=[r+[zero(d) for _ in range(h)] for r in sigmas]
  val=sum(trprod(pad[y][(x+j)%q],M[x][y][j])/q for x,y,j in product(range(q),range(m),range(q)))
  assert val==(W+m*c)/(m*q*c);decoders+=m*q*q
  v=[F(rng.randint(1,5)) for _ in range(d)];rho=scale(outer(v),1/sum(x*x for x in v))
  Lrho=sum(max(trprod(rho,F) for F in row) for row in Fs)
  direct=sum(max(trprod(rho,M[x][y][j])/q for x in range(q)) for y,j in product(range(m),range(q)))
  assert direct==(Lrho+m*c)/(m*q*c)
  panels+=1
# Concrete noncommuting maximally-entangled qubit witness: L=1+4/5,W=2.
F0=[outer([F(1),F(0)]),outer([F(0),F(1)])]
F1=[outer([F(3,5),F(4,5)]),outer([F(-4,5),F(3,5)])]
assert max(trprod(a,b) for a,b in product(F0,F1))==F(16,25)
W,L=F(2),F(9,5)
ratios=[]
for h in [1,2,4,8,16]:
 c=F(2,h);ratios.append((W+2*c)/(L+2*c))
assert all(1<r<W/L for r in ratios) and ratios==sorted(ratios)
# Cyclotomic equality: for prime p, reduce coefficient vector mod 1+z+...+z^(p-1).
def reduce(v,p):
 return tuple(v[i]-v[p-1] for i in range(p-1))
mubpairs=0
for p in [3,5,7,11]:
 # finite Fourier bases y with phases y a^2 + b a, plus computational basis.
 for y,y2,b,b2 in product(range(p),repeat=4):
  hist=[0]*p
  for a in range(p):
   for c in range(p):
    exponent=((y2-y)*(a*a-c*c)+(b2-b)*(a-c))%p
    hist[exponent]+=1
  target=(p*p if b==b2 else 0) if y==y2 else p
  assert reduce(hist,p)==(target,)+(0,)*(p-2)
  mubpairs+=1
 m=p+1
 assert F(1,p)*m*p*p*F(1,m*p)==1 # exact total perfect-discrimination sum
print('PASS: panels',panels,'literal positive normalized effects',effects,'shifted score terms',decoders,'cyclotomic Gram overlaps',mubpairs)
