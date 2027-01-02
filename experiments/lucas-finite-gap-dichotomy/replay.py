from itertools import product
from random import Random
R=Random(20270102)
def vp(n,p):
 if n==0:return 10**9
 k=0
 while n%p==0:n//=p;k+=1
 return k
I=(1,0,0,1)
def mul(A,B,m=None):
 C=tuple(sum(A[2*i+k]*B[2*k+j] for k in range(2)) for i in range(2) for j in range(2))
 return tuple(x%m for x in C) if m else C
def power(A,n,m=None):
 B=I
 while n:
  if n%2:B=mul(B,A,m)
  A=mul(A,A,m);n//=2
 return B
def order(A,m):
 B=tuple(x%m for x in A);n=1
 while B!=I:
  B=mul(B,A,m);n+=1
  assert n<1000000
 return n
def rank(A,m):
 B=tuple(x%m for x in A);n=1
 while B[2]:
  B=mul(B,A,m);n+=1
 return n
def norm(u,v,p,e):
 d=min(vp(u,p),vp(v,p));assert d<10**9
 u//=p**d;v//=p**d;m=p**e
 if v%p:return (0,u*pow(v,-1,m)%m)
 assert u%p
 return (1,v*pow(u,-1,m)%m)
def pair(A,j,p,e):
 # exact projective class via adaptive modular precision
 r=e
 while True:
  B=power(A,j,p**r);u=(1-B[3])%(p**r);v=B[2]
  d=min(vp(u,p),vp(v,p))
  if d+e<=r:return norm(u,v,p,e)
  r=max(r+1, min(d+e,r*2))
def valcoef(A,j,p):
 r=4
 while True:
  B=power(A,j,p**r)
  if B[2]:return vp(B[2],p)
  r+=3
def allproj(p,e):
 m=p**e
 return {(0,x) for x in range(m)}|{(1,x) for x in range(0,m,p)}
cases=deg=deep=dyad=fibers=periodchecks=multchecks=fullchecks=ones=twos=nos=0
for p in (2,3,5,7):
 for a,b in product(range(-3,5),range(-4,5)):
  if not b or b%p==0:continue
  A=(a,b,1,0)
  h=rank(A,4 if p==2 else p)
  B=power(A,h);u=B[2]
  if u==0:
   assert B[0]==B[3] and B[1]==0 and B[3]%p
   deg+=1;continue
  e=vp(u,p)
  if e>2 and p>3 or e>3:continue
  assert e>=1 and (p!=2 or e>=2)
  if e>=2:deep+=1
  if p==2:dyad+=1
  O={norm(*((lambda M:(M[0],M[2]))(power(A,i,p**e))),p,e) for i in range(h)}
  assert len(O)==h
  # Actual full projective depth e+1 fibers.
  m=p**(e+1);B=I;Os=[]
  for n in range(h*p):
   Os.append(norm(B[0],B[2],p,e+1));B=mul(B,A,m)
  for i in range(h):
   q=Os[i][0],Os[i][1]%p**e
   assert set(Os[i::h])=={z for z in allproj(p,e+1) if (z[0],z[1]%p**e)==q}
   fibers+=1
  T=order(A,p**(e+1));P=order(A,p**(2*e));assert P%T==0
  qt=pair(A,T,p,e)
  for t in (1,2,3,p,p+1,p**2,2*p**2+1):
   assert pair(A,T*t,p,e)==qt
   multchecks+=1
  hits=[];B=I;m=p**(2*e)
  # exact finite search, including multiples of T via stabilized class
  for j in range(1,P+1):
   B=mul(B,A,m)
   if j%T==0:z=qt
   else:
    d=min(vp((1-B[3])%m,p),vp(B[2],p))
    assert d<e+1
    z=norm((1-B[3])%m,B[2],p,e)
   if z in O:hits.append(j)
   if j<=5 or j==P or j==P//2:
    assert pair(A,j,p,e)==z and pair(A,j+P,p,e)==z
    periodchecks+=1
  if h==p**(e-1)*(p+1):
   assert hits;ones+=1
  elif hits:
   j0=hits[0];K=e+valcoef(A,j0,p)
   L=K;j=T*p**L
   E=valcoef(A,T,p)
   M=power(A,j,p**(max(K,E+L)+1))
   assert vp(M[2],p)==E+L and (M[3]-1)%p**K==0
   assert E+L-e+1>=K and pair(A,j0,p,e) in O
   twos+=1
  else:nos+=1
  E=valcoef(A,T,p)
  # actual unrestricted scaled-isometry for random t,u
  for _ in range(10):
   t,u=R.sample(range(30),2);m=p**(E+8)
   x=power(A,T*t,m)[2];y=power(A,T*u,m)[2]
   assert vp((x-y)%m,p)==E+vp(t-u,p)
   fullchecks+=1
  cases+=1
# Genuine obstruction roots1,r for several primes, cross-check algorithm directly using exact finite test.
ob=0
for p in (2,3,5,7,11):
 r=5 if p==2 else 1+p;A=(1+r,-r,1,0)
 h=rank(A,4 if p==2 else p);e=vp(power(A,h)[2],p)
 O={norm(power(A,i,p**e)[0],power(A,i,p**e)[2],p,e) for i in range(h)}
 P=order(A,p**(2*e))
 assert all(pair(A,j,p,e) not in O for j in range(1,P+1))
 for n,j in product(range(1,12),repeat=2):
  U=lambda k:(r**k-1)//(r-1)
  assert U(n+j)-U(n)==r**n*U(j) and vp(U(n+j)-U(n),p)==vp(U(j),p)
  ob+=1
print('PASS',cases,'nondegenerate cases incl',deep,'higher-depth and',dyad,'dyadic;',deg,'scalar-degenerate;',fibers,'full orbit fibers;',periodchecks,'exact period classes;',multchecks,'deep-multiple normalized classes;',fullchecks,'unrestricted isometries;',ones,twos,nos,'one/two/no finite gaps;',ob,'obstruction exact identities')
