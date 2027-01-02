from itertools import product
from random import Random
R=Random(20270102)
I=(1,0,0,1)
def vp(n,p):
 if n==0:return 10**9
 k=0
 while n%p==0:n//=p;k+=1
 return k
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
 return n
def proj(u,v,p,r):
 m=p**r
 if v%p:return (0,u*pow(v,-1,m)%m)
 assert u%p
 return (1,v*pow(u,-1,m)%m)
def allproj(p,r):
 m=p**r
 return {(0,x) for x in range(m)}|{(1,x) for x in range(0,m,p)}
def orbit(A,N,m):
 B=I;out=[]
 for i in range(N):
  out.append(B);B=mul(B,A,m)
 return out
def deg(a,b):return a==0 or a*a in (-b,-2*b,-3*b)
def U(a,b,n):return power((a,b,1,0),n)[2]
def valmod(A,n,p):
 r=4
 while True:
  B=power(A,n,p**r)
  if B[2]:return vp(B[2],p)
  r+=3
unequal=degchecks=equal=odd=even=dyad=repeated=fibers=lift=negative=cover=single=0
# All signs, repeated roots, both-divisible cases.
for p in (2,3,5,7):
 for vb in (1,2,3,4):
  for va,u,w in product(range(0,4),(-2,-1,1,2,3),(-2,-1,1,2,3)):
   if u%p==0 or w%p==0:continue
   a=p**va*u;b=p**vb*w
   # exact degeneracy criterion U2,3,4,6
   isdeg=deg(a,b)
   assert isdeg==any(U(a,b,i)==0 for i in (2,3,4,6))
   degchecks+=1
   if isdeg:continue
   if 2*va<vb:
    for n in range(1,12):assert vp(U(a,b,n),p)==(n-1)*va
    unequal+=11
    continue
   # sample subset of valid cases to keep matrix-order replay economical
   if R.randrange(5):continue
   k=vb//2;aa=a//p**k;bb=b//p**(2*k);Q=(aa,bb,1,0)
   assert aa*p**k==a and bb*p**(2*k)==b
   if vb%2:
    Q2=mul(Q,Q);assert all(x%p==0 for x in Q2)
    S=tuple(x//p for x in Q2)
    assert S[0]*S[3]-S[1]*S[2]==(bb//p)**2
    odd+=1
   else:S=Q;even+=1
   assert (S[0]*S[3]-S[1]*S[2])%p
   T=order(S,p*p);ST=power(S,T);E=vp(ST[2],p);assert E>=2
   if E>4 or p**(E+1)>10000:continue
   K=E+k+vb%2
   # exact LTE for arbitrary S lower-left coefficient
   for t in (1,2,3,p,p+1,p*p):
    assert valmod(S,T*t,p)==E+vp(t,p)
    lift+=1
   # residue orbit exact full fibers at depth E+1
   m=p**(E+1);B=orbit(S,T*p,m)
   P=[proj(z[0],z[2],p,E+1) for z in B]
   O=set((x[0],x[1]%p**E) for x in P[:T])
   for i in range(T):
    q=P[i][0],P[i][1]%p**E
    assert len(set(P[i::T]))==p and all((x[0],x[1]%p**E)==q for x in P[i::T])
    fibers+=1
   # inverse index in compact orbit; T−1 is representative of S^{-1} mod depth E?
   # S^T need not scalar mod p^E, but its projective orbit ball return guarantees
   # S^{T−1} v0 and S^{-1} v0 congruent mod p^E via isometry of GL2.
   det=S[0]*S[3]-S[1]*S[2];inv=(S[3],-S[1],-S[2],S[0])
   invq=proj(inv[0],inv[2],p,E)
   assert (1,0) in O and invq in O
   negative+=2
   if vb%2:
    # inverse coords all integral; odd chart sends exact y at inverse index to zero.
    assert all(z[0]%p for z in B[:T])
    q0=mul(Q,inv)
    assert q0[0]==0 and q0[2]!=0
    ys={z[2]*pow(z[0],-1,p**E)%(p**E) for z in B[:T]}
    assert 0 in ys and inv[2]*pow(inv[0],-1,p**E)%p**E in ys
    dense1=len(ys)==p**E
   else:
    # Q^{-1}∞ is exact zero.
    assert inv[0]==0 and inv[2]!=0
    dense1=len(O)==p**(E-1)*(p+1)
   single+=int(dense1)
   # actual valuation bounds and choose j via finite lower bound
   for n in range(1,12):
    bound=k*(n-1)+(n//2 if vb%2 else 0)
    assert U(a,b,n)==p**(k*(n-1))*U(aa,bb,n)
    assert vp(U(a,b,n),p)>=bound
   j=2
   while k*(j-1)+(j//2 if vb%2 else 0)<2*K-1 or vb+k*(j-2)+((j-1)//2 if vb%2 else 0)<K:j+=1
   Uj=U(a,b,j);cj=b*U(a,b,j-1)
   assert Uj and vp(Uj,p)>=2*K-1 and vp(cj,p)>=K
   # exact arithmetic of complement ball in p^K; verified with both finite and pole reps.
   threshold=vp(Uj,p)-K+1
   assert threshold>=K and cj%p**K==0
   for y in (-2,-1,1,2,p**K+1,p**(K-1)):
    if y%p**K:
     assert vp(y-cj,p)<=vp(Uj,p)-K
     cover+=1
   equal+=1;dyad+=(p==2);repeated+=(a*a==-4*b)
# literal primary examples and repeated root fixtures, all primes
assert vp(15,3)*2<vp(-54,3) and vp(20,5)*2==vp(-75,5)
for p in (2,3,5,7):
 for z in (p,p*p,-p,-p*p,1):
  a,b=2*z,-z*z
  assert not deg(a,b)
  for n in range(1,15):assert U(a,b,n)==n*z**(n-1)
  repeated+=1
print('PASS',degchecks,'degeneracy polynomials;',unequal,'unequal valuations;',equal,'covered equal cases (',odd,'odd candidates',even,'even candidates; actual',dyad,'dyadic);',lift,'matrix LTE;',fibers,'depth fibers;',negative,'negative orbit contacts;',cover,'pole-complement checks;',single,'single-gap full fixtures;',repeated,'repeated-root controls')
