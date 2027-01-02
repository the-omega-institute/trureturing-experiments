from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
def prime(p):return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def red(q,p):
 q=F(q);assert q.denominator%p,(q,p)
 return q.numerator*pow(q.denominator,-1,p)%p
def den(u,d,c,opp):
 return [abs(d*k-c) for k in range(-u+1,u+1) if k%2==(u+opp)%2]
@lru_cache(None)
def D(u,j,comp):
 return sum((F(3,e)**j for e in den(u,3,1,0)),F())-sum((F(5,e)**j for e in den(u,5,2 if comp else 1,int(comp))),F())
def rho(u,j,p,comp):
 return sum((F(3,e//p)**j for e in den(u,3,1,0) if e%p==0),F())-sum((F(5,e//p)**j for e in den(u,5,2 if comp else 1,int(comp)) if e%p==0),F())
def weight(x,L,p,comp):
 if x%2:
  if p<=max(x+2*L//3,F(x,2)+F(2*L,3)):return 1
 else:
  if p<=x+4*L//3:return 1
 return int(any(e%p==0 for e in den(x,3,1,0)+den(x,5,2 if comp else 1,int(comp))))
def rank(A,p):
 A=[[(v%p) for v in r] for r in A]
 if not A:return 0
 m,n=len(A),len(A[0]);i=0
 for j in range(n):
  a=next((a for a in range(i,m) if A[a][j]),None)
  if a is None:continue
  A[i],A[a]=A[a],A[i];z=pow(A[i][j],-1,p)
  A[i]=[v*z%p for v in A[i]]
  for a in range(i+1,m):
   z=A[a][j]
   if z:A[a]=[(u-z*v)%p for u,v in zip(A[a],A[i])]
  i+=1
  if i==m:return i
 return i
panels=entries=poles=schur=rankchecks=scaled_regular=colliding_poles=fullchecks=refinedchecks=strictgains=0
for L in [24,36,48,60,90]:
 I=list(range(1,4*L//3,2))+list(range(2,2*L//3+1,2))
 assert len(I)==L
 ps=[p for p in range(isqrt(10*L)+1, min(15*L,6*L)+1) if prime(p) and p>=7]
 # Include several primes below/above each analytic breakpoint, each mod5 class.
 choose=set()
 for ratio in [F(2,3),F(1),F(15,14),F(15,13),F(4,3),F(5,3),F(2),F(5,2),F(10,3),F(4),F(5),F(6)]:
  for res in [1,2,3,4]:
   qs=[p for p in ps if p%5==res]
   if qs:choose.add(min(qs,key=lambda p:abs(F(p,L)-ratio)))
 for p in sorted(choose):
  for comp in [False,True]:
   split=(p%5 in (1,4))!=comp
   sg=1 if split else -1
   lo,hi=(F(1,5),F(1,3)) if split else (F(1,3),F(3,5))
   odd=F(2,3) if split else F(2,5)
   ev=lo
   T=[y for y in range(2,p,2) if lo*p<y<hi*p]
   J=[x for x in I if x<(odd if x%2 else ev)*p]
   P=[y for y in T if y in I]
   assert len(set(J+T))==len(J)+len(T)
   assert all(x%p for x in J+T)
   assert len({x*x%p for x in J+T})==len(J)+len(T)
   w={x:weight(x,L,p,comp) for x in I}
   assert all(w[y]==1 for y in P)
   scaled_regular+=sum(w[x] for x in J)
   colliding_poles+=sum(any((x*x-y*y)%p==0 for x in I if x!=y) for y in P)
   # Actual full integer-cleared matrix modulo p, discarding only p-unit diagonal factors.
   d1={x:D(x,1,comp) for x in I};d2={x:D(x,2,comp) for x in I}
   A=[]
   for x in I:
    line=[]
    for y in I:
     k=d2[x] if x==y else F(2*x,y*y-x*x)*(d1[x]-d1[y])
     line.append(red(p**(w[x]+w[y])*k,p));fullchecks+=1
    A.append(line)
   at=lambda x,y:A[I.index(x)][I.index(y)]*pow(2*x,-1,p)%p
   u0=-5 if split else 3; v0=-25 if split else 9
   for y in P:
    assert rho(y,1,p,comp)==u0 and rho(y,2,p,comp)==v0
    assert red(p*d1[y],p)==u0%p and red(p*p*d2[y],p)==v0%p
    assert at(y,y)==v0*pow(2*y,-1,p)%p and at(y,y)
    for z in P:
     if y!=z:assert at(y,z)==0
    for a in J:
     assert at(a,y)==at(y,a)==p**w[a]*(-u0)*pow(y*y-a*a,-1,p)%p
     entries+=1
    poles+=1
   H={par:sum(pow(k,-1,p) for k in range(1,p) if lo*p<k<hi*p and k%2==par)%p for par in [0,1]}
   def factor(y,a,b):
    return (-2*sg*y*pow(y*y-a*a,-1,p)*pow(y*y-b*b,-1,p))%p
   def corr(a,b):
    return 0 if a==b else (-2*sg*(H[a%2]-H[b%2])*pow(b*b-a*a,-1,p))%p
   def scale(a,b):return p**(w[a]+w[b])%p
   # Every actual regular entry satisfies the complete source identity incl mixed correction.
   for a in J:
    for b in J:
     assert at(a,b)==scale(a,b)*(sum(factor(y,a,b) for y in T)+corr(a,b))%p
     C=(at(a,b)-sum(at(a,y)*pow(at(y,y),-1,p)*at(y,b) for y in P))%p
     assert C==scale(a,b)*(sum(factor(y,a,b) for y in T if y not in P)+corr(a,b))%p
     schur+=1
   # Actual unconditional rank bound, retained same-parity basis and full restoration.
   fullrank=rank(A,p)
   for par in [0,1]:
    U=[x for x in J if x%2==par];W=U+P
    assert rank([[at(a,b) for b in W] for a in W],p)<=len(T)
    rankchecks+=1
    raw=2*len(W)-len(T)-len(I)
    assert len(I)-fullrank>=max(0,raw)
   # No WSS primes known: exact synthetic deletion of parity residual tests the conditional algebra.
   V=J+P
   synthetic=[[((at(a,b)-scale(a,b)*corr(a,b)) if a in J and b in J else at(a,b))%p for b in V] for a in V]
   assert rank(synthetic,p)<=len(T)
   rankchecks+=1
   # Refined full J rank accounting retains the zero-scaled rows of both parities.
   U=[x for x in J if w[x]==0]
   Uo=sum(a%2==1 for a in U);Ue=len(U)-Uo;miss=len(T)-len(P)
   Uo_literal=[a for a in J if a%2 and a+2*L//3<p and F(a,2)+F(2*L,3)<p]
   Ue_literal=[a for a in J if a%2==0 and a+4*L//3<p]
   assert sorted(U)==sorted(Uo_literal+Ue_literal)
   actual=[[at(a,b) for b in V] for a in V]
   boundP=len(P)+min(len(U),miss+2*min(Uo,Ue))
   boundW=len(P)+min(len(U),miss)
   assert rank(actual,p)<=boundP and rank(synthetic,p)<=boundW
   assert len(I)-fullrank>=max(0,2*len(V)-boundP-len(I))
   old=max(0,2*max(sum(a%2==1 for a in J),sum(a%2==0 for a in J))+2*len(P)-len(T)-len(I))
   new=max(0,2*len(V)-boundP-len(I))
   assert new>=old
   strictgains+=int(new>old)
   refinedchecks+=4
   panels+=1
print('PASS literal p-local Schur replay',panels,'panels',poles,'actual poles',entries,'regular/pole pairs',schur,'Schur congruences',rankchecks,'rank checks',scaled_regular,'scaled regular nodes',colliding_poles,'pole collisions with omitted nodes',fullchecks,'full cleared entries',refinedchecks,'refined checks',strictgains,'strict actual gain panels')
assert scaled_regular>0 and colliding_poles>0 and strictgains>0
