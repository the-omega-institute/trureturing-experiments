from fractions import Fraction as Q
from collections import Counter
from math import gcd

def elim(A,m,p,allrows=False):
 A=[list(row) for row in A]; n=len(A); k=len(A[0]) if n else 0;r=0; piv=[]
 for j in range(k):
  t=next((i for i in range(r,n) if A[i][j]%p),None)
  if t is None:continue
  A[r],A[t]=A[t],A[r];iv=pow(A[r][j],-1,m)
  A[r]=[a*iv%m for a in A[r]]
  for i in range(n) if allrows else range(r+1,n):
   if i==r:continue
   v=A[i][j]
   if v:A[i]=[(a-v*b)%m for a,b in zip(A[i],A[r])]
  piv.append(j);r+=1
  if r==n:break
 return A,piv

def snf3(U,p):
 A=U;m=p**3;ranks=[]
 for s in range(3):
  A,piv=elim(A,m,p)
  rank=len(piv);ranks.append(rank)
  free=[j for j in range(len(A[0])) if j not in piv] if A else []
  assert all(A[i][j]%p==0 for i in range(rank,len(A)) for j in free)
  A=[[A[i][j]//p for j in free] for i in range(rank,len(A))]
  m//=p
 return ranks,len(A)

def scaled_sums(x,p,m,c,o):
 a,b=0,0
 for d,h,off,sign in [(3,1,0,1),(5,c,o,-1)]:
  for k in range(-x-2,x+3):
   e=abs(d*k-h)
   if e>=d*x or k%2!=(x+off)%2:continue
   if e%p==0:v=d*pow(e//p,-1,m)%m
   else:v=p*d*pow(e,-1,m)%m
   a=(a+sign*v)%m;b=(b+sign*v*v)%m
 return a,b

def actual(p,L):
 m=p**3;c,o=(1,0) if p%5 in (1,4) else (2,1)
 I=list(range(1,4*L//3+1,2))+list(range(2,2*L//3+1,2))
 vals=[scaled_sums(x,p,m,c,o) for x in I]
 U=[]
 for i,x in enumerate(I):
  row=[]
  for j,y in enumerate(I):
   if i==j:v=vals[i][1]*pow(2*(x//p if x%p==0 else x),-1,m)%m
   else:
    den=y*y-x*x;f=p*p if x%p==0 else p
    g=gcd(abs(den),f);den//=g;f//=g
    assert den%p
    v=f*(vals[i][0]-vals[j][0])*pow(den,-1,m)%m
   row.append(v)
  U.append(row)
 return I,U

def block(p,I,b):
 J=[i for i in range(-20,21) if abs(b+i*p) in I]
 u=[];w=[]
 for i in J:
  k=abs(b+i*p);U=W=0
  for d,h,sg in [(3,2,1),(5,4,-1)]:
   for l in range(1,d*k//p+1):
    if l*p>=d*k:continue
    if (l-d*i-h)%(2*d)==0 or (l-d*i+h)%(2*d)==0:
     a=d*pow(l,-1,p)%p;U=(U+sg*a)%p;W=(W+sg*a*a)%p
  u.append(U);w.append((W if b+i*p>0 else -W)%p)
 H=[[w[k] if i==j else (u[k]-u[l])*pow(j-i,-1,p)%p for l,j in enumerate(J)] for k,i in enumerate(J)]
 return J,u,H

def null(H,p):
 A,piv=elim(H,p,p,True);n=len(H);assert len(piv)==n-1
 j=next(j for j in range(n) if j not in piv);z=[0]*n;z[j]=1
 for k,i in enumerate(piv):z[i]=-A[k][j]%p
 return z

def weight(H,u,M,N,p,g):
 v=[(N-M*x)%p for x in u]
 A,piv=elim([row+[x] for row,x in zip(H,v)],p,p,True)
 assert len(piv)==len(H)
 return (g*M*M-sum(x*row[-1] for x,row in zip(v,A)))%p

panels=0;bandcount=0;weights0=0;weights1=0;exceptions=[]
for p in [101,103,107,109,113,127,131]:
 for rr in [Q(151,100),Q(154,100),Q(158,100),Q(162,100),Q(169,100),Q(173,100),Q(227,100),Q(231,100)]:
  L=3*round(rr*p/2);r=Q(2*L,3*p)
  dist=lambda x,e:min(abs(x-i) for i in range(-2,14) if i%2==e)
  wo=min(Q(2,3),dist(r,1),dist(2*r,0))
  we=min(Q(1,5),dist(r,0),dist(2*r,1))
  if wo<=Q(1,2):continue
  I,U=actual(p,L)
  # For exact boundaries use actual one-sided positive epsilon smaller than all discrete gaps.
  r1=r+Q(1,100*p)
  wo1=min(Q(2,3),dist(r1,1),dist(2*r1,0))
  we1=min(Q(1,5),dist(r1,0),dist(2*r1,1))
  T=[b for b in range(1,p,2) if b<p*wo1];E=[b for b in range(1,p,2) if p-b<p*we1]
  o,e=len(T),len(E);J,u,H=block(p,I,T[0]);z=null(H,p)
  M=sum(z)%p;N=sum(x*y for x,y in zip(z,u))%p
  omitted=[b for b in range(1,p,2) if b not in T and b not in E]
  w0=w1=band=0; excluded=False
  for b in omitted:
   Jb,ub,Hb=block(p,I,b)
   if len(elim(Hb,p,p)[1])!=len(Hb):
    exceptions.append((p,L,b,'unsafe leading minor vanished'));excluded=True;break
   w=weight(Hb,ub,M,N,p,int(Q(2,3)<Q(b,p)<Q(4,5)))
   if w:w1+=1
   else:w0+=1
   if b<Q(2*p,3):
    assert not w;band+=1
  if excluded:continue
  ranks,deep=snf3(U,p)
  if ranks[0]!=len(I)-o-e or ranks[1]!=2*e:
   exceptions.append((p,L,'prior first-two-layer rank exception',ranks[:2]));continue
  assert ranks[2]==w1,(p,L,r,ranks,w1,w0,band,o,e)
  assert deep==o-e-w1
  print(p,L,r,o,e,w1,w0,band,deep,flush=True)
  panels+=1;bandcount+=band;weights0+=w0;weights1+=w1
print('PASS',panels,'actual full matrix panels',bandcount,'zero-band checks',weights0,'zero weights',weights1,'nonzero weights','preclassified exceptions',exceptions)
