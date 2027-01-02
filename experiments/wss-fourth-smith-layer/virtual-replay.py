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
 m=p**4;c,o=(1,0) if p%5 in (1,4) else (2,1)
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


def rawS(x,j,d,c,par):
 return sum((Q(d,abs(d*k-c))**j for k in range(-x-2,x+3) if abs(d*k-c)<d*x and k%2==par%2),Q(0))
def D3G(p,c,opp):
 d=rawS(1,3,3,1,1)-rawS(1,3,5,c,1+opp)
 cs=[x for x in range(2,p,2) if Q(p,5)<x<Q(p,3)]
 sm=[x for x in range(-p,p+1) if x%2==0 and abs(x)<Q(p,5)]
 G=sum((1/(Q(x)-Q(p,3)-1)**3+1/(Q(x)-Q(p,3)+1)**3 for x in cs),Q(0))
 G+=Q(2*p,15)*3*sum((1/Q(x-1)**4 for x in sm),Q(0))
 return (d-G).numerator*pow((d-G).denominator,-1,p)%p

def corrected(p,J,c,opp):
 m=p**4;D=D3G(p,c,opp);u=[];w=[]
 for i in J:
  U=W=0
  for d,h,o,sign in [(3,1,0,1),(5,c,opp,-1)]:
   x=abs(i)*p
   for k in range(-x-2,x+3):
    e=abs(d*k-h)
    if e>=d*x or k%2!=(i+1+o)%2:continue
    v=d*pow(e//p,-1,m)%m if e%p==0 else p*d*pow(e,-1,m)%m
    U=(U+sign*v)%m;W=(W+sign*v*v)%m
  u.append((U+i*i*p**3*D)%m)
  w.append(((1 if i>0 else -1 if i<0 else 0)*W-2*i*p**3*D)%m)
 H=[[w[k] if i==j else (u[k]-u[l])*pow(j-i,-1,m)%m for l,j in enumerate(J)] for k,i in enumerate(J)]
 P=[i for i in J if i>=0];E=[]
 for i in J:
  if i<=0:continue
  E.append([sum(H[J.index(i)][j] for j,h in enumerate(J) if abs(h)==a)%m for a in P])
 A,piv=elim(E,m,p,True);assert len(piv)==len(P)-1
 j=next(j for j in range(len(P)) if j not in piv);q=[0]*len(P);q[j]=1
 for k,i in enumerate(piv):q[i]=-A[k][j]%m
 z=[q[P.index(abs(i))] for i in J]
 assert all(sum(a*b for a,b in zip(row,z))%m==0 for row in H)
 return z,u

def full_virtual(p,L):
 m=p**4;c,opp=(1,0) if p%5 in (1,4) else (2,1)
 I,U=actual(p,L);r=Q(2*L,3*p);r1=r+Q(1,100*p)
 dist=lambda x,e:min(abs(x-i) for i in range(-2,14) if i%2==e)
 wo=min(Q(2,3),dist(r1,1),dist(2*r1,0))
 T=[a for a in range(1,p,2) if a<p*wo];V=[a for a in range(1,p,2) if 3*a<2*p];H=[a for a in range(1,p,2) if 3*a>2*p];B=[a for a in V if a not in T]
 J=[i for i in range(-20,21) if abs(T[0]+i*p) in I]
 assert all(i in J for i in [-j for j in J])
 z,u=corrected(p,J,c,opp);M=sum(z)%p;N=sum(a*b for a,b in zip(z,u))%p
 Dmom=sum(i*i*z0*(M*u0-N) for i,z0,u0 in zip(J,z,u))%p
 # Solve F(high^2)=0,F(0)=1 over Fp
 E=[[pow(b*b-a*a,-1,p) for a in T]+[int(b==0)] for b in H+[0]]
 A,piv=elim(E,p,p,True);assert len(piv)==len(E)
 rv={a:0 for a in V}
 for j,i in enumerate(piv):rv[T[i]]=A[j][-1]
 jb={};added=deleted=0
 for b in B:
  Jb=[i for i in range(-20,21) if abs(b+i*p) in I]
  diff=set(J)^set(Jb);assert len(diff)==1
  jb[b],=diff
  added+=jb[b] in Jb;deleted+=jb[b] in J
 def hs(a):return (rv[a]*pow(2*a,-1,m)+sum(2*a*rv[b]*pow(a*a-b*b,-1,m) for b in V if a!=b))%m
 for _ in range(4):
  r2={b:-p*jb[b]*hs(b)%m for b in B}
  rv.update(r2)
 h={a:hs(a) for a in V}
 assert all((rv[b]+p*jb[b]*h[b])%m==0 for b in B)
 assert all(sum(rv[a]*pow(b*b-a*a,-1,p) for a in V)%p==int(b==0) for b in H+[0])
 Y={x:0 for x in I}
 for a in V:
  for i,zi in zip(J,z):
   y=zi*(rv[a]+i*p*h[a])%m;x=abs(a+i*p)
   if x in Y:Y[x]=y
   else:assert y==0
 Y=[Y[x] for x in I]
 right=[sum(a*b for a,b in zip(row,Y))%m for row in U]
 left=[sum(U[i][j]*Y[i] for i in range(len(I)))%m for j in range(len(I))]
 assert all(y%p**2==0 for y in right)
 assert all(left[i]%p**2==0 for i,x in enumerate(I) if x%p)
 energy=sum(a*b for a,b in zip(Y,right))%m
 expected=(Dmom+2*pow(15,-1,p)*M*M)%p
 assert energy==p**3*expected,(p,L,energy,p**3*expected)
 for a in T:
  ix=[I.index(abs(a+i*p)) for i in J]
  assert sum(z0*right[k] for z0,k in zip(z,ix))%p**3==0
  assert sum(z0*left[k] for z0,k in zip(z,ix))%p**3==0
 Zi=[i for i,x in enumerate(I) if x%p==0]
 v=[left[i]//p%p for i in Zi]
 assert v==[right[i]//p**2%p for i in Zi]
 Z=[[U[i][j]%p for j in Zi]+[v[k]] for k,i in enumerate(Zi)]
 R,piv=elim(Z,p,p,True);assert len(piv)==len(Zi)
 mu=(expected-sum(v[k]*R[k][-1] for k in range(len(Zi))))%p
 assert mu
 print(p,L,added,deleted,'energy',expected,'mu',mu,flush=True)
 return added,deleted,len(T),len(I)

count=0;A=D=contacts=0
for p,ls in [(101,[228,240,261,345]),(103,[234,243,267,351]),(109,[246,258,282,372])]:
 for L in ls:
  a,d,o,n=full_virtual(p,L);A+=a;D+=d;contacts+=2*o+2*n;count+=1
assert count==12
print('PASS',count,'explicit p4 virtual-grid lifts',A,'added',D,'deleted',contacts,'full contact controls')
