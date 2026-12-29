from fractions import Fraction as F
from itertools import product,combinations
from math import gcd,lcm
import random
import sympy as sp
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def G(denom):return sorted({F(j,d) for d in denom for j in range(d+1)})
def test(g,m):
 gg=G(g)
 return all(ceil(m*a)<=floor(m*b) for a,b in zip(gg,gg[1:]))
def coin(a,b,m):return any((m-a*x)>=0 and (m-a*x)%b==0 for x in range(m//a+1))
def formula(a,b,m):return coin(a,b,m) and m>=b-gcd(m,b)
def support(D,U,m):
 return {tuple(sum(t*v for t,v in zip(x,row)) for row in D) for x in product(*[range(m*u+1) for u in U])}
def detmax(D):
 return max(abs(int(D[:,C].det())) for C in combinations(range(D.cols),D.rows))
def extend(D,i):
 # Split coordinate i into mixed/slack; put original mixed at i, append pure unit.
 r,n=D.shape
 return D.row_join(sp.zeros(r,1)).col_join(sp.Matrix([[int(j in (i,n)) for j in range(n+1)]]))
def egcd(a,b):
 if not b:return (abs(a),1 if a>=0 else -1,0)
 g,x,y=egcd(b,a%b)
 return g,y,x-(a//b)*y
def quotient_matrix(g):
 n=len(g);T=sp.eye(n);v=sp.Matrix(g)
 for j in range(1,n):
  a,b=int(v[0]),int(v[j]);d,x,y=egcd(a,b)
  if d==0:continue
  R=sp.eye(n);R[0,0]=x;R[0,j]=y;R[j,0]=-b//d;R[j,j]=a//d
  T=R*T;v=R*v
 assert v==sp.eye(n)[:,0] and abs(T.det())==1
 return T[1:,:]
coin_panels=coin_targets=0
for a in range(1,13):
 for b in range(a,18):
  if gcd(a,b)!=1:continue
  for m in range(1,max(20,(a-1)*(b-1)+2)):
   S={a*x+b*y for x in range(m+1) for y in range(m+1)}
   c=all(m*t in S for t in range(1,a+b))
   assert c==formula(a,b,m)==test([a,b],m)
   coin_panels+=1;coin_targets+=a+b-1
rng=random.Random(20261231)
grids=gridpanels=pairpanels=endpointpanels=brutebox=0
for n in range(2,6):
 for k in range(24):
  g=[rng.choice([-1,1])*rng.randint(1,8) for _ in range(n)]
  if gcd(*g)!=1:continue
  d=[abs(x) for x in g];M=max(d);D=quotient_matrix(g)
  assert D*sp.Matrix(g)==sp.zeros(n-1,1) and detmax(D)==M
  C=max(1,(M-1)*(M-2))
  V=G(d)
  for m in range(1,max(C+3,8)):
   ok=test(d,m)
   assert ok==all(test([a,b],m) for a,b in combinations(d,2))
   assert m<C or ok
   gridpanels+=1;pairpanels+=n*(n-1)//2
  for a,b in zip(V,V[1:]):
   i=next(i for i,t in enumerate(d) if (a*t).denominator==1)
   j=next(j for j,t in enumerate(d) if (b*t).denominator==1)
   # Work in positive coefficient sign-normalized coordinates, then reflect original negative slots.
   z=[2*t for t in d]; U=[5*t for t in d]
   if i==j:z[i]=-int(a*d[i]);U[i]=int((b-a)*d[i])
   else:z[i]=-int(a*d[i]);U[i]=3*d[i];U[j]=3*d[j];z[j]=U[j]-int(b*d[j])
   z=[U[k]-z[k] if g[k]<0 else z[k] for k in range(n)]
   L=max(F(-v,t) if t>0 else F(u-v,t) for v,u,t in zip(z,U,g))
   H=min(F(u-v,t) if t>0 else F(-v,t) for v,u,t in zip(z,U,g))
   assert (L,H)==(a,b) and all(0<v+(a+b)*t/2<u for v,u,t in zip(z,U,g))
   y=D*sp.Matrix(z)
   for m in [1,2,3,7,C]:
    f=ceil(m*a)<=floor(m*b)
    if f:
     x=[m*v+ceil(m*a)*t for v,t in zip(z,g)]
     assert all(0<=v<=m*u for v,u in zip(x,U)) and D*sp.Matrix(x)==m*y
    endpointpanels+=1
   if n<=3 and sum(U)<30:
    for m in [1,2]:
     assert (tuple(m*y) in support(D.tolist(),U,m))==(ceil(m*a)<=floor(m*b));brutebox+=1
  grids+=1
series=actual=0
for a,b in [(1,1),(1,5),(2,3),(2,5),(3,4),(4,7),(5,6),(7,8),(9,10)]:
 D=sp.Matrix([[a,b]]);g=[b,-a];_,p,q=egcd(a,b);z=[p,q];x=[F(1,a+b)]*2
 for r in range(1,6):
  assert D.rows==r and D.cols==r+1 and detmax(D)==b
  assert D*sp.Matrix(g)==sp.zeros(r,1) and all(g) and gcd(*g)==1
  C=max(1,(b-1)*(b-2))
  for m in range(1,C+4):assert test(list(map(abs,g)),m)==formula(a,b,m)
  # Actual support objects: each column d encodes balanced category correction via default.
  # Strict unit-capped target1 of base, transported by series extensions.
  U=[1]*D.cols
  assert D*sp.Matrix(x)==D*sp.Matrix(z)==sp.ones(r,1) and all(0<s<u for s,u in zip(x,U))
  records=[];offset=0
  for i in range(D.cols):
   w=[int(v) for v in D[:,i]];w=[-sum(w)]+w
   pos=[j for j,v in enumerate(w) for _ in range(max(v,0))]
   neg=[j for j,v in enumerate(w) for _ in range(max(-v,0))]
   assert len(pos)==len(neg)
   k=max(2,len(pos)+1);pos +=[0]*(k-len(pos));neg +=[0]*(k-len(neg))
   for j in range(k):
    records += [(offset+j,offset+j,pos[j],x[i],z[i]),(offset+j,offset+(j+1)%k,neg[j],U[i]-x[i],U[i]-z[i])]
   if i:records.append((offset-1,offset,0,F(1),1))
   offset+=k
  for p in range(3):
   for j in set(e[p] for e in records):
    v=sum(e[3] for e in records if e[p]==j);w=sum(e[4] for e in records if e[p]==j)
    assert v==w and v>0
  actual+=1
  i=(r-1)%len(g);D=extend(D,i);g=g+[-g[i]];z=z+[1-z[i]];x=x+[1-x[i]];series+=1
# General interval transport at arbitrary caps, no dependence on strictness.
transport=0
for k in range(100):
 D=sp.Matrix([[rng.randint(-2,2) for _ in range(3)],[rng.randint(-2,2) for _ in range(3)]])
 i=rng.randrange(3);U=[rng.randint(1,3) for _ in range(3)];V=rng.randint(1,3);t=rng.randint(0,U[i]+V)
 l=max(0,t-V);h=min(U[i],t)
 E=extend(D,i)
 for m in (1,2):
  W=U.copy();W[i]=h-l
  old={tuple(a+m*l*int(D[j,i]) for j,a in enumerate(y)) for y in support(D.tolist(),W,m)}
  new={y[:-1] for y in support(E.tolist(),U+[V],m) if y[-1]==m*t}
  assert old==new;transport+=1
print('PASS',coin_panels,'two-weight scale panels,',coin_targets,'targets,',grids,'primitive circuits,',gridpanels,'grid scale panels,',pairpanels,'pair comparisons,',endpointpanels,'literal endpoint witnesses,',brutebox,'brute box checks,',actual,'actual connected series carriers,',transport,'arbitrary cap transports')
