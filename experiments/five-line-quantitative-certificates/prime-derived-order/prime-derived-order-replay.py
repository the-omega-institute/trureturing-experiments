from itertools import product
from collections import Counter
from math import log2
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from sympy.polys.domains import ZZ
def snf(A):
 D=smith_normal_form(A,domain=ZZ)
 return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
def family(p,m,c,carry):
 assert c%p==0 and len(carry)==2*m
 V=list(product(range(p),repeat=2*m));E=[(u,t)for u in V for t in range(c)];ix={g:i for i,g in enumerate(E)}
 z=c//p
 def mul(g,h):
  (u,t),(v,s)=g,h
  cross=z*sum(u[2*i]*v[2*i+1]for i in range(m))
  overflow=sum(carry[j]*((u[j]+v[j])//p)for j in range(2*m))
  return tuple((a+b)%p for a,b in zip(u,v)),(t+s+cross+overflow)%c
 def form(u,v):return sum(u[2*i]*v[2*i+1]-v[2*i]*u[2*i+1]for i in range(m))%p
 def q(u):return sum(u[2*i]*u[2*i+1]for i in range(m))%2
 def tt(g):
  u,t=g
  return (t//z) if any(u) else 0
 if p%2:
  identity=E[0]
  H=E
  def plus(g,h):
   u,t=mul(g,h)
   return u,(t-z*pow(2,-1,p)*form(g[0],h[0]))%c
  def U(g):return g
  def K(g):return (V[0],z*(pow(2,-1,p)*tt(g)%p))
 else:
  Q=[(u,t)for u in V for t in range(z)];H=[(x,b)for x in Q for b in range(2)];identity=H[0]
  def plus(g,h):
   (x,b),(y,d)=g,h
   u,t=mul(x,y);return ((u,t%z),b^d)
  def U(g):return ((g[0],g[1]%z),q(g[0]))
  def K(g):return ((V[0],0),tt(g)%2)
 return E,ix,mul,form,tt,H,identity,plus,U,K
def orders(H,e,plus):
 def scale(x,k):
  y=e
  while k:
   if k&1:y=plus(y,x)
   x=plus(x,x);k//=2
  return y
 vals=[]
 for p in [2,3,5,7]:
  k=1;data=[1]
  while len(H)%p**k==0:
   data.append(sum(scale(x,p**k)==e for x in H));k+=1
  r=[]
  for a,b in zip(data,data[1:]):
   n=0
   while b>a:
    assert b%p==0;b//=p;n+=1
   assert b==a;r.append(n)
  vals.append((p,r))
 # Recover invariant factors right-aligned from numbers of cyclic factors >= each exponent.
 prime_factors=[]
 for p,r in vals:
  if not r:continue
  exps=[sum(j<q for q in r)for j in range(r[0])]
  prime_factors.append(sorted(p**j for j in exps))
 size=max(map(len,prime_factors),default=0)
 invs=[1]*size
 for f in prime_factors:
  for i,d in enumerate(f):invs[size-len(f)+i]*=d
 assert __import__('math').prod(invs)==len(H)
 return invs
def literal_rectangle_rows(E,ix,mul,p,c):
 n=len(E);step=c//p
 reps=[i for i,g in enumerate(E)if any(g[0]) and g[1]>=step]
 def r(x,y,z,rev=False):
  return int(ix[mul(E[y],E[x]) if rev else mul(E[x],E[y])]==z)-int(x==z)-int(y==z)+int(z==0)
 cols=[[r(x,y,z)for z in range(1,n)]+[r(x,y,z,True)for z in reps]for x,y in product(range(1,n),repeat=2)]
 return Matrix(cols).T
cases=[
 ('D8',2,1,2,[0,0]),('Q8',2,1,2,[1,1]),
 ('real2plus',2,2,2,[0]*4),('real2minus',2,2,2,[1,1,0,0]),
 ('fullPauli1',2,1,4,[0,0]),('C4centerCarry',2,1,4,[1,0]),
 ('fullPauli2',2,2,4,[0]*4),('realPauli3',2,3,2,[0]*6),
 ('C6center',2,1,6,[1,0]),
 ('He3',3,1,3,[0,0]),('Modular27',3,1,3,[1,0]),
 ('C6center3',3,1,6,[0,1]),('C9center3',3,1,9,[1,0]),
 ('He5',5,1,5,[0,0]),('Modular125',5,1,5,[1,0]),
 ('He3dim4',3,2,3,[0]*4)
]
cells=pairChecks=groupChecks=snfPanels=snfCols=0
for name,p,m,c,carry in cases:
 E,ix,mul,B,tt,H,e,plus,U,K=family(p,m,c,carry)
 n=len(E);assert len(H)==n
 # Noncommutative group relation for every literal pair, separately check conjugacy central shift.
 z=c//p
 for x,y in product(E,repeat=2):
  xy,yx=mul(x,y),mul(y,x);v=xy[0]
  assert v==yx[0] and (xy[1]-yx[1])%c==(z*B(x[0],y[0]))%c
  # U(xy) + K(yx) = U(x)+U(y)+K(xy), avoiding inverses
  assert plus(U(xy),K(yx))==plus(plus(U(x),U(y)),K(xy)),(name,x,y)
  # H commutative on all pairs and exact parity central.
  pairChecks+=1
 # Check cardinality and group structure directly by table operations on pairs (full triple assoc from construction).
 for x,y in product(H,repeat=2):
  assert plus(x,y)==plus(y,x)
  cells+=1
 # Generators U(g), plus pure conjugate difference K(z shift), span entire H.
 closure={e};generators=set(U(x)for x in E)
 if p==2:generators.add((e[0],1))
 while True:
  S={plus(x,g)for x in closure for g in generators}|closure
  if S==closure:break
  closure=S
 assert len(closure)==n
 invs=orders(H,e,plus)
 # Independent integer lattice Smith at manageable group size.
 if n<=32:
  A=literal_rectangle_rows(E,ix,mul,p,c)
  HNF=hermite_normal_form(A);r=2*n-(c+(n-c)//p)-1
  assert HNF.cols==r
  D=snf(HNF);assert [x for x in D if x>1]==invs,(name,D,invs)
  snfPanels+=1;snfCols+=A.cols
 print(name,'size',n,'obstruction',invs,flush=True)
 groupChecks+=1
print(dict(groupChecks=groupChecks,actualWordPairs=pairChecks,commutativePairs=cells,snfPanels=snfPanels,snfCols=snfCols))
# Small graph literal observations: triangle with one single edge, two double edges.
E,ix,mul,B,tt,H,e,plus,U,K=family(2,1,2,[0,0]);n=len(E)
edges=[(0,1,False),(0,2,True),(1,2,True)]
words=list(product(range(n),repeat=3))
def column(w):
 out=[1]
 for i in range(3):out += [int(w[i]==j)for j in range(1,n)]
 for i,j,double in edges:
  x,y=E[w[i]],E[w[j]]
  out += [int(ix[mul(x,y)]==q)for q in range(1,n)]
  if double:
   out += [int(ix[mul(y,x)]==q)for q,g in enumerate(E)if any(g[0])and g[1]==1]
 return out
A=Matrix([column(w)for w in words]).T
D=snf(hermite_normal_form(A));assert len(D)==49 and [d for d in D if d>1]==[2]*8
print(dict(graphCols=A.cols,graphRank=len(D),graphTorsion=[d for d in D if d>1]))

# Noncyclic centers via independent direct central product G_base × C_l.
noncyclicCases=0;noncyclicPairs=0;noncyclicSNF=0
for name,p,carry,l in [('D8xC2',2,[0,0],2),('Q8xC2',2,[1,1],2),('He27xC3',3,[0,0],3),('Mod27xC3',3,[1,0],3)]:
 E0,ix0,mul0,B,tt,H0,e0,plus0,U0,K0=family(p,1,p,carry)
 E=list(product(E0,range(l)));ix={g:i for i,g in enumerate(E)}
 H=list(product(H0,range(l)));e=(e0,0)
 def mul(a,b):return mul0(a[0],b[0]),(a[1]+b[1])%l
 def plus(a,b):return plus0(a[0],b[0]),(a[1]+b[1])%l
 def U(g):return U0(g[0]),g[1]
 def K(g):return K0(g[0]),0
 for x,y in product(E,repeat=2):
  xy,yx=mul(x,y),mul(y,x)
  assert plus(U(xy),K(yx))==plus(plus(U(x),U(y)),K(xy))
  noncyclicPairs+=1
 invs=orders(H,e,plus)
 n=len(E)
 if n<=32:
  reps=[i for i,(g,t)in enumerate(E)if any(g[0])and g[1]!=0]
  def rr(x,y,j,rev):
   return int(ix[mul(E[y],E[x])if rev else mul(E[x],E[y])]==j)-int(x==j)-int(y==j)+int(j==0)
  A=Matrix([[rr(x,y,j,False)for j in range(1,n)]+[rr(x,y,j,True)for j in reps]for x,y in product(range(1,n),repeat=2)]).T
  D=snf(hermite_normal_form(A));assert len(D)==2*n-(p*l+(n-p*l)//p)-1
  assert [d for d in D if d>1]==invs
  noncyclicSNF+=1
 print(name,'size',n,'obstruction',invs,flush=True)
 noncyclicCases+=1
print(dict(noncyclicCases=noncyclicCases,noncyclicPairs=noncyclicPairs,noncyclicSNF=noncyclicSNF))
