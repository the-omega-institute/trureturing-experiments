from itertools import product,combinations,combinations_with_replacement,permutations
from collections import defaultdict
from fractions import Fraction as F
from random import Random
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from sympy.polys.domains import ZZ
rng=Random(20261229)
def field(p,k=1,poly=None):
 q=p**k
 def digits(x):
  a=[]
  for i in range(k):a.append(x%p);x//=p
  return a
 D=[digits(x)for x in range(q)]
 def enc(a):return sum(x*p**i for i,x in enumerate(a))
 def ad(x,y):return enc([(a+b)%p for a,b in zip(D[x],D[y])])
 def ng(x):return enc([-a%p for a in D[x]])
 def ml(x,y):
  if k==1:return x*y%p
  a=[0]*(2*k-1)
  for i,b in enumerate(D[x]):
   for j,c in enumerate(D[y]):a[i+j]=(a[i+j]+b*c)%p
  for i in range(2*k-2,k-1,-1):
   for j in range(k):a[i-k+j]=(a[i-k+j]-a[i]*poly[j])%p
  return enc(a[:k])
 return q,ad,ng,ml
def lines(q,ad,ng,ml):
 # direction q = y, directions 0..q-1 are x+t*y.
 return [[ad(x,ml(t,y)) if t<q else y for x,y in product(range(q),repeat=2)]for t in range(q+1)]
def matrix(q,L,menu):
 return Matrix([[int(x==b)for x in L[t]]for t in menu for b in range(q)])
def modrank(A,p):
 import numpy as np
 B=np.array(A.tolist(),dtype=np.int64)%p;row=0
 for j in range(B.shape[1]):
  hits=np.flatnonzero(B[row:,j])
  if not len(hits):continue
  z=row+int(hits[0]);B[[row,z]]=B[[z,row]]
  B[row,:]=(B[row,:]*pow(int(B[row,j]),-1,p))%p
  if row+1<B.shape[0]:B[row+1:,:]=(B[row+1:,:]-B[row+1:,j,None]*B[row,:])%p
  row+=1
  if row==B.shape[0]:break
 return row
def snf(A):
 D=smith_normal_form(A,domain=ZZ);return [abs(int(D[i,i]))for i in range(min(D.shape))if D[i,i]]
def sparse_snf(A):
 import numpy as np
 X=np.array(A.tolist(),dtype=np.int64);units=0
 while X.size:
  assert int(np.max(np.abs(X),initial=0))<10**7
  loc=np.argwhere(np.abs(X)==1)
  if not len(loc):break
  i,j=map(int,loc[np.argmin(np.count_nonzero(X,axis=0)[loc[:,1]])])
  piv=X[i,:].copy()*X[i,j];coef=X[:,j].copy()
  for r in np.flatnonzero(coef):
   if r!=i:X[r,:]-=coef[r]*piv
  X=np.delete(np.delete(X,i,axis=0),j,axis=1);units+=1
 if X.size:
  g=int(np.gcd.reduce(np.abs(X).ravel()))
  if g>1:return [1]*units+[g*d for d in sparse_snf(Matrix((X//g).tolist()))]
  return [1]*units+snf(hermite_normal_form(Matrix(X.tolist())))
 return [1]*units
rankPanels=smithPanels=0
for p in [2,3,5,7]:
 q,ad,ng,ml=field(p);L=lines(q,ad,ng,ml)
 if p<=7:menus=[c for s in range(1,p+2)for c in combinations(range(p+1),s)]
 else:
  menus=[tuple(sorted(rng.sample(range(p+1),s)))for s in range(1,p+2)for _ in range(2)]
 for menu in menus:
  s=len(menu);A=matrix(p,L,menu);r=1+s*(p-1);d=(s-1)*(s-2)//2
  assert modrank(A,p)==r-d
  assert modrank(A,17)==r
  rankPanels+=1
  if p<=5 or (p==7 and (s in [1,p,p+1]or rng.randrange(9)==0)) or (p>7 and s in [1,p+1]):
   D=sparse_snf(A);assert D==[1]*(r-d)+[p]*d
   smithPanels+=1
 print('rank prime',p,rankPanels,smithPanels,flush=True)
print(dict(rankPanels=rankPanels,smithPanels=smithPanels))
def marginal(w,q,L,menu):
 out=[]
 for t in menu:
  a=[0]*q
  for x,v in zip(L[t],w):a[x]+=v
  out.append(tuple(a))
 return tuple(out)
def canonical(m,q,L,menu):
 M=sum(m[0]);s=len(menu)
 assert all(sum(a)==M for a in m)
 return [F(sum(a[L[t][z]]for a,t in zip(m,menu)),q)-F((s-1)*M,q*q)for z in range(q*q)]
def grid_ids(q,L,missing):
 i,j=missing
 d={(a,b):z for z,(a,b)in enumerate(zip(L[i],L[j]))};assert len(d)==q*q
 return [[d[a,b]for b in range(q)]for a in range(q)]
def minimum_assignment(w):
 q=len(w);vals={0:(0,())}
 for i in range(q):
  nex={}
  for mask,(v,pre)in vals.items():
   for j in range(q):
    if mask>>j&1:continue
    mm=mask|(1<<j);z=v+w[i][j]
    if mm not in nex or z<nex[mm][0]:nex[mm]=(z,pre+(j,))
  vals=nex
 return vals[(1<<q)-1]
def integral_potentials(w):
 q=len(w);m,pi=minimum_assignment(w)
 if m<0:return None,pi,m
 W=[[r[j]for j in pi]for r in w]
 a=[0]*q
 for _ in range(q):
  a=[max(a[i],max(a[j]+W[j][j]-W[i][j]for j in range(q)))for i in range(q)]
 assert all(a[i]-a[j]>=W[j][j]-W[i][j]for i,j in product(range(q),repeat=2))
 b=[-W[i][i]-a[i]for i in range(q)]
 assert sum(a)+sum(b)==-m
 a[0]+=m
 c=[[0]*q for _ in range(q)]
 for i,j in product(range(q),repeat=2):c[i][pi[j]]=W[i][j]+a[i]+b[j]
 assert min(map(min,c))>=0 and sum(a)+sum(b)==0
 return c,pi,m
def construct_integer(m,q,L,menu):
 missing=[t for t in range(q+1)if t not in menu];star=canonical(m,q,L,menu)
 if len(missing)==0:
  if not all(t.denominator==1 for t in star):return None
  return [int(t)for t in star]
 if len(missing)==1:
  ids=[[z for z in range(q*q)if L[missing[0]][z]==a]for a in range(q)]
  R=[None]*(q*q)
  for row in ids:
   for z in row:R[z]=star[z]-star[row[0]]
 else:
  ids=grid_ids(q,L,missing);R=[None]*(q*q)
  for i,j in product(range(q),repeat=2):R[ids[i][j]]=star[ids[i][j]]-star[ids[i][0]]-star[ids[0][j]]+star[ids[0][0]]
 if not all(t.denominator==1 for t in R):return None
 R=[int(t)for t in R];m0=marginal(R,q,L,menu)
 C=m[0][0]-m0[0][0]
 assert all(x-y==C for a,b in zip(m,m0)for x,y in zip(a,b))
 for z in range(q*q):
  if L[missing[0]][z]==0:R[z]+=C
 assert marginal(R,q,L,menu)==m
 return R
def nonnegative(w,q,L,menu):
 missing=[t for t in range(q+1)if t not in menu]
 if len(missing)==0:return w if min(w)>=0 else None,min(w)
 if len(missing)==1:
  ids=[[z for z in range(q*q)if L[missing[0]][z]==a]for a in range(q)]
  mins=[min(w[z]for z in row)for row in ids];d=sum(mins)
  if d<0:return None,d
  v=w.copy()
  for i,row in enumerate(ids):
   for z in row:v[z]+=-mins[i]+(d if i==0 else 0)
  return v,d
 ids=grid_ids(q,L,missing);W=[[w[z]for z in row]for row in ids];C,pi,d=integral_potentials(W)
 if C is None:return None,d
 v=[0]*(q*q)
 for i,j in product(range(q),repeat=2):v[ids[i][j]]=C[i][j]
 return v,d
signedPanels=positive=negative=canonChecks=0
for desc in [(3,1,None),(5,1,None),(7,1,None),(2,2,[1,1]),(2,3,[1,1,0]),(3,2,[1,0])]:
 q,ad,ng,ml=field(*desc);L=lines(q,ad,ng,ml)
 for miss in [0,1,2]:
  for _ in range(80):
   absent=set(rng.sample(range(q+1),miss));menu=tuple(t for t in range(q+1)if t not in absent)
   w=[rng.randrange(-3,5)for i in range(q*q)]
   if _%2==0:w=[rng.randrange(5)for i in range(q*q)]
   m=marginal(w,q,L,menu);star=canonical(m,q,L,menu);assert marginal(star,q,L,menu)==m
   w0=construct_integer(m,q,L,menu);assert w0 is not None and marginal(w0,q,L,menu)==m
   v,d=nonnegative(w0,q,L,menu);vstar,dstar=nonnegative(star,q,L,menu)
   assert (v is None)==(vstar is None) and d==dstar
   if v is not None:
    assert min(v)>=0 and marginal(v,q,L,menu)==m and all(isinstance(x,int)for x in v)
    positive+=1
   else:negative+=1
   signedPanels+=1;canonChecks+=q*q
print(dict(signedPanels=signedPanels,positive=positive,negative=negative,canonChecks=canonChecks))
# Exhaustive small-mass actual mixed dihedral four readouts x,y,x+y,y-x.
def mixed_lines(p):
 return [[x for x,y in product(range(p),repeat=2)],[y for x,y in product(range(p),repeat=2)],[(x+y)%p for x,y in product(range(p),repeat=2)],[(y-x)%p for x,y in product(range(p),repeat=2)]]
def compositions(M,p):
 return [tuple(s.count(i)for i in range(p))for s in combinations_with_replacement(range(p),M)]
def moments(a,p):
 return tuple(sum(pow(i,k,p)*x for i,x in enumerate(a))%p for k in [1,2])
def certificate(m,p):
 M=sum(m[0]);a,b,c,d=m
 if p==3:
  return all(a[x]+b[y]+c[(x+y)%p]+d[(y-x)%p]>=M for x,y in product(range(p),repeat=2))
 # explicit missing-coordinate facet coefficients.
 return all(sum(a[3*(u+pi[u])%5]+b[4*(u-pi[u])%5]+c[(2*u+4*pi[u])%5]+d[(u+3*pi[u])%5]for u in range(5))>=3*M for pi in permutations(range(5)))
candidateChecks=signedCandidates=feasibleCandidates=attainableWords=0
for p,Mmax in [(3,5),(5,3)]:
 L=mixed_lines(p);menu=tuple(range(4))
 for M in range(Mmax+1):
  seen=set()
  for cells in combinations_with_replacement(range(p*p),M):
   w=[cells.count(j)for j in range(p*p)];seen.add(marginal(w,p,L,menu));attainableWords+=1
  comp=compositions(M,p);by=defaultdict(list);mom={}
  for a in comp:mom[a]=moments(a,p);by[mom[a]].append(a)
  candidateChecks+=len(comp)**4
  feas=set()
  for a,b in product(comp,repeat=2):
   a1,a2=mom[a];b1,b2=mom[b]
   for c in comp:
    c1,c2=mom[c]
    if c1!=(a1+b1)%p:continue
    for d in by[((b1-a1)%p,(2*(a2+b2)-c2)%p)]:
     m=(a,b,c,d);signedCandidates+=1
     if certificate(m,p):feas.add(m);feasibleCandidates+=1
  assert feas==seen,(p,M,len(feas),len(seen))
  print('mixed',p,M,'attainable',len(seen),flush=True)
print(dict(candidateChecks=candidateChecks,signedCandidates=signedCandidates,feasibleCandidates=feasibleCandidates,attainableWords=attainableWords))
a=b=(2,0,0,0,0);c=(0,1,0,0,1);d=(0,0,1,1,0)
assert all(sum(t)==2 for t in [a,b,c,d])
a1,a2=moments(a,5);b1,b2=moments(b,5);c1,c2=moments(c,5);d1,d2=moments(d,5)
assert c1==(a1+b1)%5 and d1==(b1-a1)%5 and (c2+d2)%5==2*(a2+b2)%5
violations=[(sum(a[3*(u+pi[u])%5]+b[4*(u-pi[u])%5]+c[(2*u+4*pi[u])%5]+d[(u+3*pi[u])%5]for u in range(5)),pi)for pi in permutations(range(5))]
val,pi=min(violations);assert val<6
print('D10 signed but no positive',val,pi)

# Actual Dih(F_p) product graph check, separate from affine reparameterization.
literalGroupCells=0
for p in [3,5,7]:
 def gmul(x,y):
  a,r=x;b,s=y
  return (a^b,(r+(-1)**a*s)%p)
 L=mixed_lines(p)
 for z,(r,s)in enumerate(product(range(p),repeat=2)):
  x=(0,r);y=(1,s);words=(x,y,gmul(x,y),gmul(y,x))
  assert [w[0]for w in words]==[0,1,1,1]
  assert [w[1]for w in words]==[L[j][z]for j in range(4)]
  literalGroupCells+=1
print(dict(literalGroupCells=literalGroupCells))
