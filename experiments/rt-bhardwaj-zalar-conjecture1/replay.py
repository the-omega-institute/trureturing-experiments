#!/usr/bin/env python3
"""Exact literal quartic matrix trace checks for arbitrary-size atom compression.
Only fractions + a certified positive quadratic radical; no numerical solver.
The analytic proof establishes arbitrary size; finite panels corroborate arithmetic.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product,combinations
from random import Random
rng=Random(20270102)
D=F(0)
class Q:
 def __init__(self,a=0,b=0):
  if isinstance(a,Q):self.a,self.b=a.a,a.b;return
  a,b=F(a),F(b)
  rn,rd=isqrt(D.numerator),isqrt(D.denominator)
  if rn*rn==D.numerator and rd*rd==D.denominator:a+=b*F(rn,rd);b=F(0)
  self.a,self.b=a,b
 def __add__(self,o):o=Q(o);return Q(self.a+o.a,self.b+o.b)
 __radd__=__add__
 def __neg__(self):return Q(-self.a,-self.b)
 def __sub__(self,o):return self+-Q(o)
 def __rsub__(self,o):return Q(o)+-self
 def __mul__(self,o):o=Q(o);return Q(self.a*o.a+self.b*o.b*D,self.a*o.b+self.b*o.a)
 __rmul__=__mul__
 def __truediv__(self,o):
  o=Q(o);n=o.a*o.a-o.b*o.b*D;assert n!=0
  return self*Q(o.a/n,-o.b/n)
 def __rtruediv__(self,o):return Q(o)/self
 def __pow__(self,n):
  if n<0:return (Q(1)/self)**(-n)
  r=Q(1);a=self
  while n:
   if n%2:r=r*a
   a=a*a;n//=2
  return r
 def sign(self):
  a,b=self.a,self.b
  if not a:return (b>0)-(b<0)
  if not b:return (a>0)-(a<0)
  if a*b>=0:return (a>0)-(a<0)
  h=a*a-b*b*D
  return ((h>0)-(h<0))*((a>0)-(a<0))
 def __eq__(self,o):return (self-Q(o)).sign()==0
 def __lt__(self,o):return (self-Q(o)).sign()<0
 def __le__(self,o):return (self-Q(o)).sign()<=0
 def __gt__(self,o):return (self-Q(o)).sign()>0
 def __ge__(self,o):return (self-Q(o)).sign()>=0
 def __bool__(self):return self.sign()!=0
 def __repr__(self):return f'({self.a}+{self.b}√{D})'
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def T(A):return list(map(list,zip(*A)))
def mm(A,B):return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def trace(A):return sum(A[i][i] for i in range(len(A)))
def det(A):
 n=len(A)
 if n==0:return F(1)
 if n==1:return A[0][0]
 return sum((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(n))
def solve(A,y):
 n=len(A);d=det(A);assert d!=0
 return [det([[y[i] if j==k else A[i][j] for j in range(n)] for i in range(n)])/d for k in range(n)]
def gram(h):return [[h[i+j] for j in range(3)] for i in range(3)]
def psd(A):return all(det([[A[i][j] for j in ix] for i in ix])>=0 for k in range(1,len(A)+1) for ix in combinations(range(len(A)),k))
def outer(v):return [[a*b for b in v] for a in v]
def subrank(A,w,v):return [[A[i][j]-w*v[i]*v[j] for j in range(len(v))] for i in range(len(v))]
def powmat(A,k):
 R=eye(len(A))
 for _ in range(k):R=mm(R,A)
 return R
WORDS=[w for n in range(5) for w in product((0,1),repeat=n)]
def word(X,Y,w):
 R=eye(len(X))
 for b in w:R=mm(R,[X,Y][b])
 return trace(R)
def raw(a,c,B):
 p,q=len(a),len(c);n=p+q;assert n>0 and len(B)==p and all(len(r)==q for r in B)
 X=[[F(0) for _ in range(n)] for _ in range(n)]
 Y=[[F(0) for _ in range(n)] for _ in range(n)]
 for i,x in enumerate(a):X[i][i]=F(x);Y[i][i]=F(1)
 for j,x in enumerate(c):X[p+j][p+j]=F(x);Y[p+j][p+j]=F(-1)
 for i in range(p):
  for j in range(q):X[i][p+j]=X[p+j][i]=F(B[i][j])
 return X,Y
controls={'commuting':0,'zero_variance':0,'nonzero_variance':0,'onepoint':0,'equality':0,'strict':0,'flat':0,'pd':0,'zero_margin':0,'rectangular':0,'multi_atom':0,'rank6':0}
# The self-adjoint matrix below is a literal scalar spectral measure constructor;
# check its metric and all moments, so no approximate eigenvalue routine is used.
def scalar_extension(h):
 H=gram(h);assert psd(H);m=h[0]
 if not m:
  assert all(x==0 for x in h);controls['zero_margin']+=1;return 0
 assert m>0
 A=[r[:2] for r in H[:2]]
 if det(A)==0:
  x=h[1]/m;assert all(h[k]==m*x**k for k in range(5));controls['onepoint']+=1;return 1
 assert det(A)>0
 if det(H)==0:
  c=solve(A,[h[2],h[3]])
  assert sum(a*b for a,b in zip(c,[h[2],h[3]]))==h[4]
  G=A;M=[[F(0),c[0]],[F(1),c[1]]];controls['flat']+=1
 else:
  assert det(H)>0
  c=solve(H,[h[3],h[4],Q(0)])
  G=H;M=[[F(0),F(0),c[0]],[F(1),F(0),c[1]],[F(0),F(1),c[2]]];controls['pd']+=1
 assert mm(G,M)==T(mm(G,M))
 for k in range(5):assert mm(G,powmat(M,k))[0][0]==h[k]
 return len(G)
def panel(atoms):
 global D
 D=F(0)
 assert sum(x[0] for x in atoms)==1
 if len(atoms)>1:controls['multi_atom']+=1
 h=[[F(0)]*5 for _ in range(2)]; edges=[];Q0=F(0);rawgrams=[];orig={w:F(0) for w in WORDS};source_count=0
 for t,A,C,B in atoms:
  p,q=len(A),len(C);d=p+q;m=t/d;X,Y=raw(A,C,B)
  if p!=q and p and q:controls['rectangular']+=1
  for w in WORDS:orig[w]+=m*word(X,Y,w)
  for k in range(5):h[0][k]+=m*sum(F(a)**k for a in A);h[1][k]+=m*sum(F(c)**k for c in C)
  for i,a in enumerate(A):
   for j,c in enumerate(C):
    e=m*F(B[i][j])**2
    if e:edges.append((F(a),F(c),e))
  Q0+=m*sum(sum(F(B[i][j])*B[k][j] for j in range(q))**2 for i in range(p) for k in range(p))
  source_count+=d
 # rank of actual moment matrix, exact Fraction elimination
 ws=[(),(0,),(1,),(0,0),(0,1),(1,0),(1,1)];M=[[orig[x[::-1]+y] for y in ws] for x in ws]
 R=[r[:] for r in M];rank=0
 for j in range(len(R)):
  piv=next((i for i in range(rank,len(R)) if R[i][j]),None)
  if piv is None:continue
  R[rank],R[piv]=R[piv],R[rank];x=R[rank][j];R[rank]=[v/x for v in R[rank]]
  for i in range(rank+1,len(R)):
   z=R[i][j];R[i]=[a-z*b for a,b in zip(R[i],R[rank])]
  rank+=1
 if rank==6:controls['rank6']+=1
 g=sum(e for _,__,e in edges);assert g==(orig[(0,0)]-orig[(0,1,0,1)])/4
 if not g:
  controls['commuting']+=1;assert Q0==0
  residual=[[Q(x) for x in r] for r in h];w=Q(0);a=c=Q(0);b2=Q(0)
 else:
  assert Q0>0
  a0=sum(a*e for a,c,e in edges)/g;c0=sum(c*e for a,c,e in edges)/g
  u=sum((a-a0)**2*e for a,c,e in edges)/g;v=sum((c-c0)**2*e for a,c,e in edges)/g;kappa=sum((a-a0)*(c-c0)*e for a,c,e in edges)/g
  w0=g*g/Q0;assert 0<w0<=min(h[0][0],h[1][0])<=F(1,2)
  for z,mean,var in [(h[0],a0,u),(h[1],c0,v)]:assert psd(subrank(gram(z),w0,[F(1),mean,mean*mean+var]))
  if not (u or v):
   controls['zero_variance']+=1;assert kappa==0
   w=Q(w0);a=Q(a0);c=Q(c0);b2=g/w
   residual=[[Q(h[0][j])-w*a**j for j in range(5)],[Q(h[1][j])-w*c**j for j in range(5)]]
  else:
   controls['nonzero_variance']+=1;D=(u*u+v*v)/(2*g*g);z=Q(0,1);assert z>0 and z*z==D
   w=1/(F(1)/w0+z);assert 0<w<w0
   a=Q(a0);c=Q(c0);b2=g/w
   s1=u*u/z;s2=v*v/z;L=4*g*(u+v+kappa)-2*g*g*z-s1-s2;assert L>=0
   if L==0:controls['equality']+=1
   else:controls['strict']+=1
   residual=[[Q(h[0][j])-w*a**j for j in range(5)],[Q(h[1][j])-w*c**j for j in range(5)]]
   residual[0][4]+=s1;residual[1][4]+=s2;residual[0 if u else 1][4]+=L
   for i in range(2):
    assert psd(gram(residual[i]))
    if h[i][0]*h[i][2]-h[i][1]*h[i][1]>0:assert residual[i][0]*residual[i][2]-residual[i][1]**2>0
  assert sum(r[0] for r in residual)+2*w==1
 assert sum(scalar_extension(r) for r in residual)<=6
 # Actual symmetric pair X*=[[a,sqrt(b²)],[sqrt(b²),c]] is similar via diag(1,sqrt(b²))
 # to [[a,b²],[1,c]], with Y unchanged. This checks literal trace of each word exactly.
 if g:X=[[a,b2],[Q(1),c]];Y=[[Q(1),Q(0)],[Q(0),Q(-1)]]
 for wd in WORDS:
  nx=wd.count(0);ny=wd.count(1)
  new=residual[0][nx]+(-1)**ny*residual[1][nx]
  if g:new+=w*word(X,Y,wd)
  assert new==orig[wd],(wd,new,orig[wd])
 return source_count,rank
# targeted exact boundary panels
P=[]
P.append([(F(1),[1,2],[-3],[[0],[0]])])
P.append([(F(1),[1,2,3],[],[[],[],[]])])
P.append([(F(1),[],[2,5],[])])
P.append([(F(1),[2,2],[3,3],[[1,-2],[3,1]])]) # u=v=0, rectangular pure-face overlaps
P.append([(F(1),[0],[1,2,3],[[1,-2,3]])]) # deterministic plus
P.append([(F(1),[1,2,3],[0],[[1],[-2],[3]])]) # deterministic minus
P.append([(F(1),[-1,1],[1,-1],[[1,0],[0,1]])]) # u=v, perfect negative covariance, equality
P.append([(F(1),[1],[2],[[3]])]) # exact single pair, no residual
P.append([(F(1,2),[1],[2],[[1]]),(F(1,2),[1],[2],[[2]])]) # zero variance with nontrivial Q slack
P.append([(F(1,3),[-1],[1],[[2]]),(F(2,3),[1],[-1],[[1]])]) # equal edge weights, covariance equality
P.append([(F(1,4),[1,2],[],[[],[]]),(F(3,4),[-1,0],[2,4],[[2,0],[-1,5]])])
for _ in range(120):
 k=rng.randrange(1,4);weights=[rng.randrange(1,6) for _ in range(k)];atoms=[]
 for t in weights:
  p,q=rng.randrange(0,5),rng.randrange(0,5)
  if p+q==0:p=1
  A=[F(rng.randrange(-3,4),rng.randrange(1,4)) for _ in range(p)];C=[F(rng.randrange(-3,4),rng.randrange(1,4)) for _ in range(q)]
  B=[[F(rng.randrange(-3,4),rng.randrange(1,4)) for j in range(q)] for i in range(p)]
  atoms.append((F(t,sum(weights)),A,C,B))
 P.append(atoms)
width=0;max_rank=0
for p in P:
 d,r=panel(p);width+=d;max_rank=max(max_rank,r)
assert max_rank==6 and controls['equality']>=2 and controls['nonzero_variance'] and controls['zero_variance'] and controls['commuting']
print('PASS',len(P),'exact arbitrary-size source panels;',width,'total original atom dimensions;',len(P)*len(WORDS),'literal noncommutative word trace comparisons through degree4; max moment rank',max_rank)
print('PASS exact residual/scalar selfadjoint extension controls',controls)
