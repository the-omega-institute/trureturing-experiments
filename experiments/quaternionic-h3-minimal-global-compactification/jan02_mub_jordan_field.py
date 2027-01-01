from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
# Q[s,t,c,i]/(s²-2,t²-3,c²-(1+t/3)/2,i²+1).
# exact ring map into actual real radicals and complex unit. Sparse rational coeffs.
@lru_cache(None)
def basis_mul(a,b):
 e=a^b;common=a&b
 fac=(2 if common&1 else 1)*(3 if common&2 else 1)*(-1 if common&8 else 1)
 if not common&4:return ((e,F(fac)),)
 return ((e,F(fac,2)),(e^2,F(fac*(3 if e&2 else 1),6)))
class E:
 def __init__(self,x=0):
  if isinstance(x,E):self.d=x.d
  elif isinstance(x,dict):self.d={i:F(v) for i,v in x.items() if v}
  else:self.d={0:F(x)} if x else {}
 def __add__(a,b):
  b=E(b);d=a.d.copy()
  for i,v in b.d.items():d[i]=d.get(i,0)+v
  return E(d)
 __radd__=__add__
 def __neg__(a):return E({i:-v for i,v in a.d.items()})
 def __sub__(a,b):return a+-E(b)
 def __rsub__(a,b):return E(b)+-a
 def __mul__(a,b):
  b=E(b);d={}
  for i,x in a.d.items():
   for j,y in b.d.items():
    for k,v in basis_mul(i,j):d[k]=d.get(k,0)+x*y*v
  return E(d)
 __rmul__=__mul__
 def __truediv__(a,b):return a*F(1,b)
 def __eq__(a,b):return a.d==E(b).d
 def bar(a):return E({i:(-v if i&8 else v) for i,v in a.d.items()})
 def mod(a,p,roots):
  s,t,c,i=roots
  return sum((v.numerator*pow(v.denominator,-1,p)%p)*pow(s,(k&1)>0,p)*pow(t,(k&2)>0,p)*pow(c,(k&4)>0,p)*pow(i,(k&8)>0,p) for k,v in a.d.items())%p
s,t,c,i=[E({k:1}) for k in (1,2,4,8)]
assert s*s==2 and t*t==3 and i*i==-1 and c*c==(1+t/3)/2
st=-s*t*c*(3-t)/6
assert c*c+st*st==1
# small dense exact matrices
def ident(n):return [[E(a==b) for b in range(n)] for a in range(n)]
def zero(n,m):return [[E() for _ in range(m)] for _ in range(n)]
def matadd(A,B):return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def scale(x,A):return [[x*a for a in r] for r in A]
def mm(A,B):
 Bt=list(zip(*B));return [[sum(a*b for a,b in zip(r,col)) for col in Bt] for r in A]
def adj(A):return [[a.bar() for a in r] for r in zip(*A)]
def jo(A,B):return scale(F(1,2),matadd(mm(A,B),mm(B,A)))
def ip(A,B):return sum(A[r][k]*B[k][r] for r in range(6) for k in range(6))/2
def emb(a,b=E()):return [[a,b],[-b.bar(),a.bar()]]
def bm(B):
 out=zero(6,6)
 for r,k in product(range(3),repeat=2):
  for x,y in product(range(2),repeat=2):out[2*r+x][2*k+y]=B[r][k][x][y]
 return out
w=(-1+i*t)/2;wp=[E(1),w,w.bar()]
F0=bm([[emb(wp[(r*k)%3]*t/3) for k in range(3)] for r in range(3)])
Id=ident(6)
def dia(p):return bm([[p[r] if r==k else zero(2,2) for k in range(3)] for r in range(3)])
def cart(U):
 P=[]
 for k in range(3):
  V=[r[2*k:2*k+2] for r in U];P.append(mm(V,adj(V)))
 cos=[E(1),E(F(-1,2)),E(F(-1,2))];sin=[E(),t/2,-t/2]
 out=[]
 for weights in (cos,sin):
  M=zero(6,6)
  for q,p in zip(weights,P):M=matadd(M,scale(q*s*t/3,p))
  out.append(M)
 return out
def pair(A,B):return [scale(2*t,jo(a,b)) for a,b in product(A,B)]
def gram(A,B):return [[ip(a,b) for b in B] for a in A]
def proj(A,V):
 M=A
 for v in V:M=matadd(M,scale(-ip(A,v),v))
 return M
u=[(E(1),E(0)),(E(0),E(1)),(s/2,-s/2)]
aa=[c*x+st*y for x,y in u];bb=[-st*x+c*y for x,y in u]
assert sum(aa[(k+1)%3]*aa[(k+2)%3] for k in range(3))==0
assert sum(bb[(k+1)%3]*bb[(k+2)%3] for k in range(3))==0
assert all(x*x+y*y==1 for x,y in zip(aa,bb))
g=[2*x*x-1 for x in aa]
assert g==[t/3,-t/3,s*t/3]
C0=mm(dia([emb(x,y) for x,y in zip(aa,bb)]),F0)
def check_mu(bases):
 for A,B in combinations(bases,2):
  M=mm(adj(A),B)
  for r,k in product(range(3),repeat=2):
   Q=[row[2*k:2*k+2] for row in M[2*r:2*r+2]]
   assert mm(adj(Q),Q)==scale(F(1,3),ident(2))
check_mu([Id,F0,C0])
V=[cart(U) for U in (Id,F0,C0)]
assert gram(sum(V,[]),sum(V,[]))==ident(6)
K=[pair(V[a],V[b]) for a,b in combinations(range(3),2)]
for L in K:assert gram(L,L)==ident(4)
for a,b in product(range(4),repeat=2):
 ai,bi=divmod(a,2);aj,cj=divmod(b,2)
 assert ip(K[0][a],K[1][b])+6*ip(jo(V[0][ai],V[0][aj]),jo(V[1][bi],V[2][cj]))==0
# Literal face cubic Fourier formula from the four nonzero mode coefficients.
L=[aa[(k+1)%3]*aa[(k+2)%3] for k in range(3)]
M=[bb[(k+1)%3]*bb[(k+2)%3] for k in range(3)]
dft=lambda X,sg:sum(X[k]*wp[(-sg*k)%3] for k in range(3))/3
coef=[dft(L,1),dft(M,1),dft(L,-1),dft(M,-1)]
freq=[(1,-1,1),(1,-1,-1),(-1,-1,1),(-1,-1,-1)]
for a,b,c0 in product(range(2),repeat=3):
 z=E()
 for p0,f0 in zip(coef,freq):
  for k,sg in zip((a,b,c0),f0):
   if k:p0=p0*i*sg
  z+=p0
 q=-s*(z+z.bar())/4
 assert q==ip(K[0][2*a+b],V[2][c0])
print('PASS all 8 literal real face cubic Fourier coordinates')
# Actual row-by-row cross 2x2 matrices from the real face tensor.
for m in range(3):
 r,k=(m+1)%3,(m+2)%3
 def slot(Q):
  M=zero(6,6)
  for i0,j0 in ((r,k),(k,r)):
   for x,y in product(range(2),repeat=2):M[2*i0+x][2*j0+y]=Q[2*i0+x][2*j0+y]
  return M
 SB=[slot(x) for x in V[1]];SC=[slot(x) for x in V[2]]
 assert gram(SB,SB)==scale(F(1,3),ident(2)) and gram(SC,SC)==scale(F(1,3),ident(2))
 E0=scale(3,gram(SB,SC))
 for j,k0 in product(range(2),repeat=2):
  vals=[V[0][a][2*m][2*m] for a in range(2)]
  assert E0[j][k0]==-t*sum(vals[a]*ip(K[0][2*a+j],V[2][k0]) for a in range(2))
print('PASS 3 actual row Gram blocks and all 12 cubic-to-row cross entries')

H=gram([proj(q,sum(V,[])) for q in K[0]+K[1]],[proj(q,sum(V,[])) for q in K[0]+K[1]])
def mrank(A,p):
 A=[r[:] for r in A];m=len(A);n=len(A[0]);r=0
 for j in range(n):
  k=next((k for k in range(r,m) if A[k][j]),None)
  if k is None:continue
  A[r],A[k]=A[k],A[r];u=pow(A[r][j],-1,p);A[r]=[a*u%p for a in A[r]]
  for k in range(r+1,m):
   u=A[k][j];A[k]=[(a-u*b)%p for a,b in zip(A[k],A[r])]
  r+=1
  if r==m:break
 return r
for p in (73,97,193,241,313,337,433,457,577,601,673,769):
 sq=lambda x:[r for r in range(p) if r*r%p==x%p]
 rt=[(a,b,c0,d) for a in sq(2) for b in sq(3) for c0 in sq((1+b*pow(3,-1,p))*pow(2,-1,p)) for d in sq(-1)]
 if any(mrank([[x.mod(p,q) for x in r] for r in H],p)==8 for q in rt):
  print('PASS actual independent quaternion triple, exact 16 incident Jordan entries, rank8 modular nonzero determinant at prime',p);break
else:raise Exception('no nonzero rank certificate')
bases=[Id,F0,mm(dia([emb(E(1)),emb(w),emb(w)]),F0),mm(dia([emb(E(1)),emb(w.bar()),emb(w.bar())]),F0)]
check_mu(bases)
V=[cart(U) for U in bases];VV=sum(V,[]);assert gram(VV,VV)==ident(8)
K={e:pair(V[e[0]],V[e[1]]) for e in combinations(range(4),2)}
for L in K.values():assert gram(L,L)==ident(4)
for a,b,c0,d in product(range(2),repeat=4):
 assert ip(K[0,1][2*a+b],K[2,3][2*c0+d])+ip(K[0,2][2*a+c0],K[1,3][2*b+d])+ip(K[0,3][2*a+d],K[1,2][2*b+c0])==0
allK=[proj(q,VV) for e in combinations(range(4),2) for q in K[e]]
# In dependent standard complex quartet, every product lies in its complete
# complex Hermitian traceless 8D Cartan span, so residual rank is exactly zero.
assert all(all(x==0 for r in q for x in r) for q in allK)
print('PASS actual dependent complex MUB4: 16 opposite Jordan identities, literal residual rank zero')
